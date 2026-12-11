# Namagic: founder-haplotype QTL mapping with machine-learning validation

QTL mapping in NAM, MAGIC and related inbred multi-parent populations.

Python package for QTL mapping in NAM, MAGIC and similar multi-parent populations. It was designed to avoid the problems of the
dpGLAS preprint it grew out of (selection leakage, no null distribution, unsupported "fine mapping", no baselines, a "spatial"
CNN over SHAP-ordered markers). Pure numpy / scipy / pandas / scikit-learn / plotly, so the same package runs as a CLI, a Python library and,
through Pyodide, in the browser with no install (see `web/`).

**Status: v0.5.1 beta.** Validated on simulations and on one real MAGIC panel (ArabMAGIC, 19 founders). Not yet compared with R/qtl2,
mppR or TASSEL on the same data. 18 tests.

## Install and run
```bash
pip install -e .                                   # Python >= 3.9
namagic simulate --kind magic --n 500 --qtl 4 --out sim
namagic run sim --out results --epistasis --cv       # -> results/report_y.html + CSV tables
namagic run pop --out results --gff genes.gff3 --functional func.tsv --keywords flowering   # + candidate genes and enrichment
namagic import-tables --geno G.csv --founders F.csv --map map.csv --pheno P.csv --kind magic \
      --map-units Mb --cm-per-mb 4 --out pop       # SNP calls -> founder probabilities (HMM)
namagic benchmark --kind nam --reps 25               # power / false positives / coverage against known truth
pytest tests
```
Input formats for NAM and MAGIC (raw calls, parent-coded A/B, conversion, merging per-family files) are described in `docs/DATA_FORMATS.md`; examples in `examples/data_formats/`.

Python API: `simulate, Population, scan, multi_qtl, stability_selection, nested_cv, pve_table, pairwise_scan, combine, from_tables, read_qtl2`
(see `examples/`).

## What "machine-learning validation" means here
The mapping itself is statistical (founder-haplotype regression, optional mixed model, hidden Markov model, permutation thresholds). Machine learning enters as **validation**: nested cross-validation
(optional in the web app) in which QTL selection, thresholds and tuning happen inside each training fold, comparing the QTL model with ridge regression, random forest, gradient boosting and a small neural network.
Namagic is not a deep-learning method; in our tests the neural network did not beat simpler models, and the results say so.

## What it does
| Step | Implementation |
|---|---|
| Import | raw SNP calls (A/C/G/T, AA/AG, A/B, 0/1/2) translated to A/B with an auditable allele map and per-family A/B export; ICIM-style parent-coded NAM files (`--parent-coded`); R/qtl2-style CSV or plain tables; markers/lines in rows or columns auto-detected; physical maps need an explicit `--map-units` and assumed `--cm-per-mb` (recorded and reported) |
| Reconstruction | Forward-backward HMM over founders; switch rate and genotype-error rate fitted by maximum likelihood; NAM lines can be restricted to common parent + family donor |
| Scans | Haley-Knott regression with `founder` (K-1 columns, multi-allelic) or `snp` (1 df) encoding; optional mixed model with leave-one-chromosome-out kinship; covariates; permutation thresholds (within family for NAM) |
| Multi-QTL | Stepwise conditional search + refinement (removes ghost peaks from long linkage blocks); incremental conditioning, about 4x faster than the reference path with identical output |
| Intervals | 1.5-LOD and approximate 95% Bayes intervals; co-segregation blocks show real resolution |
| Stability | Whole procedure rerun on 50% subsamples (stratified by family) + phenotype-permutation null |
| Variance explained | Drop-one partial PVE and adjusted total, in the combined population and per group (e.g. each NAM family); in-sample values are upper bounds, so compare with out-of-fold R2 |
| Epistasis | Genome-wide pairwise interaction scan (F-test, Bonferroni and BH) and a focused founder-class QTL x QTL test for many-founder populations |
| Annotation | GFF3/GTF genes + functional table; QTL cM interval -> physical interval -> candidate genes (distance to peak, keyword search); gene-track plots; GO/term enrichment by Fisher and by gene-clustering-aware interval permutation; flags intervals with very many genes |
| Integration | `combine()` stacks populations that share founders (the preprint's AC Barrie idea) |
| Prediction | Nested CV with selection, thresholds and tuning inside each training fold: scan-OLS, ridge, random forest, gradient boosting, MLP, mean-only |
| Output | One interactive HTML report + CSV tables; parameters and versions logged |

## Real-data check: ArabMAGIC (Kover/Gnan MAGIC, 677 lines, 1,210 SNPs, 19 founders; physical map, 4 cM/Mb assumed)
Trait `bolting_days` (`docs/arabmagic/`):
* HMM fit: about 4 switches per 100 pseudo-cM, error 0.005; mean reconstruction confidence 0.95.
* Founder-allele scan (1,000 permutations, 5% threshold 10.3): chr 4 at 0.30 Mb (1.5-LOD 0.14-0.30 Mb) and chr 5 at about 3.0 Mb (2.8-3.5 Mb) are strong; a chr 1 peak at 24.5 Mb (LOD 11.8) is borderline. These sit where FRI, FLC and FT are located by my recollection of the TAIR coordinates, which should be verified. The single-SNP scan places peaks elsewhere, as expected for multi-allelic genes.
* **Threshold sensitivity:** with 300 permutations (threshold 9.6-9.8) ten QTL were called; with 1,000 permutations (10.3) three. The weaker peaks (LOD 12-19, conditional) are borderline and appeared in only 3-46% of half-size subsamples, versus 100% for chr 4 and chr 5 (permutation-null maximum 0.0-0.2). Treat only the chr 4 and chr 5 QTL as strongly supported.
* In-sample variance explained: chr 4 about 32%, chr 5 about 11%. Out-of-fold R2 (2 repeats): scan-OLS 0.40, random forest 0.44, gradient boosting 0.39, ridge on selected QTL 0.39, MLP 0.36, ridge on all markers 0.30.
* Epistasis: the founder-class test recovers the chr 4 x chr 5 pair (FRI x FLC region), BH-adjusted p near 0. The genome-wide grid scan had to use 1-df SNP encoding for 19 founders and found nothing.

## Simulation benchmarks (read the caveats)
Simulation setup: 5 chromosomes x 100 cM, 2 cM markers, n = 300 unless stated, 4 QTL, tolerance 10 cM. Founder SNPs are independent across markers (no founder linkage disequilibrium), breakpoints are Poisson, MAGIC lines are founder mosaics.

**A. Multi-allelic QTL (each founder has its own effect), h2 = 0.5**

| kind   | method     |   reps |   power |   false pos./run |   pos. error (cM) |   1.5-LOD cov. |   Bayes95 cov. |   1.5-LOD width |
|:-------|:-----------|-------:|--------:|-----------------:|------------------:|---------------:|---------------:|----------------:|
| magic  | hk-founder |     25 |    0.85 |             0.2  |              1.63 |           0.97 |           0.92 |            7.55 |
| magic  | hk-snp     |     25 |    0.48 |             0.88 |              4.72 |           0.17 |           0.36 |            0.06 |
| nam    | hk-founder |     25 |    0.71 |             0.2  |              1.32 |           0.96 |           0.94 |            7.97 |
| nam    | hk-snp     |     25 |    0.5  |             0.48 |              4.08 |           0.18 |           0.51 |            0.24 |

**B. Biallelic QTL that is itself a genotyped SNP (best case for SNP encoding)**

| kind   | method     |   reps |   power |   false pos./run |   pos. error (cM) |   1.5-LOD cov. |   Bayes95 cov. |   1.5-LOD width |
|:-------|:-----------|-------:|--------:|-----------------:|------------------:|---------------:|---------------:|----------------:|
| magic  | hk-founder |     25 |    0.76 |             0.2  |              0.8  |           0.99 |           0.97 |            5.77 |
| magic  | hk-snp     |     25 |    0.81 |             0.08 |              0    |           1    |           1    |            0.05 |
| nam    | hk-founder |     25 |    0.56 |             0.04 |              0.76 |           1    |           1    |            4.33 |
| nam    | hk-snp     |     25 |    0.61 |             0    |              0.05 |           1    |           1    |            0.15 |

**C. Mixed model vs regression (8 replicates; differences not meaningful)**

| kind   | method      |   reps |   power |   false pos./run |   pos. error (cM) |   1.5-LOD cov. |   Bayes95 cov. |   1.5-LOD width |
|:-------|:------------|-------:|--------:|-----------------:|------------------:|---------------:|---------------:|----------------:|
| magic  | hk-founder  |      8 |    0.84 |             0.25 |              1.67 |           0.96 |           0.84 |            7.23 |
| magic  | lmm-founder |      8 |    0.81 |             0.25 |              1.54 |           0.92 |           0.89 |            7.44 |
| nam    | hk-founder  |      8 |    0.69 |             0.5  |              1.81 |           0.96 |           0.9  |            8.35 |
| nam    | lmm-founder |      8 |    0.72 |             0.62 |              2.23 |           1    |           0.9  |            8.46 |

*Caveat for A-C:* intervals of width about 0 for `hk-snp` are an artifact of having no founder LD in the simulation (only the causal SNP is informative); do not read them as better resolution. Power comparisons at a genotyped causal SNP are fairer.

**D. Resolution: does pooling or intercrossing help?** (founder encoding, 3 chromosomes, 0.5 cM markers, fixed effect and noise, 20 replicates)

| scenario                         |   power |   false pos./run |   pos. error (cM) |   1.5-LOD width (cM) |   Bayes95 width (cM) |
|:---------------------------------|--------:|-----------------:|------------------:|---------------------:|---------------------:|
| RIL n=100 (one family)           |       1 |             0.05 |              0.81 |                 4.36 |                 5.61 |
| RIL n=500 (one family)           |       1 |             0    |              0.04 |                 0.44 |                 0.42 |
| NAM 5x100, shared QTL allele     |       1 |             0.2  |              0.14 |                 0.82 |                 0.71 |
| NAM 5x100, donor-specific allele |       1 |             0.05 |              0.72 |                 3.78 |                 3.58 |
| MAGIC n=500 (4 bp/100cM)         |       1 |             0.05 |              0.16 |                 0.8  |                 0.69 |
| MAGIC n=500 (8 bp/100cM)         |       1 |             0.15 |              0.06 |                 0.38 |                 0.35 |

Reading: pooling NAM families sharpens an allele that is shared across families (about 5x tighter than one 100-line family) but behaves like a larger sample, and a single 500-line RIL did better still; a donor-specific allele gains nothing. MAGIC helps once recombination density is high (8 breakpoints/100 cM).

**E. Epistasis.** Type I error under additivity (n = 50-60 replicates, any Bonferroni-significant pair): MAGIC 2%, NAM 0-2%; per-test p-values uniform. (A first run of 40 MAGIC replicates gave 10%, which a larger run did not reproduce, so small-sample noise is likely, but mild inflation cannot be excluded.) Power to detect a planted pair (Bonferroni 5%, n = 400, 12-15 replicates):

| kind   | scenario                 | arch          | enc     |   reps |   detected |   df |
|:-------|:-------------------------|:--------------|:--------|-------:|-----------:|-----:|
| magic  | epistasis + main effects | biallelic     | founder |     12 |   0.916667 |   49 |
| magic  | epistasis + main effects | biallelic     | snp     |     12 |   0.166667 |    1 |
| magic  | epistasis + main effects | multi-allelic | founder |     12 |   0.833333 |   49 |
| magic  | epistasis + main effects | multi-allelic | snp     |     12 |   0        |    1 |
| magic  | pure epistasis           | biallelic     | founder |     12 |   1        |   49 |
| magic  | pure epistasis           | biallelic     | snp     |     12 |   0.166667 |    1 |
| magic  | pure epistasis           | multi-allelic | founder |     12 |   0.666667 |   49 |
| magic  | pure epistasis           | multi-allelic | snp     |     12 |   0        |    1 |
| nam    | epistasis + main effects | biallelic     | founder |     12 |   0.916667 |    5 |
| nam    | epistasis + main effects | biallelic     | snp     |     12 |   0.416667 |    1 |
| nam    | epistasis + main effects | multi-allelic | founder |     15 |   0.8      |    5 |
| nam    | epistasis + main effects | multi-allelic | snp     |     15 |   0.333333 |    1 |
| nam    | pure epistasis           | biallelic     | founder |     12 |   0.75     |    5 |
| nam    | pure epistasis           | biallelic     | snp     |     12 |   0.5      |    1 |
| nam    | pure epistasis           | multi-allelic | founder |     15 |   0.533333 |    5 |
| nam    | pure epistasis           | multi-allelic | snp     |     15 |   0.2      |    1 |

The founder-class QTL x QTL test (1 df, for many founders): 2% of pairs below 0.05 under additivity, power 0.62 when the interacting allele classes also differ additively; it cannot detect pure epistasis. The `snp` rows are handicapped by the grid and the absence of founder LD in the simulation.

**F. Variance explained.** NAM simulation, 3 QTL each truly 21%: combined estimates 15-21%, adjusted total 0.60 (simulated 0.6); per-family (n = 100) estimates 10-26%.

## Known limitations
* Simulations are easier than real data (no founder LD, simplified recombination). Real-data reconstruction is the main uncertainty.
* Haley-Knott on reconstructed probabilities ignores reconstruction uncertainty; Bayes intervals assume one QTL per region.
* QTL numbers depend on the permutation threshold, which varies between runs; use stability and out-of-fold R2 rather than the count.
* LMM permutations use whitened residuals (approximate); LMM cost grows about with n^3 per chromosome.
* Cross-family CV is not meaningful in NAM (each family has its own founder); `cv="group"` only makes sense when groups share founders.
* A neural net appears only as one baseline and has not beaten simpler models so far. SHAP/CNN ranking from the preprint is not implemented, by design.
* Annotation has been tested on synthetic annotations (formats, coordinates, planted enrichment) and not yet on a real species GFF; enrichment on a handful of intervals has little power and permutation p-values are limited to 1/(n+1).
* Not yet implemented: variant-effect annotation (VCF/SnpEff), pathway maps, heterozygous lines, sex chromosomes, founder-clustering to give full-founder epistasis for many founders.

## Roadmap
1. Compare with R/qtl2 (MAGIC), mppR / TASSEL (NAM) on shared data.
2. Real-species annotation check (e.g. Araport11 + ArabMAGIC), variant-effect tables.
3. Epistasis simulations with founder LD; reduced-df founder epistasis for many founders.
4. Browser app (`web/`): test in real browsers; add zip download, progress bars.

## Hosting and working on this project
See `HOSTING.md` (GitHub + Pages), `docs/WORKFLOW_WITH_CLAUDE.md` (keeping updates in sync) and `docs/CROPS.md` (other species).
