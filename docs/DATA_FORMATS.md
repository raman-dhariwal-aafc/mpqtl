# Input formats for NAM and MAGIC data

Namagic works with **founder haplotypes**, so it needs to know *which founder* each stretch of a line's genome came from, not only "A" or "B".
Three input routes are supported. Working example files for each are in `examples/data_formats/` (or create them with `namagic example`).

| Route | What you provide | Best for | Analyses available |
|---|---|---|---|
| **1. SNP calls + founder genotypes** (recommended) | real calls (A/C/G/T, AA/AG/GG, A/B, 0/1/2) for lines **and** for all founders | NAM, MAGIC, any multi-parent set | founder, single-SNP, common-parent contrast (NAM) |
| **2. Parent-coded A/B per family** (ICIM-style) | A/B calls where A/B mean "parent A / parent B of that line's family" + groups + families tables | NAM or combined biparental sets you only have in ICIM format | founder, common-parent contrast (no single-SNP encoding) |
| 3. Founder probabilities | a `Population` built in Python (`probs` array lines x markers x founders) | data already reconstructed elsewhere | founder, common-parent contrast |

## Why route 1 beats parent-coding
In parent-coded NAM data, "B" in family 1 is donor 1's allele and "B" in family 2 is donor 2's allele; the file no longer says whether those are the same allele.
With real calls plus a founder file, Namagic knows each donor's allele, can reconstruct each line's haplotype from its own two parents, keeps markers that are
uninformative in one family usable through the others, and can compare allele sharing across donors. Use route 2 only when route 1 data are not available.

## Files (all CSV or TSV; lines starting with `#` are ignored)
**`map.csv`**: one row per marker. Columns `marker, chr, cM` and optionally a physical column `bp` (or `Mb`) needed for gene annotation.
If you only have physical positions, name the column `pos`, choose *Mb* or *bp* as map units, and give an assumed cM/Mb (reported, approximate).
```
marker,chr,cM,bp
c1_0,1,0.0,0
c1_1,1,4.0,1000000
```
**`pheno.csv`**: first column line ID, then one numeric column per trait (`y` below). Line IDs must match the genotype table.
```
id,y
L0001,2.2084
L0002,3.1224
```
**`groups.csv`** (NAM): line, family.  **`families.csv`**: for each family, its two parents. In a NAM `parent_a` is the **common parent in every row**.
```
id,group            group,parent_a,parent_b
L0001,fam1          fam1,Common,F1
L0002,fam2          fam2,Common,F2
```

## Route 1: SNP calls + founders
**`geno.csv`**: markers in rows, lines in columns (lines in rows also works; auto-detected). **`founders.csv`**: markers in rows, founders in columns, **same marker names, same strand and same coding as the lines**.
**The first founder column must be the common parent** (NAM). In MAGIC the first listed founder defines "A", nothing else depends on the order.
```
geno.csv                               founders.csv
marker,L0001,L0002,L0003,...           marker,Common,F1,F2,F3
c1_0,C,C,C,...                         c1_0,C,G,C,C
c1_1,G,T,G,...                         c1_1,G,G,T,G
```
Accepted call styles (mix freely): `A C G T`; `AA GG AG` (also `A/G`, `A:G`); symbolic `A B` with `H`/`AB` heterozygous; `0 1 2` dosage or `0/0 0/1 1/1`;
IUPAC heterozygous `R Y S W K M`; missing `N NN - -- . ? NA 00 ./.` or empty. **Heterozygous, missing and third-allele calls all become missing** (counted in the report).

**What Namagic does to your calls** (this is the "translate to A/B" step): at every marker, **A = the allele of the first founder (the common parent)** and **B = the most frequent other allele**
(founders first). The translation is stored with the population and can be downloaded: in the web app press *Prepare A/B translation files* after import; on the command line use
```bash
namagic convert --geno geno.csv --founders founders.csv --map map.csv --groups groups.csv --families families.csv --out converted/
```
which writes `allele_map.csv` (per marker: allele A, allele B, counts, founder calls, flags), `genotypes_AB_all_lines.csv`, `genotypes_AB_family_<name>.csv` for each NAM family
(only markers polymorphic between common parent and that donor; A = common parent, B = donor: the ICIM-style per-family file you can feed to other software), and `conversion_report.txt`.

**Flags to read in `allele_map.csv`:** `not_polymorphic_in_founders` (marker dropped), `multiallelic` (3+ alleles seen; the extra allele is set missing), `many_other_alleles` (marker dropped),
`line_alleles_absent_in_founders` (lines carry alleles no founder has: usually a **strand or coding mismatch between the two files**; fix before analysing), `strand_ambiguous` (A/T or C/G SNP; harmless
here but dangerous when merging datasets from different platforms).

NAM options: give `groups.csv` + `families.csv` and tick **restrict each line to common parent + its family donor** (CLI `--nam-restrict`). This makes the haplotype reconstruction much sharper.

## Route 2: parent-coded A/B per family (ICIM-style)
**`geno.csv`**: markers in rows, lines in columns. Cell = `A` (allele from the family's `parent_a`), `B` (from `parent_b`) or `-` (missing / not polymorphic in that family / heterozygous).
Different codes can be set (`--code-a 1 --code-b 2` or the boxes in the web form). **Markers monomorphic between a family's parents must be `-` for that family's lines**; their haplotypes are filled in from flanking markers.
You also need `groups.csv` and `families.csv` (above), and the NAM `parent_a` must be the same in every row.
```
marker,L0001,L0002,L0003
c1_0,A,-,-          <- polymorphic only in family 1
c1_1,-,B,-          <- polymorphic only in family 2
```
**If you have one ICIM file per family** (each with only its own markers), merge them first:
```bash
namagic merge-ab --family fam1=fam1_AB.csv:Common:Donor1 --family fam2=fam2_AB.csv:Common:Donor2 --out merged/
# writes merged/geno.csv, merged/groups.csv, merged/families.csv  (lines in rows or columns are detected; add --markers-in-rows if wrong)
namagic import-tables --parent-coded --geno merged/geno.csv --groups merged/groups.csv --families merged/families.csv --map map.csv --pheno pheno.csv --kind nam --out pop
```
Parent-coding also covers the preprint's situation of two biparental populations that share one parent (e.g. AC Barrie): list each population as a group; `parent_a`/`parent_b` say which parent each
population's A and B refer to (they need not be the same order in both). Each family gets its own haplotype-model settings (RIL vs DH recombination differs).

## MAGIC
Use route 1 only: **real calls for lines + calls for all founders** (as in ArabMAGIC). MAGIC cannot be expressed as A/B parent coding because lines carry up to K founders. The same call styles and
translation apply. Founder SNPs shared by several founders make reconstruction ambiguous; a denser marker set or better-spread SNPs helps. Check *reconstruction confidence* after import.

## Which analysis model for which question (NAM)
* **Founder** (default): a separate effect for each donor. Best when donors carry different alleles or only one donor carries the QTL allele.
* **Common parent vs donors** (1 df, like the A-vs-B contrast of ICIM-style joint NAM analysis, but not identical to it): best when all donors share the same alternative allele. In simulations it gave tighter intervals
  when the allele was shared (0.33 vs 0.50 cM) but lost most power when only one donor carried it (33% vs 100%).
Run both; if they agree the allele is probably shared, if only the founder model finds it, look at the founder-effects plot.

## Common mistakes
* Founder and line files from different strands or platforms (see `line_alleles_absent_in_founders`).
* Duplicate marker names, or marker names differing by case/spaces between map, genotypes and founders.
* Line IDs differ between genotype, phenotype and groups files.
* Excel silently turning `1/2` or `A/G`-like strings into dates or removing leading zeros; save as CSV UTF-8 and check the first rows.
* Genome build of the map differing from the GFF used for annotation.
* Parent-coded files where monomorphic markers are coded as `A` instead of `-`.
