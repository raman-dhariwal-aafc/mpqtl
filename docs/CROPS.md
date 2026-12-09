# Using namagic with different crops

**What the tool assumes:** inbred (homozygous) lines from a known set of founders: RIL, DH, NAM families, MAGIC lines; biallelic SNP calls
(or you can supply founder probabilities directly); a marker map with chromosome and position. Heterozygous populations (F2, backcrosses, outcrossing
species, clonal crops) are **not** supported yet.

**Tested so far:** simulations and Arabidopsis MAGIC. Nothing else. Treat wheat, maize, rice, barley etc. as "should work, needs a first careful check".

## Checklist per species
1. **Genome build:** use one build for everything (map positions, GFF, functional table). Note the version in your analysis log.
2. **Map file:** columns `marker, chr, cM` and optionally a physical column `bp` (or `Mb`). Without a genetic map use `--map-units Mb --cm-per-mb X` and treat intervals as approximate.
   Annotation needs the physical column.
3. **Chromosome names:** `Chr1`, `chr1`, `1`, `chr01` are matched automatically; wheat `1A`..`7D` stay as they are. If your GFF uses other names (scaffolds, `ChrC`), pass `--chr-map Chr1=1,...`.
4. **Gene models:** GFF3 (or GTF) with `gene` records (falls back to `mRNA`). Sources: Ensembl Plants, Phytozome, NCBI, species databases (TAIR/Araport, MaizeGDB, RAP-DB, IWGSC, ...). Use the file matching your marker coordinates.
5. **Functional table (optional):** CSV/TSV with a gene (or transcript) column, optional description column, and GO terms (`GO:0000000`) separated by `;` `,` or `|`; extra term columns (Pfam, KEGG, MapMan bins) via `--term-cols`.
   Typical sources: Ensembl BioMart, Phytozome annotation files, eggNOG-mapper or InterProScan output reformatted to this layout.
6. **Polyploids (wheat):** SNP arrays (e.g. the 90K iSelect) are usually analysed as diploid-like calls; homoeologous genes can make interval gene lists long and enrichment less
   clean. Check marker placement (reference build) before trusting intervals.
7. **Population structure:** NAM: list the common parent first in the founder file; give a `groups` file (line, family) and use `--nam-restrict` (web: tick the box) so each line is reconstructed with its two possible parents.

## Reality checks to run on any new crop
* Reconstruction confidence in `inspect` (mean near 0.9+ is comfortable; low values mean sparse markers or wrong founders).
* Founder-contribution plot: strong departures can indicate wrong founder files or distortion.
* A trait with a known major gene: does the scan find it near the right position?
* Compare one trait with R/qtl2 (MAGIC) or another tool for NAM.
