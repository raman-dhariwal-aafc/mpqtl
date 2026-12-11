# Changelog
## 0.5.1 (beta)
* **Downloads fixed and extended.** Web results area has a prominent *Download everything (ZIP)* button, report buttons (interactive, offline self-contained, open in new tab for printing to PDF) and a table of every CSV with a description and its own Download button. The report frame now allows downloads, so the figure toolbar's camera icon works (format PNG/SVG/JPEG selectable).
* New reusable outputs for every run: consolidated `qtl_summary_<trait>.csv`, `parameters_<trait>.json`, `README_results.txt`, one interactive HTML per figure, optional offline report; also written by the command line (`--fig-format`, `--offline-report`) and bundled in `namagic_results_<trait>.zip`.
* A/B translation files (data import) also download as a ZIP.
* Page version now read from the installed wheel (no manual edit of `about.json` needed).
## 0.5.0 (beta)
* Input: robust raw-call translation to A/B (A = first founder / common parent) for A/C/G/T, two-letter, symbolic and numeric calls, with an allele map and QC flags; `namagic convert` and per-family A/B export.
* Input: ICIM-style parent-coded NAM import (`--parent-coded`, families table) with per-family haplotype models; `merge-ab` to combine per-family files; `example` to write template files.
* New encoding `common` (common parent vs donors, 1 df; method `hk-common`) for NAM.
* Web app: genotype-format selector, families table, conversion summary and downloadable A/B files, common-parent option.
* `docs/DATA_FORMATS.md`, example datasets, 10 new tests.
## 0.4.0 (beta)
* **Renamed from `mpqtl` to Namagic** (Python package `namagic`, command `namagic`). Update imports: `from mpqtl import ...` -> `from namagic import ...`.
* Web page: beta label, tagline, About / how-to-cite panel driven by `web/about.json` (edit authors, affiliation, license there).
* No change to the statistical methods.
## 0.3.0 web patch 1
* Fix: Pyodide 314 refuses classic Web Workers ("Classic web workers are not supported"). `web/worker.js` is now a module worker that imports `pyodide.mjs`; `web/index.html` starts it with `{type: "module"}` and shows worker start-up errors. No Python change.
## 0.3.0
* Annotation module: GFF3/GTF gene models, functional tables (descriptions, GO, other terms), QTL physical intervals, genes-in-interval tables with keyword search, gene-track plots,
  term enrichment (Fisher + gene-clustering-aware interval permutation), CLI flags and web controls.
* Maps with both genetic and physical columns keep physical positions; simulations carry a constant 4 cM/Mb physical proxy.
* Web app is self-contained (trimmed Pyodide in `web/pyodide/`, wheels via `manifest.json`, `config.json`); `scripts/build_web.py`; GitHub Actions workflows.
## 0.2.0
* PVE (combined and per group), pairwise and focused epistasis, `combine()`, HMM maximum-likelihood fit, physical-map import, fast incremental multi-QTL, stability fix, web prototype.
## 0.1.0
* Core scans, stepwise QTL, stability selection, nested CV, report.
