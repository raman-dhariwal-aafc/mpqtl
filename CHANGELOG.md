# Changelog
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
