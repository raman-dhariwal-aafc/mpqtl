# mpqtl web app (prototype): runs in the browser with Pyodide, no install

Static site: `index.html`, `worker.js`, `app.py`, `config.json`, `wheels/` (mpqtl + plotly wheels, listed in `manifest.json`) and `pyodide/`
(a trimmed Pyodide 314.0.8 with numpy, scipy, pandas, scikit-learn; about 40 MB). Python runs in a Web Worker; user data never leaves the browser tab.

* Deploy: see `../HOSTING.md` (serve over https; GitHub Pages works).
* Rebuild after changing Python code or upgrading Pyodide: `python scripts/build_web.py [--pyodide-tarball ...]` (from the repo root).
* First load downloads about 50 MB; the browser caches it.

## What was tested (and what was not)
Tested in the build sandbox: the Python code inside real Pyodide 314.0.8 under Node; the page's JavaScript driven in jsdom against the real worker logic and
this exact self-contained build (simulated demo, simulated annotation, uploaded gzip GFF + functional table, and an ArabMAGIC upload run in the previous version).
**Not tested:** real browsers (Chrome/Firefox/Safari), memory limits on large panels, mobile, the GitHub Actions workflows. Expect first-run issues and report the browser console message.

## Limits
Single-threaded WebAssembly: ArabMAGIC-size data (about 700 lines, 1,200 markers, 19 founders) took about 2 minutes with minimal settings in Node/Pyodide; Standard settings take several
minutes. WebAssembly memory is limited (roughly 2-4 GB): thin markers or use the command-line package for very large panels.
