# Hosting namagic on GitHub (step by step)

You will end up with (1) a repository holding the code, tests and history, and (2) a public web page at
`https://<your-username>.github.io/<repo-name>/` that runs namagic in the visitor's browser. Nothing uploaded by users leaves their browser.

## A. One-time setup (about 15 minutes)
1. **Create a GitHub account** (if needed) and a **new repository**, e.g. `namagic`. Choose *Public* (GitHub Pages on private repos needs a paid plan).
   Do not tick "add a README" (this project already has one). **Choose a license** before making it public (e.g. MIT or Apache-2.0; you decide, as your institution may have rules for Agriculture and Agri-Food Canada work).
2. **Upload the project.** Unzip `namagic-0.3.0.zip`; you will get a folder `namagic/`.
   * *Easiest (no git):* on the new empty repo page click **"uploading an existing file"**, drag the *contents* of the `namagic/` folder
     (not the folder itself) into the browser, and click **Commit changes**. Folders are kept. If the browser refuses a very large drop, upload `web/` separately in a second commit.
     Make sure the hidden folder `.github/` is included (on macOS press Cmd+Shift+. in Finder to show hidden files; on Windows enable "Hidden items").
   * *With git:* `cd namagic && git init && git add . && git commit -m "namagic 0.3.0" && git branch -M main && git remote add origin https://github.com/<you>/<repo>.git && git push -u origin main`
3. **Turn on Pages:** repo **Settings -> Pages -> Build and deployment -> Source: "GitHub Actions"**.
4. Go to the **Actions** tab. The workflow "Deploy web app" should be running (or click *Run workflow*). When it shows a green tick, your site is live at
   `https://<you>.github.io/<repo>/`. Open it; the first load downloads about 50 MB (cached afterwards). Status should change to **Ready**.
5. **Smoke test:** choose "Simulated example" -> *Create example* -> *Run analysis*. A report should appear in under a minute.

If something fails, open the browser console (F12 -> Console) and copy the red error text; see `docs/WORKFLOW_WITH_CLAUDE.md` for what to send.

## B. Simpler alternative without GitHub Actions
Rename the folder `web` to `docs`, then Settings -> Pages -> Source: **Deploy from a branch** -> `main` / `/docs`. The prebuilt wheels and Pyodide are already in the zip.
(You then rebuild wheels yourself after changing Python code: `python scripts/build_web.py`, see below, and commit the result.)

## C. Using the Python package and command line (for big data, e.g. many lines, thousands of markers)
```bash
python -m venv .venv && source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -e ".[dev]"
pytest tests                                               # all tests should pass
namagic run mypop --out results --epistasis --gff genes.gff3 --functional func.tsv
```
The browser app is single-threaded WebAssembly: fine for hundreds of lines and about a thousand markers; use the command line for large panels.

## D. Changing the code later
* Python code lives in `src/namagic/`; tests in `tests/`; the web page in `web/` (`index.html`, `worker.js`, `app.py`).
* After editing Python code: `python scripts/build_web.py` rebuilds `web/wheels/` (the Actions workflow does this automatically on every push to `main`).
* **Upgrading Pyodide** (rarely): download `pyodide-<version>.tar.bz2` from https://github.com/pyodide/pyodide/releases and run
  `python scripts/build_web.py --pyodide-tarball pyodide-<version>.tar.bz2`; then edit the package list in `web/worker.js` only if you add dependencies.
* Always run `pytest tests` and click through the web demo before announcing a change.

## E. Things I could not test for you
Real browsers (Chrome/Firefox/Safari), the GitHub Actions workflows themselves (they follow GitHub's standard Pages recipe), very large uploads, phones.
Please report anything that behaves differently from the description.
