# Working with Claude on this project (how to keep things in sync)

**What is and is not possible.** Claude cannot see or change your GitHub repository on its own, cannot push commits, and does not remember earlier
conversations. The repository (and the zip you last downloaded) is the single source of truth. A workable loop:

1. **You** test the hosted app / CLI and note problems or wishes.
2. **You** start (or continue) a chat with Claude and provide the current state:
   * attach the latest zip, **or** give the URL of a *public* repository (Claude's sandbox can download public GitHub files; this has not been tested with your repo), **or** paste only the changed files;
   * say the version (shown at the bottom of the web page, and `namagic.__version__`).
3. **Claude** edits the code, runs the tests, and returns a new zip (or a list of changed files). It should also update `CHANGELOG.md`.
4. **You** unzip and commit (replace files in the repo, `git add -A && git commit -m "..." && git push`). The Actions workflow redeploys the site.
5. Repeat. Tag good versions (`git tag v0.3.1 && git push --tags`) so you can go back.

## What to send with a bug report
* Version, browser + operating system, and whether it was the web app or the command line.
* The red error text from the browser console (F12 -> Console) or the terminal traceback.
* Population type (NAM/MAGIC/other), number of lines/markers/founders, map type (genetic or physical), and the settings used (preset, permutations, etc.).
* If possible a **small** data file (e.g. first 100 lines, 200 markers) that reproduces it. Do not send data you are not allowed to share.
* For "results look wrong": what you expected and from which tool (e.g. R/qtl2 output for the same trait).

## What to send for wishes
The crop, the population design, the trait, and an example of the output you want. State what you would drop as well as what you would add; fewer options make a better tool.

## Rules of thumb that keep the project trustworthy
* Every new statistical feature gets a simulation test (known truth) and, where possible, a real-data comparison with an independent tool.
* Report limitations in the README rather than hiding them; update `CHANGELOG.md` for every change.
* Never edit `web/wheels/` or `web/pyodide/` by hand; regenerate them with `scripts/build_web.py`.
