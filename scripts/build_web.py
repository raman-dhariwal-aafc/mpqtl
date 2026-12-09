#!/usr/bin/env python3
"""Build everything the static web app needs in web/:  python scripts/build_web.py [--pyodide-dir DIR | --pyodide-tarball FILE_OR_URL]

* builds the namagic wheel from this repo and fetches the pinned plotly wheel -> web/wheels/ + manifest.json
* optionally trims a Pyodide distribution to what namagic needs -> web/pyodide/  (about 40 MB; needed once, and again only when upgrading Pyodide)
Pyodide releases: https://github.com/pyodide/pyodide/releases  (file: pyodide-<version>.tar.bz2)
"""
import argparse, glob, json, os, shutil, subprocess, sys, tarfile, tempfile, urllib.request
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WEB = os.path.join(ROOT, "web")
NEEDED = ["numpy", "scipy", "pandas", "scikit-learn", "micropip", "narwhals", "packaging"]
CORE = ["pyodide.js", "pyodide.mjs", "pyodide.asm.mjs", "pyodide.asm.wasm", "python_stdlib.zip", "package.json"]


def build_wheels():
    out = os.path.join(WEB, "wheels"); os.makedirs(out, exist_ok=True)
    for f in glob.glob(os.path.join(out, "*.whl")): os.remove(f)
    tmp = tempfile.mkdtemp()
    subprocess.check_call([sys.executable, "-m", "build", "--wheel", "--outdir", tmp, ROOT])
    for f in glob.glob(os.path.join(tmp, "*.whl")): shutil.copy(f, out)
    req = [l.strip() for l in open(os.path.join(WEB, "requirements-web.txt")) if l.strip() and not l.startswith("#")]
    subprocess.check_call([sys.executable, "-m", "pip", "download", "--no-deps", "--only-binary=:all:", "-d", out] + req)
    wheels = sorted(os.path.basename(f) for f in glob.glob(os.path.join(out, "*.whl")))
    wheels.sort(key=lambda w: w.startswith("namagic"))            # dependencies first, namagic last
    json.dump({"wheels": wheels}, open(os.path.join(out, "manifest.json"), "w"), indent=1)
    print("wheels:", wheels)


def trim_pyodide(src, dst):
    lock = json.load(open(os.path.join(src, "pyodide-lock.json"))); pk = lock["packages"]
    seen, st = set(), list(NEEDED)
    while st:
        n = st.pop()
        if n in seen: continue
        seen.add(n); st += pk[n].get("depends", [])
    shutil.rmtree(dst, ignore_errors=True); os.makedirs(dst)
    for f in CORE: shutil.copy(os.path.join(src, f), dst)
    for n in seen: shutil.copy(os.path.join(src, pk[n]["file_name"]), dst)
    lock["packages"] = {n: pk[n] for n in seen}
    json.dump(lock, open(os.path.join(dst, "pyodide-lock.json"), "w"))
    open(os.path.join(dst, "VERSION.txt"), "w").write(f"Pyodide {lock['info'].get('version')} (Python {lock['info'].get('python')}), trimmed to: {sorted(seen)}\n")
    print("pyodide trimmed:", round(sum(os.path.getsize(os.path.join(dst, f)) for f in os.listdir(dst)) / 1e6, 1), "MB")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--pyodide-dir"); ap.add_argument("--pyodide-tarball"); a = ap.parse_args()
    build_wheels()
    src = a.pyodide_dir
    if a.pyodide_tarball:
        tmp = tempfile.mkdtemp(); path = a.pyodide_tarball
        if path.startswith("http"): path = os.path.join(tmp, "pyodide.tar.bz2"); urllib.request.urlretrieve(a.pyodide_tarball, path)
        with tarfile.open(path, "r:bz2") as t: t.extractall(tmp)
        src = os.path.join(tmp, "pyodide")
    if src: trim_pyodide(src, os.path.join(WEB, "pyodide"))
