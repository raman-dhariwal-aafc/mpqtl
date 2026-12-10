"""Glue between the web page and namagic. Runs inside Pyodide (Web Worker). All functions take/return JSON strings."""
import json, os, shutil, warnings
import numpy as np
warnings.filterwarnings("ignore")
from namagic import simulate
from namagic.io import from_tables, from_parent_coded
from namagic.pipeline import run_analysis
from namagic.hmm import reconstruction_confidence

POP = None
ANN = None
OUT = "/tmp/out"


def _info(p):
    conf = reconstruction_confidence(p.probs)
    return {"summary": p.summary(), "qc": p.qc, "meta": {k: v for k, v in p.meta.items() if k in ("eps", "switch_scale", "map_units", "cm_per_mb")},
            "recon_conf_mean": float(conf.mean()), "recon_conf_min": float(conf.min()),
            "traits": list(p.pheno.columns), "groups": None if p.groups is None else sorted(set(map(str, p.groups))),
            "has_snp": p.founder_snp is not None, "n_founders": p.K,
            "covar_cols": [] if p.covar is None else list(p.covar.columns),
            "input_format": p.meta.get("input_format"), "conversion": p.meta.get("conversion"), "is_nam": p.kind == "nam" and bool(p.meta.get("common_parent_shared", True)),
            "hmm_by_group": p.meta.get("hmm_by_group")}


def load_demo(opts_json):
    global POP
    o = json.loads(opts_json)
    POP = simulate(o.get("kind", "magic"), n=int(o.get("n", 400)), n_qtl=int(o.get("qtl", 3)), h2=float(o.get("h2", 0.6)),
                   seed=int(o.get("seed", 1)), n_epi=int(o.get("epi", 0)), qtl_mode=o.get("qtl_mode") or None)
    return json.dumps(_info(POP))


def load_tables(opts_json):
    """Files written by the page to /data. calls: geno.csv founders.csv map.csv pheno.csv [groups.csv families.csv covar.csv];
    parent_ab: geno.csv map.csv pheno.csv groups.csv families.csv [covar.csv]."""
    global POP
    o = json.loads(opts_json)
    ex = lambda f: f"/data/{f}" if os.path.exists(f"/data/{f}") else None
    common = dict(kind=o.get("kind", "magic"), map_units=o.get("map_units", "cM"), cm_per_mb=float(o.get("cm_per_mb", 4.0)),
                  switch_scale=o.get("switch_scale"), eps=o.get("eps"), covar=ex("covar.csv"))
    if o.get("format") == "parent_ab":
        if not (ex("groups.csv") and ex("families.csv")): raise RuntimeError("parent-coded data needs the groups file and the families table")
        POP = from_parent_coded("/data/geno.csv", "/data/map.csv", "/data/pheno.csv", "/data/groups.csv", "/data/families.csv",
                                code_a=o.get("code_a", "A"), code_b=o.get("code_b", "B"), **common)
    else:
        POP = from_tables("/data/geno.csv", "/data/founders.csv", "/data/map.csv", "/data/pheno.csv", groups=ex("groups.csv"), families=ex("families.csv"),
                          allowed_by_group=bool(o.get("nam_restrict", False)), **common)
    return json.dumps(_info(POP))


def export_converted(opts_json):
    """A/B translation of the imported raw calls (A = common parent / first founder) + allele map, as CSV text."""
    from namagic.convert import export_ab
    if POP is None: raise RuntimeError("load data first")
    files = {k: v.to_csv(index_label="line") for k, v in export_ab(POP).items()}
    if POP.allele_map is not None: files["allele_map.csv"] = POP.allele_map.to_csv(index=False)
    return json.dumps(files)


def load_annotation(opts_json):
    """Gene models (GFF3 or .gz) + optional functional table / GO names, or a simulated annotation for the demo."""
    global ANN
    from namagic.annotate import Annotation, simulate_annotation
    o = json.loads(opts_json)
    if o.get("simulated"):
        if POP is None: raise RuntimeError("load data first")
        ANN = simulate_annotation(POP, plant=bool(POP.truth))
    else:
        ex = lambda f: f"/data/{f}" if os.path.exists(f"/data/{f}") else None
        ANN = Annotation.from_files("/data/gff.gff", ex("functional.csv"), ex("go_names.csv"), o.get("term_cols") or None)
    return json.dumps(ANN.summary())


def run(opts_json):
    o = json.loads(opts_json)
    if POP is None: raise RuntimeError("load data first")
    shutil.rmtree(OUT, ignore_errors=True)
    methods = [m for m in o.get("methods", ["hk-founder"])]
    res = run_analysis(POP, o["trait"], OUT, methods=methods, nperm=int(o.get("nperm", 300)), n_sub=int(o.get("n_sub", 20)),
                       n_null=int(o.get("n_null", 3)), n_sub_null=int(o.get("n_sub_null", 6)), cv=bool(o.get("cv", False)),
                       cv_repeats=1, covar_cols=o.get("covar") or None, seed=int(o.get("seed", 1)), epistasis=bool(o.get("epistasis", False)),
                       grid_cM=float(o.get("grid", 10.0)),
                       annotation=ANN if o.get("annotate") else None, ann_interval=o.get("ann_interval", "lod"), ann_pad_kb=float(o.get("ann_pad_kb", 0)),
                       keywords=[k.strip() for k in o.get("keywords", "").split(",") if k.strip()] or None, enrich_perm=int(o.get("enrich_perm", 3000)))
    files = {f: open(os.path.join(OUT, f)).read() for f in sorted(os.listdir(OUT))
             if f.endswith(".csv") or f.endswith(".html")}
    rep = next(f for f in files if f.startswith("report_"))
    return json.dumps({"report": files.pop(rep), "report_name": rep, "files": files})
