"""Simulation benchmark: power, false positives, position error and interval coverage against known QTL."""
import time
import numpy as np
import pandas as pd
from .simulate import simulate, reconstruction_accuracy
from .scan import scan, multi_qtl

METHODS = {"hk-founder": ("hk", "founder"), "hk-snp": ("hk", "snp"), "lmm-founder": ("lmm", "founder"), "hk-common": ("hk", "common"), "lmm-common": ("lmm", "common")}


def evaluate(pop, calls, tol=10.0):
    used, tp, err, cov_lod, cov_bayes, w_lod, w_bayes = set(), 0, [], [], [], [], []
    for r in calls.itertuples():
        best, bd = None, 1e9
        for k, q in enumerate(pop.truth):
            d = abs(q["cM"] - r.cM)
            if q["chr"] == r.chr and d <= tol and k not in used and d < bd: best, bd = k, d
        if best is not None:
            used.add(best); tp += 1; t = pop.truth[best]["cM"]; err.append(bd)
            cov_lod.append(r.lod_lo <= t <= r.lod_hi); cov_bayes.append(r.bayes_lo <= t <= r.bayes_hi)
            w_lod.append(r.lod_hi - r.lod_lo); w_bayes.append(r.bayes_hi - r.bayes_lo)
    return {"true_qtl": len(pop.truth), "called": len(calls), "tp": tp, "fp": len(calls) - tp,
            "err_cM": np.mean(err) if err else np.nan, "cover_lod": np.mean(cov_lod) if cov_lod else np.nan,
            "cover_bayes": np.mean(cov_bayes) if cov_bayes else np.nan,
            "width_lod": np.mean(w_lod) if w_lod else np.nan, "width_bayes": np.mean(w_bayes) if w_bayes else np.nan}


def run_benchmark(kind="magic", reps=10, methods=("hk-founder", "hk-snp"), n=300, h2=0.5, n_qtl=4, seed0=100,
                  nperm=200, **simkw):
    rows = []
    for rep in range(reps):
        pop = simulate(kind, n=n, h2=h2, n_qtl=n_qtl, seed=seed0 + rep, **simkw)
        cov = ["family"] if kind == "nam" else None; strata = pop.groups.values if kind == "nam" else None
        acc = reconstruction_accuracy(pop)
        for name in methods:
            model, enc = METHODS[name]; t = time.time()
            r = scan(pop, "y", model, enc, covar_cols=cov, nperm=nperm, strata=strata, seed=rep)
            calls = multi_qtl(pop, "y", r.thresholds[0.05], model, enc, cov, strata)
            rows.append({"kind": kind, "method": name, "rep": rep, "h2": h2, "n": n, "recon_acc": acc,
                         "sec": time.time() - t, **evaluate(pop, calls)})
    return pd.DataFrame(rows)


def summarize(df):
    g = df.groupby(["kind", "method"])
    out = g.agg(reps=("rep", "nunique"), power=("tp", "sum"), true=("true_qtl", "sum"), fp_per_run=("fp", "mean"),
                err_cM=("err_cM", "mean"), cover_lod=("cover_lod", "mean"), cover_bayes=("cover_bayes", "mean"),
                width_lod=("width_lod", "mean"), width_bayes=("width_bayes", "mean"), sec=("sec", "mean")).reset_index()
    out["power"] = out["power"] / out["true"]; return out.drop(columns="true")
