"""Phenotypic variance explained (PVE) by QTL: combined population and per group (e.g. each NAM family / RIL).

Definitions (all relative to the total variance of the trait in the analysed lines):
  partial_pve[k] = (RSS without QTL k - RSS of full model) / TSS   (drop-one, other QTL and covariates kept)
  total_pve      = R2 of covariates + all QTL; adj_total_pve = adjusted for the number of fitted columns
In-sample estimates are biased upward when QTL were selected on the same data (Beavis effect): compare with the
out-of-fold R2 from `nested_cv` and treat in-sample values as upper bounds, especially for small groups.
"""
import numpy as np
import pandas as pd
from .scan import _covariate_matrix


def _blocks(pop, rows, idx, encoding):
    out = []
    for i in idx:
        P = pop.probs[rows, i, :].astype(float)
        if encoding == "founder":
            present = np.flatnonzero(P.mean(0) > 0.01)
            out.append(P[:, present[1:]] if len(present) > 1 else np.zeros((len(P), 0)))
        elif encoding == "common":
            c = int(pop.meta.get("common_founder", 0)); out.append(1.0 - P[:, c:c + 1])
        else:
            out.append((P * np.where(pop.founder_snp[i] < 0, 0.5, pop.founder_snp[i])).sum(1, keepdims=True))
    return out


def _rss(y, cols):
    A = np.hstack([np.ones((len(y), 1))] + cols) if cols else np.ones((len(y), 1))
    beta, _, rk, _ = np.linalg.lstsq(A, y, rcond=1e-9)
    r = y - A @ beta
    return float(r @ r), int(rk)


def pve(pop, trait, idx, covar_cols=None, encoding="founder", rows=None):
    y_all = pop.pheno[trait].to_numpy(float)
    rows = np.arange(pop.n) if rows is None else np.asarray(rows)
    rows = rows[~np.isnan(y_all[rows])]; y = y_all[rows]; n = len(y)
    tss = float(((y - y.mean()) ** 2).sum())
    cov = [] if not covar_cols else [_covariate_matrix(pop, rows, covar_cols)[:, 1:]]
    if cov and cov[0].shape[1] == 0: cov = []
    B = _blocks(pop, rows, idx, encoding)
    rss_full, rk_full = _rss(y, cov + B)
    rss_cov, rk_cov = _rss(y, cov)
    partial = []
    for k in range(len(idx)):
        rss_k, _ = _rss(y, cov + B[:k] + B[k + 1:])
        partial.append((rss_k - rss_full) / tss)
    adj = 1 - (rss_full / max(n - rk_full, 1)) / (tss / (n - 1))
    return {"n": n, "total_pve": 1 - rss_full / tss, "adj_total_pve": adj, "covariate_pve": 1 - rss_cov / tss,
            "partial_pve": partial, "df": rk_full}


def pve_table(pop, trait, qtl, covar_cols=None, encoding="founder", min_group=30):
    """Long table of PVE: scope 'combined' and one scope per group (pop.groups), one row per QTL plus 'ALL QTL'."""
    idx = list(qtl["index"].astype(int)); labels = [f"chr{r.chr}:{r.cM:.0f}" for r in qtl.itertuples()]
    scopes = [("combined", None, covar_cols)]
    if pop.groups is not None:
        for g in sorted(pop.groups.unique()):
            r = np.flatnonzero(pop.groups.values == g)
            if len(r) >= min_group: scopes.append((str(g), r, None))
    rows = []
    for name, r, cc in scopes:
        s = pve(pop, trait, idx, cc, encoding, r)
        for lab, v in zip(labels, s["partial_pve"]):
            rows.append({"scope": name, "n": s["n"], "QTL": lab, "partial_pve": v})
        rows.append({"scope": name, "n": s["n"], "QTL": "ALL QTL (adj.)", "partial_pve": s["adj_total_pve"]})
    return pd.DataFrame(rows)
