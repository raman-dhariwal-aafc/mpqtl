"""Honest validation: resampling stability of QTL calls (with a permutation null) and nested cross-validation.

Everything that looks at the phenotype (peak selection, thresholds, tuning) happens INSIDE the training fold.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
import pandas as pd
from .scan import Scanner, multi_qtl, _covariate_matrix


@dataclass
class StabilityResult:
    freq: np.ndarray            # resample inclusion probability per marker
    null_max: np.ndarray        # max RIP anywhere under phenotype permutation (one value per null run)
    n_sub: int
    frac: float
    window: float

    def null_quantile(self, q=0.95):
        return float(np.quantile(self.null_max, q)) if len(self.null_max) else float("nan")


def _subsample(rng, n, frac, strata):
    if strata is None:
        return np.sort(rng.choice(n, int(round(frac * n)), replace=False))
    out = []
    for g in np.unique(strata):
        idx = np.flatnonzero(strata == g)
        out.append(rng.choice(idx, max(int(round(frac * len(idx))), 2), replace=False))
    return np.sort(np.concatenate(out))


def _rip(pop, trait, thr, model, encoding, covar_cols, strata, n_sub, frac, window, rng, pheno_override=None, max_qtl=8):
    chrom, cm = pop.chrom, pop.cm
    freq = np.zeros(pop.m)
    for _ in range(n_sub):
        rows = _subsample(rng, pop.n, frac, strata)
        q = multi_qtl(pop, trait, thr, model, encoding, covar_cols, strata, rows, max_qtl=max_qtl, refine=False)
        flag = np.zeros(pop.m, bool)      # each subsample counts at most once per position
        for _, r in q.iterrows():
            flag |= (chrom == r["chr"]) & (np.abs(cm - r["cM"]) <= window)
        freq += flag / n_sub
    return freq


def stability_selection(pop, trait, thr, model="hk", encoding="founder", covar_cols=None, strata=None,
                        n_sub=100, frac=0.5, window=5.0, n_null=10, n_sub_null=20, seed=0):
    """Repeat the whole stepwise QTL search on random subsamples (default 50%, stratified by family for NAM).
    `freq` = how often each position falls within `window` cM of a called QTL. The permutation null reruns the same
    procedure on phenotype-shuffled data and records the largest frequency seen anywhere (calibration of 'appears k times')."""
    rng = np.random.default_rng(seed)
    freq = _rip(pop, trait, thr, model, encoding, covar_cols, strata, n_sub, frac, window, rng)
    nulls = []
    for _ in range(n_null):
        pp = pop.subset(np.arange(pop.n)); y = pp.pheno[trait].to_numpy(float).copy()
        if strata is None: y = y[rng.permutation(len(y))]
        else:
            for g in np.unique(strata):
                ix = np.flatnonzero(strata == g); y[ix] = y[ix][rng.permutation(len(ix))]
        pp.pheno = pp.pheno.copy(); pp.pheno[trait] = y
        nulls.append(_rip(pp, trait, thr, model, encoding, covar_cols, strata, n_sub_null, frac, window, rng).max())
    return StabilityResult(freq, np.array(nulls), n_sub, frac, window)


# ---------------- nested cross-validation ----------------
def _models(names, seed):
    from sklearn.linear_model import RidgeCV, LassoCV, ElasticNetCV
    from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
    from sklearn.neural_network import MLPRegressor
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    cat = {
        "ridge_all": lambda: make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(0, 5, 11))),
        "lasso_all": lambda: make_pipeline(StandardScaler(), LassoCV(cv=3, n_alphas=25, max_iter=3000, random_state=seed)),
        "enet_all": lambda: make_pipeline(StandardScaler(), ElasticNetCV(cv=3, l1_ratio=[.3, .7], n_alphas=20, max_iter=3000, random_state=seed)),
        "rf_sel": lambda: RandomForestRegressor(300, min_samples_leaf=3, max_features=0.5, random_state=seed, n_jobs=1),
        "gbm_sel": lambda: HistGradientBoostingRegressor(max_iter=150, learning_rate=0.05, max_depth=3, random_state=seed),
        "mlp_sel": lambda: make_pipeline(StandardScaler(), MLPRegressor(hidden_layer_sizes=(32, 16), alpha=1e-1, early_stopping=True,
                                          max_iter=600, random_state=seed)),
        "ridge_sel": lambda: make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-2, 4, 13))),
    }
    return {k: cat[k] for k in names}


def _cols(P, idx, ref=0):
    return np.hstack([P[:, i, 1:] for i in idx]) if len(idx) else np.zeros((len(P), 0))


def nested_cv(pop, trait, models=("ridge_all", "ridge_sel", "rf_sel", "gbm_sel", "mlp_sel"), n_outer=5, repeats=2,
              cv="kfold", covar_cols=None, top_k=8, nperm=100, seed=0, model="hk", progress=None):
    """Out-of-fold prediction with selection, thresholds and tuning refit inside every training fold.
    cv='group' leaves out whole groups (e.g. NAM families / populations) to test transfer across populations.
    Models: scan_ols (conventional: significant stepwise QTL -> OLS), *_sel (ML on top_k stepwise QTL),
    *_all (penalised regression on all markers), plus a mean-only baseline."""
    from sklearn.model_selection import KFold, GroupKFold
    y_all = pop.pheno[trait].to_numpy(float); ok = np.flatnonzero(~np.isnan(y_all))
    names = [m for m in models if m != "scan_ols"]; factories = _models(names, seed)
    Zcov = _covariate_matrix(pop, np.arange(pop.n), covar_cols)[:, 1:] if (covar_cols and cv == "kfold") else np.zeros((pop.n, 0))
    strata = pop.groups.values if pop.groups is not None else None
    rows_out = []
    if cv == "group":
        if pop.groups is None: raise ValueError("cv='group' needs pop.groups")
        splitters = [list(GroupKFold(n_splits=min(n_outer, pop.groups.nunique())).split(ok, groups=pop.groups.values[ok]))]
    else:
        splitters = [list(KFold(n_outer, shuffle=True, random_state=seed + r).split(ok)) for r in range(repeats)]
    for rep, splits in enumerate(splitters):
        pred = {k: np.full(pop.n, np.nan) for k in list(factories) + ["scan_ols", "mean_only"]}
        for fi, (tr, te) in enumerate(splits):
            tr, te = ok[tr], ok[te]
            ytr = y_all[tr]
            sc = Scanner(pop, trait, model, "founder", covar_cols if cv == "kfold" else None, tr, strata)
            thr = float(np.quantile(sc.permutation_max(nperm, seed + fi), 0.95))
            q = multi_qtl(pop, trait, 0.0, model, "founder", covar_cols if cv == "kfold" else None, strata, tr,
                          max_qtl=top_k, refine=False)
            sel_all = list(q["index"]); sel_sig = list(q.loc[q["LOD"] >= thr, "index"])
            Ptr, Pte = pop.probs[tr], pop.probs[te]
            ztr, zte = Zcov[tr], Zcov[te]
            def feats(idx): return (np.hstack([_cols(Ptr, idx), ztr]), np.hstack([_cols(Pte, idx), zte]))
            pred["mean_only"][te] = ytr.mean()
            Xa, Xb = feats(sel_sig)
            if Xa.shape[1] == 0: pred["scan_ols"][te] = ytr.mean()
            else:
                A = np.hstack([np.ones((len(Xa), 1)), Xa]); b = np.linalg.lstsq(A.T @ A + 1e-6 * np.eye(A.shape[1]), A.T @ ytr, rcond=None)[0]
                pred["scan_ols"][te] = np.hstack([np.ones((len(Xb), 1)), Xb]) @ b
            for name, fac in factories.items():
                if name.endswith("_all"): Xa = np.hstack([Ptr[:, :, 1:].reshape(len(tr), -1), ztr]); Xb = np.hstack([Pte[:, :, 1:].reshape(len(te), -1), zte])
                else: Xa, Xb = feats(sel_all)
                if Xa.shape[1] == 0: pred[name][te] = ytr.mean(); continue
                pred[name][te] = fac().fit(Xa, ytr).predict(Xb)
            if progress: progress(rep, fi)
        yy = y_all[ok]
        for k, p in pred.items():
            pp = p[ok]; sse = ((yy - pp) ** 2).sum(); sst = ((yy - yy.mean()) ** 2).sum()
            r = np.corrcoef(yy, pp)[0, 1] if np.std(pp) > 0 else 0.0
            rows_out.append({"model": k, "repeat": rep, "r": r, "R2": 1 - sse / sst})
    return pd.DataFrame(rows_out)
