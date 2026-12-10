"""QTL scanning on founder probabilities.

Models
  hk   : Haley-Knott regression, multi-df (K-1 founder columns) with covariates.
  lmm  : same, after whitening by a leave-one-chromosome-out (LOCO) kinship (P3D: variance ratio fitted once per chromosome).
Encodings
  founder : K-1 founder-probability columns (multi-allelic, what NAM/MAGIC need)
  snp     : expected SNP dosage (1 df; what a biallelic GWAS-style analysis sees)
Significance: permutation of covariate-adjusted residuals (within strata for hk; of whitened residuals for lmm),
genome-wide max-LOD null.
"""
from __future__ import annotations
from dataclasses import dataclass, field
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar


def _covariate_matrix(pop, rows, covar_cols):
    """Intercept + dummy-coded covariates (collinearity is handled later by SVD)."""
    Z = [np.ones((len(rows), 1))]
    if covar_cols and pop.covar is not None:
        df = pop.covar.loc[pop.pheno.index[rows], list(covar_cols)]
        Z.append(pd.get_dummies(df, drop_first=True, dtype=float).to_numpy(float))
    return np.hstack(Z)


def _basis(Z):
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    return U[:, s > 1e-8 * s[0]]


def _design(pop, rows, encoding, sl=None):
    P = pop.probs[rows] if sl is None else pop.probs[rows][:, sl, :]
    if encoding == "founder":
        ref = int(np.argmax(P.sum((0, 1))))
        keep = [k for k in range(P.shape[2]) if k != ref]
        return P[:, :, keep], ref
    if encoding == "common":     # 1 df: probability of NOT carrying the common parent's allele (ICIM-style A vs B contrast)
        c = int(pop.meta.get("common_founder", 0))
        return 1.0 - P[:, :, c:c + 1], None
    if encoding == "snp":
        if pop.founder_snp is None:
            raise ValueError("encoding='snp' needs founder SNP alleles")
        f = np.where(pop.founder_snp < 0, 0.5, pop.founder_snp).astype(np.float32)
        if sl is not None: f = f[sl]
        return (P * f[None]).sum(2, keepdims=True), None
    raise ValueError(encoding)


class _Engine:
    """Fixed X and Z; fast LOD for many y (permutations)."""
    def __init__(self, y, Z, X, chunk=256):
        n, m, p = X.shape
        U, s, _ = np.linalg.svd(Z, full_matrices=False)
        self.Q = U[:, s > 1e-8 * s[0]]
        self.n, self.m, self.p, self.q = n, m, p, self.Q.shape[1]
        self.Xr = np.empty((n, m, p), np.float32)
        XtX = np.empty((m, p, p))
        for a in range(0, m, chunk):
            Xc = X[:, a:a + chunk, :].astype(np.float64)
            mc = Xc.shape[1]
            X2 = Xc.reshape(n, -1)
            X2 = X2 - self.Q @ (self.Q.T @ X2)
            Xc = X2.reshape(n, mc, p)
            self.Xr[:, a:a + mc] = Xc
            XtX[a:a + mc] = np.einsum("nmp,nmq->mpq", Xc, Xc)
        self.XtX = XtX
        self._finish()
        self.yr = self.proj(y)

    def _finish(self):
        XtX, p, n = self.XtX, self.p, self.n
        diag = np.einsum("mpp->mp", XtX)
        self.peff = np.maximum((diag > 1e-6 * n * 0.05).sum(1), 1)
        scale = np.clip(diag, 0, None).mean(1) + 1e-12
        self.XtXi = np.linalg.inv(XtX + 1e-7 * scale[:, None, None] * np.eye(p)[None])

    def condition(self, E):
        """New engine with extra covariate columns E (n x e) projected out incrementally (no rebuild of all markers)."""
        R = E - self.Q @ (self.Q.T @ E)
        U, sv, _ = np.linalg.svd(R, full_matrices=False)
        keep = sv > 1e-8 * max(float(sv.max()) if len(sv) else 0.0, 1e-12)
        Qn = U[:, keep]
        new = object.__new__(_Engine)
        new.n, new.m, new.p = self.n, self.m, self.p
        if Qn.shape[1] == 0:
            new.Q, new.q, new.Xr, new.XtX, new.yr = self.Q, self.q, self.Xr, self.XtX, self.yr
        else:
            X2 = self.Xr.reshape(self.n, -1)
            C = (Qn.T.astype(np.float32) @ X2)
            new.Xr = (X2 - Qn.astype(np.float32) @ C).reshape(self.Xr.shape)
            C3 = C.reshape(-1, self.m, self.p).astype(np.float64)
            new.XtX = self.XtX - np.einsum("kmp,kmq->mpq", C3, C3)
            new.Q = np.hstack([self.Q, Qn]); new.q = new.Q.shape[1]
            new.yr = self.yr - Qn @ (Qn.T @ self.yr)
        new._finish()
        return new

    def proj(self, y):
        return y - self.Q @ (self.Q.T @ y)

    def lod(self, yr=None, full=False):
        yr = self.yr if yr is None else yr
        xty = np.einsum("nmp,n->mp", self.Xr, yr.astype(np.float32)).astype(np.float64)
        ess = np.einsum("mp,mpq,mq->m", xty, self.XtXi, xty)
        yy = float(yr @ yr)
        ess = np.clip(ess, 0, yy * (1 - 1e-9))
        lod = self.n / 2.0 * np.log10(yy / (yy - ess))
        if not full:
            return lod
        rss = yy - ess
        dfd = np.maximum(self.n - self.q - self.peff, 1)
        F = (ess / self.peff) / (rss / dfd)
        return lod, stats.f.sf(F, self.peff, dfd)


def _reml_delta(yt, Zt, lam):
    n, q = Zt.shape
    def nll(ld):
        d = np.exp(ld); w = 1.0 / (lam + d)
        ZtW = Zt.T * w
        A = ZtW @ Zt
        beta = np.linalg.solve(A, ZtW @ yt)
        r = yt - Zt @ beta
        s2 = (r * w) @ r / (n - q)
        return 0.5 * ((n - q) * np.log(s2) + np.log(lam + d).sum() + np.linalg.slogdet(A)[1])
    res = minimize_scalar(nll, bounds=(-7, 7), method="bounded")
    return float(np.exp(res.x))


@dataclass
class ScanResult:
    lod: np.ndarray
    pval: np.ndarray
    markers: pd.DataFrame
    trait: str
    model: str
    encoding: str
    n: int
    thresholds: dict = field(default_factory=dict)   # alpha -> LOD
    perm_max: np.ndarray | None = None
    delta: dict = field(default_factory=dict)        # LMM: chr -> variance ratio
    ref_founder: int | None = None

    def threshold(self, alpha=0.05):
        return self.thresholds.get(alpha, None)

    def table(self):
        t = self.markers.copy(); t["LOD"] = self.lod; t["p"] = self.pval
        return t


class Scanner:
    def __init__(self, pop, trait, model="hk", encoding="founder", covar_cols=None, rows=None, strata=None, extra=None, only_chr=None):
        y_all = pop.pheno[trait].to_numpy(float)
        rows = np.arange(pop.n) if rows is None else np.asarray(rows)
        rows = rows[~np.isnan(y_all[rows])]
        self.pop, self.rows, self.trait, self.model, self.encoding = pop, rows, trait, model, encoding
        y = y_all[rows]
        Z = _covariate_matrix(pop, rows, covar_cols)
        if extra is not None:
            Z = np.hstack([Z, np.asarray(extra)[rows]])
        Z = _basis(Z)
        self.only_chr = only_chr
        self.sl = pop.chr_slices()[only_chr] if only_chr is not None else None
        X, self.ref = _design(pop, rows, encoding, self.sl)
        self.strata = None if strata is None else np.asarray(strata)[rows]
        self.engines, self.delta = [], {}
        if model == "hk":
            self.engines.append((self.sl if self.sl is not None else slice(0, pop.m), _Engine(y, Z, X)))
        elif model == "lmm":
            self._build_lmm(pop, rows, y, Z, X)
        else:
            raise ValueError(model)
        self.n = len(rows)

    def _build_lmm(self, pop, rows, y, Z, X):
        P = pop.probs[rows]
        G = (P - P.mean(0, keepdims=True)).astype(np.float32)
        sl = pop.chr_slices()
        Kc = {c: (lambda g: g @ g.T)(G[:, s, :].reshape(len(rows), -1)) for c, s in sl.items()}
        Ktot = sum(Kc.values())
        for c, s in sl.items():
            if self.only_chr is not None and c != self.only_chr: continue
            Kl = Ktot - Kc[c]
            Kl = Kl / np.mean(np.diag(Kl))
            lam, U = np.linalg.eigh(Kl.astype(np.float64)); lam = np.clip(lam, 0, None)
            yt, Zt = U.T @ y, U.T @ Z
            d = _reml_delta(yt, Zt, lam); self.delta[c] = d
            w = 1.0 / np.sqrt(lam + d)
            Xc = X if self.only_chr is not None else X[:, s, :]; mc, p = Xc.shape[1], Xc.shape[2]
            Xt = (U.T @ Xc.reshape(len(rows), -1).astype(np.float64)).reshape(len(rows), mc, p)
            self.engines.append((s, _Engine(w * yt, w[:, None] * Zt, w[:, None, None] * Xt)))

    def lod(self):
        lod = np.zeros(self.pop.m); pv = np.ones(self.pop.m)
        for s, e in self.engines:
            lod[s], pv[s] = e.lod(full=True)
        return lod, pv

    def permutation_max(self, nperm=1000, seed=0):
        rng = np.random.default_rng(seed)
        out = np.empty(nperm)
        base = [(e, e.yr.copy()) for _, e in self.engines]
        groups = None
        if self.model == "hk" and self.strata is not None:
            groups = [np.flatnonzero(self.strata == g) for g in np.unique(self.strata)]
        for b in range(nperm):
            mx = 0.0
            for e, yr in base:
                if groups is None:
                    yp = yr[rng.permutation(len(yr))]
                else:
                    yp = yr.copy()
                    for gi in groups:
                        yp[gi] = yr[gi][rng.permutation(len(gi))]
                mx = max(mx, e.lod(yp).max())
            out[b] = mx
        return out


def scan(pop, trait, model="hk", encoding="founder", covar_cols=None, nperm=0, alphas=(0.05, 0.1),
         seed=0, strata=None, rows=None):
    sc = Scanner(pop, trait, model, encoding, covar_cols, rows, strata)
    lod, pv = sc.lod()
    res = ScanResult(lod, pv, pop.markers, trait, model, encoding, sc.n, delta=sc.delta, ref_founder=sc.ref)
    if nperm:
        pm = sc.permutation_max(nperm, seed)
        res.perm_max = pm
        res.thresholds = {a: float(np.quantile(pm, 1 - a)) for a in alphas}
    return res


def find_peaks(res, thr=None, min_sep=10.0, drop=1.5, bayes=0.95, max_peaks=50):
    """Greedy peak picking with cM non-maximum suppression; reports 1.5-LOD and Bayes credible intervals."""
    from .finemap import lod_support_interval, bayes_interval
    mk = res.markers; chrom = mk["chr"].astype(str).to_numpy(); cm = mk["cM"].to_numpy(float)
    thr = res.thresholds.get(0.05, 0.0) if thr is None else thr
    lod = res.lod.copy(); rows = []
    avail = np.ones(len(lod), bool)
    while len(rows) < max_peaks:
        i = int(np.argmax(np.where(avail, lod, -np.inf)))
        if not avail[i] or lod[i] < thr: break
        sl = np.flatnonzero(chrom == chrom[i])
        lo, hi = lod_support_interval(res.lod[sl], cm[sl], int(np.flatnonzero(sl == i)[0]), drop)
        b = bayes_interval(res.lod[sl], cm[sl], bayes)
        rows.append({"chr": chrom[i], "marker": mk["marker"].iloc[i], "index": i, "cM": cm[i], "LOD": lod[i],
                     "p": res.pval[i], "lod_lo": lo, "lod_hi": hi, "bayes_lo": b[0], "bayes_hi": b[1]})
        avail &= ~((chrom == chrom[i]) & (np.abs(cm - cm[i]) <= min_sep))
    return pd.DataFrame(rows)


def _marker_columns(pop, idx, encoding="founder"):
    """Full-population columns (n_all, q) for the markers in `idx`, used as conditioning covariates."""
    cols = []
    for i in idx:
        P = pop.probs[:, i, :]
        if encoding == "founder": cols.append(P[:, 1:])
        elif encoding == "common": cols.append(1.0 - P[:, int(pop.meta.get("common_founder", 0)):int(pop.meta.get("common_founder", 0)) + 1])
        else: cols.append((P * np.where(pop.founder_snp[i] < 0, .5, pop.founder_snp[i])).sum(1, keepdims=True))
    return np.hstack(cols).astype(np.float64)


def multi_qtl(pop, trait, thr, model="hk", encoding="founder", covar_cols=None, strata=None, rows=None,
              max_qtl=10, refine=True, min_sep=5.0, drop=1.5, bayes=0.95, fast=True):
    """Stepwise multi-QTL search (forward selection conditional on previously found QTL, then refinement passes that
    re-scan each QTL's chromosome conditional on all the others). Removes ghost peaks created by long linkage blocks.
    Returns a DataFrame of QTL with conditional LOD, 1.5-LOD and Bayes intervals.
    fast=True (default, hk model) conditions incrementally and scans single chromosomes where possible; results equal
    the reference implementation (fast=False) up to float32 rounding."""
    from .finemap import lod_support_interval, bayes_interval
    chrom = pop.chrom; cm = pop.cm; sel = []
    use_fast = fast and model == "hk"
    if use_fast:
        base = Scanner(pop, trait, model, encoding, covar_cols, rows, strata, None)
        eng, used = base.engines[0][1], base.rows
    for _ in range(max_qtl):
        if use_fast:
            lod = eng.lod().copy()
        else:
            ex = _marker_columns(pop, sel, encoding) if sel else None
            lod, _p = Scanner(pop, trait, model, encoding, covar_cols, rows, strata, ex).lod(); lod = lod.copy()
        for i in sel: lod[(chrom == chrom[i]) & (np.abs(cm - cm[i]) <= min_sep)] = -1
        i = int(np.argmax(lod))
        if lod[i] < thr: break
        sel.append(i)
        if use_fast: eng = eng.condition(_marker_columns(pop, [i], encoding)[used])
    def cond_scan(others, c):
        ex = _marker_columns(pop, others, encoding) if others else None
        return Scanner(pop, trait, model, encoding, covar_cols, rows, strata, ex, only_chr=c if use_fast else None).lod()
    out = []
    if refine and len(sel) > 1:
        for _ in range(2):
            for k in range(len(sel)):
                lod, _p = cond_scan(sel[:k] + sel[k + 1:], chrom[sel[k]])
                sl = np.flatnonzero(chrom == chrom[sel[k]])
                sel[k] = int(sl[np.argmax(lod[sl])])
    for k, i in enumerate(sel):
        lod, pv = cond_scan(sel[:k] + sel[k + 1:], chrom[i])
        sl = np.flatnonzero(chrom == chrom[i]); j = int(np.flatnonzero(sl == i)[0])
        lo, hi = lod_support_interval(lod[sl], cm[sl], j, drop); b = bayes_interval(lod[sl], cm[sl], bayes)
        out.append({"chr": chrom[i], "marker": pop.markers["marker"].iloc[i], "index": i, "cM": cm[i], "LOD": lod[i],
                    "p": pv[i], "lod_lo": lo, "lod_hi": hi, "bayes_lo": b[0], "bayes_hi": b[1]})
    return pd.DataFrame(out).sort_values(["LOD"], ascending=False).reset_index(drop=True) if out else pd.DataFrame(
        columns=["chr", "marker", "index", "cM", "LOD", "p", "lod_lo", "lod_hi", "bayes_lo", "bayes_hi"])
