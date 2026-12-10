"""Pairwise (digenic) interaction scan on founder probabilities or SNP dosage.

For each tested pair (a, b): additive model  y ~ Z + A_a + A_b   versus   y ~ Z + A_a + A_b + A_a (x) A_b.
Test: F-test on the interaction columns, LOD_int = n/2 log10(RSS_add / RSS_full); multiplicity by Bonferroni and BH
over all pairs tested. Z = intercept + covariates + (optionally) founder columns of already-found main QTL.

Degrees of freedom: 'founder' encoding has (K-1)^2 interaction df per pair (49 for 8 founders, 25 for a 5-donor NAM);
'snp' has 1 df. 'auto' uses founder only when (K-1)^2 <= n/8, else snp (needs founder SNP alleles).
Pairs on the same chromosome closer than `min_dist` cM are skipped (linkage makes them non-independent).
"""
import numpy as np
import pandas as pd
from scipy import stats
from .scan import _covariate_matrix, _basis


def grid_markers(pop, grid_cM=10.0):
    idx = []
    for c, sl in pop.chr_slices().items():
        cm = pop.cm[sl]; start = sl.start
        for t in np.arange(cm.min(), cm.max() + 1e-9, grid_cM):
            idx.append(start + int(np.argmin(np.abs(cm - t))))
    return sorted(set(idx))


def _enc(pop, rows, i, encoding, ref):
    P = pop.probs[rows, i, :].astype(float)
    if encoding == "common":
        c = int(pop.meta.get("common_founder", 0)); return 1.0 - P[:, c:c + 1]
    if encoding == "snp":
        return (P * np.where(pop.founder_snp[i] < 0, 0.5, pop.founder_snp[i])).sum(1, keepdims=True)
    return np.delete(P, ref, axis=1)


def pairwise_scan(pop, trait, grid_cM=10.0, encoding="auto", covar_cols=None, adjust_idx=None, focus_idx=None,
                  min_dist=20.0, rows=None):
    y_all = pop.pheno[trait].to_numpy(float)
    rows = np.arange(pop.n) if rows is None else np.asarray(rows)
    rows = rows[~np.isnan(y_all[rows])]; n = len(rows); y = y_all[rows]
    if encoding == "auto":
        encoding = "founder" if (pop.K - 1) ** 2 <= n / 8 or pop.founder_snp is None else "snp"
    Z = _covariate_matrix(pop, rows, covar_cols)
    if adjust_idx:
        from .scan import _marker_columns
        Z = np.hstack([Z, _marker_columns(pop, adjust_idx, "founder")[rows]])
    Q = _basis(Z)
    proj = lambda M: M - Q @ (Q.T @ M)
    yr = proj(y)
    ref = int(np.argmax(pop.probs[rows].sum((0, 1))))
    G = grid_markers(pop, grid_cM)
    A = {i: _enc(pop, rows, i, encoding, ref) for i in G}
    R = {i: proj(A[i]) for i in G}
    chrom, cm = pop.chrom, pop.cm
    firsts = list(focus_idx) if focus_idx else G
    out = []
    for a in firsts:
        if a not in A: A[a] = _enc(pop, rows, a, encoding, ref); R[a] = proj(A[a])
        for b in G:
            if b == a or (focus_idx is None and b < a): continue
            if chrom[a] == chrom[b] and abs(cm[a] - cm[b]) < min_dist: continue
            Xadd = np.hstack([R[a], R[b]])
            I = proj((A[a][:, :, None] * A[b][:, None, :]).reshape(n, -1))
            ba, _, rka, _ = np.linalg.lstsq(Xadd, yr, rcond=1e-9); r0 = yr - Xadd @ ba; rss0 = float(r0 @ r0)
            Xf = np.hstack([Xadd, I])
            bf, _, rkf, _ = np.linalg.lstsq(Xf, yr, rcond=1e-9); r1 = yr - Xf @ bf; rss1 = float(r1 @ r1)
            df1, df2 = rkf - rka, n - Q.shape[1] - rkf
            if df1 <= 0 or df2 <= 0 or rss1 <= 0: continue
            F = ((rss0 - rss1) / df1) / (rss1 / df2)
            out.append({"marker1": pop.markers.marker.iloc[a], "chr1": chrom[a], "cM1": cm[a], "idx1": a,
                        "marker2": pop.markers.marker.iloc[b], "chr2": chrom[b], "cM2": cm[b], "idx2": b,
                        "lod_int": n / 2 * np.log10(rss0 / rss1), "F": F, "df1": df1, "df2": df2,
                        "p": float(stats.f.sf(F, df1, df2))})
    df = pd.DataFrame(out)
    if len(df):
        N = len(df); df["p_bonf"] = np.minimum(df.p * N, 1.0)
        o = np.argsort(df.p.values); q = np.empty(N); q[o] = np.minimum.accumulate((df.p.values[o] * N / (np.arange(N) + 1))[::-1])[::-1]
        df["q_bh"] = np.minimum(q, 1.0); df = df.sort_values("p").reset_index(drop=True)
    df.attrs.update({"encoding": encoding, "n": n, "pairs": len(df), "grid_cM": grid_cM})
    return df


def qtl_interactions(pop, trait, idx, covar_cols=None, n_classes=2, rows=None, seed=0):
    """Focused interaction test among already-found QTL (indices `idx`), for populations with many founders.

    At each locus founders are grouped into `n_classes` allele classes by 1-D k-means on their estimated additive effects
    (joint additive model of all QTL + covariates). The interaction test (F-test, (n_classes-1)^2 df per pair) compares
    the additive model (all founder columns of all QTL) with the same model plus class x class products. The class
    definition uses the additive effects only, not the interaction; keep the number of pairs small and read p-values
    (BH-adjusted over the pairs) as approximate. Validated by simulation (see README)."""
    from scipy.cluster.vq import kmeans2
    y_all = pop.pheno[trait].to_numpy(float)
    rows = np.arange(pop.n) if rows is None else np.asarray(rows)
    rows = rows[~np.isnan(y_all[rows])]; n = len(rows); y = y_all[rows]
    Z = _covariate_matrix(pop, rows, covar_cols)
    idx = [int(i) for i in idx]; blocks, present = [], []
    for i in idx:
        P = pop.probs[rows, i, :].astype(float); pr = np.flatnonzero(P.mean(0) > 0.01)
        present.append(pr); blocks.append(P[:, pr[1:]] if len(pr) > 1 else np.zeros((n, 0)))
    A = np.hstack([Z] + blocks)
    beta, _, rk0, _ = np.linalg.lstsq(A, y, rcond=1e-9)
    off = Z.shape[1]; classes = []
    rng_state = np.random.seed(seed)
    for pr, B in zip(present, blocks):
        w = B.shape[1]; eff = np.concatenate([[0.0], beta[off:off + w]]); off += w
        if len(pr) < 2: classes.append(None); continue
        _, lab = kmeans2(eff[:, None], n_classes, minit="++", seed=seed)
        C = np.zeros((n, n_classes)); P = pop.probs[rows][:, :, :].astype(float)
        classes.append((pr, lab))
    out = []
    rss0, rk_a = None, None
    rr = A @ beta; r = y - rr; rss_add = float(r @ r)
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            if classes[a] is None or classes[b] is None: continue
            cols = []
            for k in (a, b):
                pr, lab = classes[k]; P = pop.probs[rows, idx[k], :].astype(float)
                Ck = np.stack([P[:, pr[lab == c]].sum(1) for c in range(n_classes)], 1)[:, 1:]
                cols.append(Ck)
            I = (cols[0][:, :, None] * cols[1][:, None, :]).reshape(n, -1)
            Af = np.hstack([A, I]); bf, _, rkf, _ = np.linalg.lstsq(Af, y, rcond=1e-9); r1 = y - Af @ bf; rss1 = float(r1 @ r1)
            df1, df2 = rkf - rk0, n - rkf
            if df1 <= 0 or df2 <= 0: continue
            F = ((rss_add - rss1) / df1) / (rss1 / df2)
            out.append({"marker1": pop.markers.marker.iloc[idx[a]], "chr1": pop.chrom[idx[a]], "cM1": pop.cm[idx[a]], "idx1": idx[a],
                        "marker2": pop.markers.marker.iloc[idx[b]], "chr2": pop.chrom[idx[b]], "cM2": pop.cm[idx[b]], "idx2": idx[b],
                        "lod_int": n / 2 * np.log10(rss_add / rss1), "F": F, "df1": df1, "df2": df2, "p": float(stats.f.sf(F, df1, df2))})
    df = pd.DataFrame(out)
    if len(df):
        N = len(df); df["p_bonf"] = np.minimum(df.p * N, 1.0)
        o = np.argsort(df.p.values); q = np.empty(N); q[o] = np.minimum.accumulate((df.p.values[o] * N / (np.arange(N) + 1))[::-1])[::-1]
        df["q_bh"] = np.minimum(q, 1.0); df = df.sort_values("p").reset_index(drop=True)
    return df
