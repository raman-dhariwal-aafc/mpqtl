"""Resolution and fine-mapping summaries. Honest about what co-segregation allows."""
import numpy as np
import pandas as pd


def lod_support_interval(lod, cm, i, drop=1.5):
    a = i
    while a > 0 and lod[a - 1] >= lod[i] - drop: a -= 1
    z = i
    while z < len(lod) - 1 and lod[z + 1] >= lod[i] - drop: z += 1
    return float(cm[a]), float(cm[z])


def bayes_interval(lod, cm, prob=0.95):
    """Approximate Bayes credible interval for ONE QTL on the chromosome: posterior ~ 10^LOD (flat prior),
    smallest contiguous span around the maximum holding `prob` of posterior mass."""
    w = 10.0 ** (lod - lod.max()); w /= w.sum()
    i = int(np.argmax(w)); a = z = i; mass = w[i]
    while mass < prob and (a > 0 or z < len(w) - 1):
        left = w[a - 1] if a > 0 else -1; right = w[z + 1] if z < len(w) - 1 else -1
        if left >= right: a -= 1; mass += w[a]
        else: z += 1; mass += w[z]
    return float(cm[a]), float(cm[z])


def founder_effects(pop, trait, marker_index, covar_cols=None):
    """Founder-allele means at a marker (founder-probability regression, no intercept; covariates partialled out),
    reported as deviation from the founder average. SEs are approximate (ignore reconstruction uncertainty)."""
    from .scan import _covariate_matrix
    y = pop.pheno[trait].to_numpy(float); ok = ~np.isnan(y); rows = np.flatnonzero(ok)
    P = pop.probs[rows, marker_index, :].astype(float); yy = y[rows]
    present = P.mean(0) > 0.01
    X = P[:, present]
    Z = _covariate_matrix(pop, rows, covar_cols)[:, 1:]
    if Z.shape[1]:
        Q, _ = np.linalg.qr(Z); yy = yy - Q @ (Q.T @ yy); X = X - Q @ (Q.T @ X) + X.mean(0)
    beta, res, rk, _ = np.linalg.lstsq(X, yy, rcond=None)
    dof = max(len(yy) - rk, 1); s2 = float(((yy - X @ beta) ** 2).sum() / dof)
    se = np.sqrt(np.diag(s2 * np.linalg.pinv(X.T @ X)))
    eff = np.full(pop.K, np.nan); sef = np.full(pop.K, np.nan)
    eff[present] = beta - beta.mean(); sef[present] = se
    return pd.DataFrame({"founder": pop.founders, "effect": eff, "se": sef, "freq": P.mean(0)})


def cosegregation_blocks(probs, chrom, cm, tol=0.1):
    """Group adjacent markers whose founder-probability vectors are (near) identical across all lines.
    Markers in a block cannot be separated by this population. Returns per-marker block ids and a block table."""
    ids = np.zeros(len(chrom), int); b = 0
    for i in range(1, len(chrom)):
        same = chrom[i] == chrom[i - 1] and np.abs(probs[:, i, :] - probs[:, i - 1, :]).max(1).mean() < tol * 0.1
        if not same: b += 1
        ids[i] = b
    df = pd.DataFrame({"block": ids, "chr": chrom, "cM": cm})
    t = df.groupby("block").agg(chr=("chr", "first"), start_cM=("cM", "min"), end_cM=("cM", "max"), markers=("cM", "size")).reset_index()
    return ids, t


def marker_correlation(probs, idx):
    """Correlation between markers (founder-probability vectors flattened) for LD-style heatmaps."""
    X = probs[:, idx, :].reshape(len(probs), len(idx), -1)
    X = X - X.mean(0, keepdims=True)
    n = np.sqrt((X ** 2).sum((0, 2))) + 1e-12
    C = np.einsum("nip,njp->ij", X, X) / n[:, None] / n[None, :]
    return C
