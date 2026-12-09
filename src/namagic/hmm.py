"""Founder-haplotype reconstruction for inbred multi-parent lines (forward-backward HMM).

States = founders. Emission: observed SNP allele matches the founder allele with prob 1-eps.
Transition between adjacent markers: switch with prob tau = 1 - exp(-d * switch_scale / 100), d in cM.
`switch_scale` is the expected number of effective breakpoints per 100 cM per line
(NAM RILs ~2, MAGIC ~4-8; tune with `estimate_switch_scale`). Optional `allowed` mask
restricts states per line (e.g. NAM family: common parent + family parent).
"""
import numpy as np


def _emissions(obs, fsnp, eps):
    match = obs[:, :, None] == fsnp[None, :, :]
    E = np.where(match, 1.0 - eps, eps)
    E = np.where((obs < 0)[:, :, None], 1.0, E)
    E = np.where((fsnp < 0)[None, :, :], 1.0, E)
    return E


def reconstruct(line_snp, founder_snp, chrom, cm, eps=0.01, switch_scale=4.0, allowed=None, return_loglik=False):
    n, m = line_snp.shape
    K = founder_snp.shape[1]
    chrom = np.asarray(chrom); cm = np.asarray(cm, float)
    out = np.zeros((n, m, K), np.float32)
    prior = np.ones((n, K)) if allowed is None else np.asarray(allowed, float)
    prior = prior / prior.sum(1, keepdims=True)
    ll = 0.0
    seen = []
    for c in chrom:
        if c not in seen: seen.append(c)
    for c in seen:
        idx = np.flatnonzero(chrom == c)
        E = _emissions(line_snp[:, idx], founder_snp[idx], eps)
        mc = len(idx)
        tau = 1.0 - np.exp(-np.maximum(np.diff(cm[idx]), 0) * switch_scale / 100.0)
        alpha = np.empty_like(E)
        a = prior * E[:, 0]; z = a.sum(1, keepdims=True); ll += float(np.log(z).sum()); a /= z; alpha[:, 0] = a
        for j in range(1, mc):
            a = ((1 - tau[j - 1]) * a + tau[j - 1] * prior) * E[:, j]
            z = a.sum(1, keepdims=True); ll += float(np.log(z).sum()); a /= z; alpha[:, j] = a
        beta = np.empty_like(E); b = np.ones((n, K)); beta[:, -1] = b
        for j in range(mc - 2, -1, -1):
            w = E[:, j + 1] * b
            b = (1 - tau[j]) * w + tau[j] * (prior * w).sum(1, keepdims=True)
            b /= b.sum(1, keepdims=True); beta[:, j] = b
        post = alpha * beta
        post /= post.sum(2, keepdims=True)
        out[:, idx, :] = post
    return (out, ll) if return_loglik else out


def reconstruction_confidence(probs):
    """Mean maximum posterior per line (a QC statistic; 1 = unambiguous)."""
    return probs.max(2).mean(1)


def fit_hmm_params(line_snp, founder_snp, chrom, cm, switch_grid=(0.5, 1, 2, 4, 8, 16, 32), eps_grid=(0.005, 0.01, 0.02, 0.05),
                   allowed=None, max_lines=200, seed=0):
    """Choose switch_scale and eps by maximum likelihood of the observed SNP data (on up to `max_lines` lines).
    Returns (switch_scale, eps, table). Units of switch_scale follow the units of `cm`."""
    rng = np.random.default_rng(seed)
    rows = np.sort(rng.choice(len(line_snp), min(max_lines, len(line_snp)), replace=False))
    al = None if allowed is None else np.asarray(allowed)[rows]
    best, tab = None, []
    for sw in switch_grid:
        for e in eps_grid:
            _, ll = reconstruct(line_snp[rows], founder_snp, chrom, cm, e, sw, al, return_loglik=True)
            tab.append((sw, e, ll))
            if best is None or ll > best[2]: best = (sw, e, ll)
    return best[0], best[1], tab
