"""Simulate NAM / MAGIC-like populations with known QTL, SNP calls (errors, missing) and HMM reconstruction.

QTL architectures: multi-allelic (default, founder-specific effects) or qtl_biallelic=True (the causal variant is a
genotyped biallelic SNP; best case for SNP-encoding).

Simplifications (documented, not hidden): founder SNPs are independent across markers (no founder LD),
breakpoints follow a Poisson process (no interference), MAGIC lines are founder mosaics with a chosen
breakpoint rate instead of an explicit funnel + selfing pedigree.
"""
import numpy as np
import pandas as pd
from .popgen import Population
from .hmm import reconstruct


def simulate(kind="magic", n=500, n_founders=8, n_families=5, n_qtl=3, h2=0.6, n_chr=5, chr_len=100.0,
             spacing=2.0, seed=1, snp_error=0.01, missing=0.03, family_sd=0.5, breakpoints=None,
             qtl_effect_sd=1.0, qtl_biallelic=False, qtl_mode=None, n_epi=0, epi_pure=False, epi_sd=1.0,
             epi_biallelic=False, noise_sd=None, trait="y", reconstruct_probs=True, switch_scale=None):
    rng = np.random.default_rng(seed)
    nam = kind.lower() == "nam"
    K = n_families + 1 if nam else n_founders
    bp_rate = breakpoints if breakpoints is not None else (2.0 if nam else 4.0)
    cms = np.arange(0, chr_len + 1e-9, spacing)
    mc = len(cms); m = n_chr * mc
    markers = pd.DataFrame({"marker": [f"c{c+1}_{i}" for c in range(n_chr) for i in range(mc)],
                            "chr": np.repeat([str(c + 1) for c in range(n_chr)], mc),
                            "cM": np.tile(cms, n_chr)})
    founders = (["Common"] + [f"F{i}" for i in range(1, K)]) if nam else [f"F{i}" for i in range(K)]
    # founder SNP alleles (guarantee polymorphism)
    maf = rng.uniform(0.15, 0.5, m)
    fsnp = (rng.random((m, K)) < maf[:, None]).astype(np.int8)
    for i in np.flatnonzero(fsnp.sum(1) % K == 0):
        fsnp[i, rng.integers(K)] ^= 1
    # true founder mosaics
    fam = (1 + np.arange(n) % n_families) if nam else np.zeros(n, int)
    tf = np.zeros((n, m), np.int16)
    for i in range(n):
        for c in range(n_chr):
            nb = rng.poisson(chr_len / 100.0 * bp_rate)
            bps = np.sort(rng.uniform(0, chr_len, nb))
            seg = np.searchsorted(bps, cms)
            if nam:
                start = rng.integers(2); pair = (0, fam[i])
                f = np.array([pair[(start + s) % 2] for s in range(nb + 1)])
            else:
                f = rng.integers(0, K, nb + 1)
            tf[i, c * mc:(c + 1) * mc] = f[seg]
    # QTL
    chs = rng.permutation(n_chr)[:n_qtl] if n_qtl <= n_chr else rng.integers(0, n_chr, n_qtl)
    truth, g = [], np.zeros(n)
    for c in chs:
        j = int(rng.integers(3, mc - 3)); mi = c * mc + j
        mode = qtl_mode or ("biallelic" if qtl_biallelic else "multi")
        if mode == "shared":          # common parent carries one allele, every donor the other (QTL segregates in all families)
            cls = np.ones(K, int); cls[0] = 0; fsnp[mi, :] = cls
            eff = cls * qtl_effect_sd * 1.5
        elif mode == "donor_specific":  # only one donor carries the effect allele
            cls = np.zeros(K, int); cls[int(rng.integers(1, K))] = 1; fsnp[mi, :] = cls
            eff = cls * qtl_effect_sd * 1.5
        elif mode == "biallelic_fixed":  # balanced random 2-allele split of founders, fixed effect size
            cls = rng.permutation(np.arange(K) % 2); fsnp[mi, :] = cls
            eff = cls * qtl_effect_sd * 1.5
        elif mode == "biallelic":   # causal variant IS the genotyped SNP at this marker: best case for SNP-based analysis
            cls = rng.integers(0, 2, K)
            if cls.sum() in (0, K): cls[rng.integers(K)] ^= 1
            fsnp[mi, :] = cls
            eff = cls * abs(rng.normal(0, qtl_effect_sd)) * rng.uniform(0.8, 1.4) * 1.5
        else:               # multi-allelic: every founder carries its own allele effect
            eff = rng.normal(0, qtl_effect_sd, K) * rng.uniform(0.6, 1.4)
        g += eff[tf[:, mi]]
        truth.append({"chr": str(c + 1), "marker": markers.marker[mi], "index": int(mi), "cM": float(cms[j]),
                      "effects": {founders[k]: float(eff[k]) for k in range(K)}})
    epi = []
    used = {int(q["index"]) // mc for q in truth}
    for e in range(n_epi):
        if epi_pure:
            free = [c for c in range(n_chr) if c not in used] or list(range(n_chr))
            ch = rng.choice(free, 2, replace=len(free) < 2); mi1 = int(ch[0]) * mc + int(rng.integers(3, mc - 3)); mi2 = int(ch[1]) * mc + int(rng.integers(3, mc - 3))
            if ch[0] == ch[1]: mi2 = int(ch[1]) * mc + (int(rng.integers(3, mc - 3)) + mc // 2) % (mc - 6) + 3
        else:
            mains = [q["index"] for q in truth]; mi1, mi2 = mains[e % len(mains)], mains[(e + 1) % len(mains)]
        c1 = rng.integers(0, 2, K); c2 = rng.integers(0, 2, K)
        if not epi_pure:   # interaction between the functional allele classes that also differ in additive effect
            for which, mi in ((1, mi1), (2, mi2)):
                ef = np.array(list(next(q for q in truth if q["index"] == mi)["effects"].values()))
                cc = (ef > np.median(ef)).astype(int)
                if which == 1: c1 = cc
                else: c2 = cc
        for cc in (c1, c2):
            if cc.sum() in (0, K): cc[rng.integers(K)] ^= 1
        if epi_biallelic:
            fsnp[mi1, :] = c1; fsnp[mi2, :] = c2
        t1 = c1[tf[:, mi1]].astype(float); t2 = c2[tf[:, mi2]].astype(float)
        term = (t1 - t1.mean()) * (t2 - t2.mean()); term = term / (term.std() + 1e-12) * epi_sd
        g = g + term
        epi.append({"marker1": markers.marker[mi1], "chr1": str(mi1 // mc + 1), "cM1": float(cms[mi1 % mc]), "index1": mi1,
                    "marker2": markers.marker[mi2], "chr2": str(mi2 // mc + 1), "cM2": float(cms[mi2 % mc]), "index2": mi2, "sd": epi_sd, "pure": bool(epi_pure)})
    vg = g.var(); sd = noise_sd if noise_sd is not None else np.sqrt(vg * (1 - h2) / h2)
    y = g + rng.normal(0, sd, n)
    for q in truth: q["pve"] = float(np.var(np.array(list(q["effects"].values()))[tf[:, q["index"]]]) / np.var(y))
    if nam: y = y + rng.normal(0, family_sd * np.sqrt(vg), n_families + 1)[fam]
    markers["Mb"] = markers["cM"] / 4.0          # constant 4 cM/Mb physical proxy so annotation demos work
    ids = [f"L{i+1:04d}" for i in range(n)]
    # SNP calls
    lsnp = fsnp[np.arange(m)[None, :], tf].astype(np.int8)
    flip = rng.random((n, m)) < snp_error
    lsnp = np.where(flip, 1 - lsnp, lsnp).astype(np.int8)
    lsnp[rng.random((n, m)) < missing] = -1
    if reconstruct_probs:
        allowed = None
        if nam:
            allowed = np.zeros((n, K)); allowed[:, 0] = 1; allowed[np.arange(n), fam] = 1
        probs = reconstruct(lsnp, fsnp, markers.chr.values, markers.cM.values,
                            eps=max(snp_error, 0.005) * 2, switch_scale=switch_scale or bp_rate, allowed=allowed)
    else:
        probs = np.eye(K, dtype=np.float32)[tf]
    pheno = pd.DataFrame({trait: y}, index=ids)
    groups = pd.Series([f"fam{f}" for f in fam], index=ids, name="group") if nam else None
    covar = pd.DataFrame({"family": groups.values}, index=ids) if nam else None
    return Population(probs.astype(np.float32), markers, pheno, founders, covar, groups,
                      "nam" if nam else "magic", truth, lsnp, fsnp, tf,
                      qc={"markers_simulated": m}, meta={"cm_per_mb": 4.0, "seed": seed, "h2": h2, "snp_error": snp_error, "missing": missing, "truth_epi": epi})


def reconstruction_accuracy(pop):
    """Fraction of (line, marker) calls where argmax posterior equals the simulated true founder."""
    return float((pop.probs.argmax(2) == pop.true_founder).mean())
