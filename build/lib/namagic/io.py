"""Importers: qtl2 control files and plain CSV tables -> Population (with HMM founder reconstruction).

Conventions for plain tables (from_tables):
  geno        CSV lines x markers (or markers x lines; orientation auto-detected from the map). Alleles: letters (A/C/G/T)
              or 0/1 or 1/2/3 codes. Missing: NA, N, -, empty. Heterozygous/ambiguous calls are treated as missing.
  founders    CSV founders x markers (or transposed), same coding as geno.
  map         CSV with columns marker, chr, and cM (or pos / bp; bp is converted to Mb as a rough cM proxy with a warning).
  pheno       CSV: first column line id, remaining numeric trait columns.
  covar/groups optional CSVs keyed by line id.
"""
from __future__ import annotations
import json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from .popgen import Population, natural_key
from .hmm import reconstruct

MISSING = {"", "NA", "N/A", "NAN", "N", "-", ".", "?", "NN", "--", "H", "HET"}


def _read(path, **kw):
    return pd.read_csv(path, dtype=str, keep_default_na=False, comment=kw.pop("comment", None), **kw)


def _orient(df, marker_ids):
    ms = set(marker_ids)
    if len(ms & set(df.index)) > len(ms & set(df.columns)): df = df.T
    return df


def encode_alleles(lines, founders):
    """lines (n x m), founders (K x m) DataFrames of strings with identical marker columns -> int8 0/1/-1.
    Per marker, the two most frequent non-missing codes (founders+lines pooled) are allele 0 / allele 1; others -> missing."""
    markers = lines.columns
    L, F = lines.to_numpy(str), founders.to_numpy(str)
    n, K = len(L), len(F)
    lo = np.full(L.shape, -1, np.int8); fo = np.full(F.shape, -1, np.int8)
    for j in range(len(markers)):
        col = np.concatenate([F[:, j], L[:, j]]); col = np.array([c.upper().strip() for c in col])
        ok = np.array([c not in MISSING for c in col])
        vals, cnt = np.unique(col[ok], return_counts=True)
        if len(vals) == 0: continue
        top = vals[np.argsort(-cnt)][:2]
        for a, code in enumerate(top):
            fo[:, j][np.array([c.upper().strip() == code for c in F[:, j]])] = a
            lo[:, j][np.array([c.upper().strip() == code for c in L[:, j]])] = a
    return lo, fo


def from_tables(geno, founders, map_path, pheno, covar=None, groups=None, kind="magic", trait_cols=None,
                eps=None, switch_scale=None, max_missing=0.2, min_founder_poly=True, allowed_by_group=False,
                map_units="cM", cm_per_mb=4.0, fit_hmm=True):
    qc = {}
    mp = _read(map_path, comment="#")
    mp.columns = [c.strip() for c in mp.columns]
    lc = {c.lower(): c for c in mp.columns}
    phys = next((lc[k] for k in ("bp", "pos_bp", "physical_bp", "physical", "physical_pos", "start") if k in lc), None)
    physmb = next((lc[k] for k in ("mb", "pos_mb", "physical_mb", "mbp") if k in lc), None)
    cmcol = next((lc[k] for k in ("cm", "pos", "position", "gen_pos", "bp", "pos_bp", "physical") if k in lc), None)
    if map_units == "cM" and (lc.get("cm") or lc.get("gen_pos")):       # genetic map plus separate physical column
        cmcol = lc.get("cm") or lc.get("gen_pos")
    if cmcol is None: raise ValueError("map needs a position column (cM / pos / bp)")
    raw = pd.to_numeric(mp[cmcol])
    if map_units == "cM":
        mp["cM"] = raw
        if physmb: mp["Mb"] = pd.to_numeric(mp[physmb], errors="coerce")
        elif phys and phys != cmcol: mp["Mb"] = pd.to_numeric(mp[phys], errors="coerce") / 1e6
    else:
        mb = raw / 1e6 if map_units == "bp" else raw
        mp["Mb"] = mb; mp["cM"] = mb * cm_per_mb
        warnings.warn(f"Physical map: using {cm_per_mb} cM/Mb as a CONSTANT proxy for genetic distance. Replace with a real genetic map if available.")
    mp = mp.rename(columns={lc.get("marker", mp.columns[0]): "marker", lc["chr"]: "chr"})[["marker", "chr", "cM"] + (["Mb"] if "Mb" in mp else [])]
    mp["chr"] = mp["chr"].astype(str); mp = mp.drop_duplicates("marker")
    G = _read(geno, index_col=0, comment="#"); Fg = _read(founders, index_col=0, comment="#")
    G = _orient(G, mp.marker); Fg = _orient(Fg, mp.marker)
    ph = pd.read_csv(pheno, index_col=0, dtype={0: str}, comment="#"); ph.index = ph.index.astype(str)
    if trait_cols: ph = ph[trait_cols]
    ph = ph.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all")
    common_m = [m for m in mp.marker if m in G.columns and m in Fg.columns]
    qc["markers_in_map"] = len(mp); qc["markers_in_geno+founders+map"] = len(common_m)
    G.index = G.index.astype(str)
    ids = [i for i in ph.index if i in G.index]
    qc["lines_with_pheno"] = len(ph); qc["lines_with_pheno+geno"] = len(ids)
    mp = mp.set_index("marker").loc[common_m].reset_index()
    lo, fo = encode_alleles(G.loc[ids, common_m], Fg[common_m])
    keep = np.ones(len(common_m), bool)
    if min_founder_poly:
        keep &= np.array([len(set(fo[:, j][fo[:, j] >= 0])) > 1 for j in range(fo.shape[1])])
    qc["after_removing_founder_monomorphic"] = int(keep.sum())
    keep &= (lo < 0).mean(0) <= max_missing
    qc[f"after_missing<= {int(max_missing*100)}%"] = int(keep.sum())
    mp, lo, fo = mp[keep].reset_index(drop=True), lo[:, keep], fo[:, keep]
    order = sorted(range(len(mp)), key=lambda i: (natural_key(mp.chr[i]), mp.cM[i]))
    mp, lo, fo = mp.iloc[order].reset_index(drop=True), lo[:, order], fo[:, order]
    cov = pd.read_csv(covar, index_col=0, dtype={0: str}) if covar else None
    if cov is not None: cov.index = cov.index.astype(str); cov = cov.loc[ids]
    grp = None
    if groups:
        g = pd.read_csv(groups, index_col=0, dtype=str); g.index = g.index.astype(str); grp = g.iloc[:, 0].loc[ids]
    allowed = None
    fl = list(Fg.index)
    if allowed_by_group and grp is not None:
        allowed = np.zeros((len(ids), len(fl))); allowed[:, 0] = 1
        for i, gname in enumerate(grp): allowed[i, [j for j, f in enumerate(fl) if str(f) == str(gname)] or [0]] = 1
    chrom_a, cm_a = mp.chr.to_numpy(), mp.cM.to_numpy(float)
    hmm_fit = None
    if fit_hmm and (switch_scale is None or eps is None):
        from .hmm import fit_hmm_params
        sw, ee, tab = fit_hmm_params(lo, fo.T, chrom_a, cm_a, allowed=allowed,
                                     switch_grid=(switch_scale,) if switch_scale else (0.5, 1, 2, 4, 8, 16, 32),
                                     eps_grid=(eps,) if eps else (0.005, 0.01, 0.02, 0.05))
        switch_scale, eps, hmm_fit = sw, ee, tab
    switch_scale = switch_scale or (2.0 if kind == "nam" else 4.0); eps = eps or 0.01
    ss = switch_scale
    probs = reconstruct(lo, fo.T, chrom_a, cm_a, eps, ss, allowed)
    pop = Population(probs, mp, ph.loc[ids], fl, cov, grp, kind, None, lo, fo.T, None, qc,
                     {"eps": eps, "switch_scale": ss, "map_units": map_units, "cm_per_mb": cm_per_mb if map_units != "cM" else None})
    pop.validate(); return pop


def read_qtl2(control, kind="magic", trait_cols=None, **kw):
    """Read an R/qtl2 control file (JSON or YAML-free JSON). Uses geno, founder_geno, gmap (or pmap), pheno, covar."""
    control = Path(control); d = control.parent
    cj = json.loads(control.read_text())
    def f(key): return d / cj[key] if key in cj else None
    gm = f("gmap") or f("pmap")
    if gm is None or f("geno") is None or f("founder_geno") is None or f("pheno") is None:
        raise ValueError("qtl2 control needs geno, founder_geno, gmap/pmap and pheno")
    tmp = pd.read_csv(gm, comment="#", dtype=str)
    if f("gmap") is None: warnings.warn("using pmap (physical) as cM proxy")
    mapdf = tmp.rename(columns={tmp.columns[0]: "marker", tmp.columns[1]: "chr", tmp.columns[2]: "cM"})
    mapdf["cM"] = pd.to_numeric(mapdf["cM"]) / (1e6 if f("gmap") is None else 1)
    mapfile = d / "_namagic_map.csv"; mapdf.to_csv(mapfile, index=False)
    def clean(path, out):
        pd.read_csv(path, comment="#", dtype=str, keep_default_na=False).to_csv(out, index=False); return out
    g2 = clean(f("geno"), d / "_namagic_geno.csv"); f2 = clean(f("founder_geno"), d / "_namagic_fgeno.csv")
    try:
        pop = from_tables(g2, f2, mapfile, f("pheno"), covar=f("covar"), kind=kind, trait_cols=trait_cols, **kw)
        pop.meta["crosstype"] = cj.get("crosstype")
    finally:
        for p in (mapfile, g2, f2): p.unlink(missing_ok=True)
    return pop


def write_qtl2(pop, d, name="sim"):
    """Write SNP-level data in R/qtl2 CSV layout (markers in rows) so tables can be round-tripped/tested."""
    d = Path(d); d.mkdir(parents=True, exist_ok=True)
    letters = np.array(["A", "G", "N"])
    def tab(M, cols, rows): return pd.DataFrame(np.where(M < 0, "N", np.where(M == 0, "A", "G")), index=rows, columns=cols)
    ids = list(pop.pheno.index); mk = list(pop.markers.marker)
    tab(pop.line_snp.T, ids, mk).rename_axis("marker").to_csv(d / f"{name}_geno.csv")
    tab(pop.founder_snp, pop.founders, mk).rename_axis("marker").to_csv(d / f"{name}_founder_geno.csv")
    pop.markers.rename(columns={"cM": "pos"}).to_csv(d / f"{name}_gmap.csv", index=False)
    pop.pheno.rename_axis("id").to_csv(d / f"{name}_pheno.csv")
    ctl = {"crosstype": pop.kind, "geno": f"{name}_geno.csv", "founder_geno": f"{name}_founder_geno.csv",
           "gmap": f"{name}_gmap.csv", "pheno": f"{name}_pheno.csv"}
    (d / f"{name}.json").write_text(json.dumps(ctl, indent=1)); return d / f"{name}.json"
