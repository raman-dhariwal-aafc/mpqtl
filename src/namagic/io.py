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


def _read_map(map_path, map_units="cM", cm_per_mb=4.0):
    mp = _read(map_path, comment="#")
    mp.columns = [c.strip() for c in mp.columns]
    lc = {c.lower(): c for c in mp.columns}
    phys = next((lc[k] for k in ("bp", "pos_bp", "physical_bp", "physical", "physical_pos", "start") if k in lc), None)
    physmb = next((lc[k] for k in ("mb", "pos_mb", "physical_mb", "mbp") if k in lc), None)
    cmcol = next((lc[k] for k in ("cm", "pos", "position", "gen_pos", "bp", "pos_bp", "physical") if k in lc), None)
    if map_units == "cM" and (lc.get("cm") or lc.get("gen_pos")):       # genetic map plus separate physical column
        cmcol = lc.get("cm") or lc.get("gen_pos")
    if cmcol is None: raise ValueError("map needs a position column (cM / pos / bp)")
    if "chr" not in lc: raise ValueError("map needs a 'chr' column (and a marker-name column, first column by default)")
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
    mp["chr"] = mp["chr"].astype(str)
    return mp.drop_duplicates("marker")


def _read_families(path):
    f = pd.read_csv(path, dtype=str, comment="#", keep_default_na=False)
    f.columns = [c.strip().lower() for c in f.columns]
    miss = {"group", "parent_a", "parent_b"} - set(f.columns)
    if miss: raise ValueError(f"families table needs columns group, parent_a, parent_b (missing: {sorted(miss)})")
    return f[["group", "parent_a", "parent_b"]].apply(lambda c: c.str.strip())


def _read_groups(path, ids):
    g = pd.read_csv(path, index_col=0, dtype=str, comment="#"); g.index = g.index.astype(str)
    return g.iloc[:, 0].reindex(ids)


def _sort_markers(mp):
    return sorted(range(len(mp)), key=lambda i: (natural_key(mp.chr.iloc[i]), mp.cM.iloc[i]))


def from_tables(geno, founders, map_path, pheno, covar=None, groups=None, kind="magic", trait_cols=None,
                eps=None, switch_scale=None, max_missing=0.2, min_founder_poly=True, allowed_by_group=False,
                map_units="cM", cm_per_mb=4.0, fit_hmm=True, families=None):
    """Raw genotype calls (A/C/G/T, AA/AG/GG, A/B, 0/1/2, ...) + founder genotypes -> Population.
    families: optional CSV (group, parent_a, parent_b) naming the two parents of each family; with allowed_by_group=True each
    line is reconstructed with only its family's two parents (NAM). Without a families file the group label must equal a founder name."""
    qc = {}
    mp = _read_map(map_path, map_units, cm_per_mb)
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
    if not common_m or not ids: raise ValueError("no overlap between map, genotype, founder and phenotype tables: check marker and line names")
    mp = mp.set_index("marker").loc[common_m].reset_index()
    from .convert import convert_calls
    conv = convert_calls(G.loc[ids, common_m], Fg[common_m], ref_founder=0)
    lo, fo, tab = conv.lines, conv.founders, conv.table
    keep = np.ones(len(common_m), bool)
    if min_founder_poly:
        keep &= np.array([len(set(fo[:, j][fo[:, j] >= 0])) > 1 for j in range(fo.shape[1])])
    qc["after_removing_founder_monomorphic"] = int(keep.sum())
    keep &= ~tab["flags"].str.contains("many_other_alleles").to_numpy()
    qc["after_removing_multiallelic"] = int(keep.sum())
    keep &= (lo < 0).mean(0) <= max_missing
    qc[f"after_missing<= {int(max_missing*100)}%"] = int(keep.sum())
    mp, lo, fo, tab = mp[keep].reset_index(drop=True), lo[:, keep], fo[:, keep], tab[keep].reset_index(drop=True)
    order = _sort_markers(mp)
    mp, lo, fo, tab = mp.iloc[order].reset_index(drop=True), lo[:, order], fo[:, order], tab.iloc[order].reset_index(drop=True)
    cov = pd.read_csv(covar, index_col=0, dtype={0: str}) if covar else None
    if cov is not None: cov.index = cov.index.astype(str); cov = cov.loc[ids]
    grp = _read_groups(groups, ids) if groups else None
    fl = list(Fg.index)
    allowed = None
    if allowed_by_group:
        if grp is None: raise ValueError("NAM restriction needs a groups file (line, group)")
        allowed = np.zeros((len(ids), len(fl))); allowed[:, 0] = 1
        if families:
            fam = _read_families(families).set_index("group")
            for i, gname in enumerate(grp):
                if gname in fam.index:
                    for pcol in ("parent_a", "parent_b"):
                        if fam.loc[gname, pcol] in fl: allowed[i, fl.index(fam.loc[gname, pcol])] = 1
                else: allowed[i, :] = 1
        else:
            for i, gname in enumerate(grp): allowed[i, [j for j, f in enumerate(fl) if str(f) == str(gname)] or [0]] = 1
    chrom_a, cm_a = mp.chr.to_numpy(), mp.cM.to_numpy(float)
    if fit_hmm and (switch_scale is None or eps is None):
        from .hmm import fit_hmm_params
        sw, ee, _ = fit_hmm_params(lo, fo.T, chrom_a, cm_a, allowed=allowed,
                                   switch_grid=(switch_scale,) if switch_scale else (0.5, 1, 2, 4, 8, 16, 32),
                                   eps_grid=(eps,) if eps else (0.005, 0.01, 0.02, 0.05))
        switch_scale, eps = sw, ee
    switch_scale = switch_scale or (2.0 if kind == "nam" else 4.0); eps = eps or 0.01
    probs = reconstruct(lo, fo.T, chrom_a, cm_a, eps, switch_scale, allowed)
    summ = dict(conv.summary); summ["markers_kept"] = int(len(mp))
    pop = Population(probs, mp, ph.loc[ids], fl, cov, grp, kind, None, lo, fo.T, None, qc,
                     {"eps": eps, "switch_scale": switch_scale, "map_units": map_units, "cm_per_mb": cm_per_mb if map_units != "cM" else None,
                      "common_founder": 0, "conversion": summ, "input_format": "calls",
                      **({"families": _read_families(families).to_dict("records")} if families else {})}, tab)
    pop.validate(); return pop


def from_parent_coded(geno, map_path, pheno, groups, families, kind="nam", code_a="A", code_b="B", trait_cols=None, covar=None,
                      eps=None, switch_scale=None, map_units="cM", cm_per_mb=4.0, fit_hmm=True, min_calls=30, min_family=20):
    """ICIM-style parent-coded genotypes: each call says which of the family's two parents the allele came from
    (code_a = parent_a, code_b = parent_b; anything else = missing). The families table gives, for each group, parent_a and parent_b
    (NAM: parent_a is the common parent in every family). Founder identity is kept per family, so each donor is a separate founder.
    Markers monomorphic in a family should be coded missing for its lines; their haplotypes are filled in from flanking markers.
    SNP encoding is unavailable (no allele-level founder calls); the 'founder' and 'common' (common parent vs donors) encodings work."""
    qc = {}
    mp = _read_map(map_path, map_units, cm_per_mb)
    G = _orient(_read(geno, index_col=0, comment="#"), mp.marker); G.index = G.index.astype(str)
    ph = pd.read_csv(pheno, index_col=0, dtype={0: str}, comment="#"); ph.index = ph.index.astype(str)
    if trait_cols: ph = ph[trait_cols]
    ph = ph.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all")
    fam = _read_families(families)
    shared = fam.parent_a.nunique() == 1
    if kind == "nam" and not shared:
        warnings.warn("families do not share one parent_a: the common-parent contrast is not meaningful; use the founder encoding (or set kind='magic')")
    ids = [i for i in ph.index if i in G.index]
    grp = _read_groups(groups, ids)
    ids = [i for i, g in zip(ids, grp) if isinstance(g, str) and g in set(fam.group)]
    grp = grp.loc[ids]
    qc["lines_with_pheno"] = len(ph); qc["lines_with_pheno+geno+group"] = len(ids)
    if not ids: raise ValueError("no lines left: check line IDs in genotype, phenotype and groups files, and group names in the families table")
    founders = []
    for _, r in fam.iterrows():
        for p in (r.parent_a, r.parent_b):
            if p not in founders: founders.append(p)
    K = len(founders)
    common_m = [m for m in mp.marker if m in G.columns]
    qc["markers_in_map"] = len(mp); qc["markers_in_geno+map"] = len(common_m)
    if not common_m: raise ValueError("no marker names shared by map and genotype tables")
    mp = mp.set_index("marker").loc[common_m].reset_index()
    T = G.loc[ids, common_m].to_numpy(str); T = np.char.upper(np.char.strip(T))
    lo = np.where(T == str(code_a).upper(), 0, np.where(T == str(code_b).upper(), 1, -1)).astype(np.int8)
    keep = (lo >= 0).sum(0) >= min_calls
    qc[f"after_requiring_{min_calls}_calls"] = int(keep.sum())
    mp, lo = mp[keep].reset_index(drop=True), lo[:, keep]
    order = _sort_markers(mp); mp, lo = mp.iloc[order].reset_index(drop=True), lo[:, order]
    chrom_a, cm_a = mp.chr.to_numpy(), mp.cM.to_numpy(float)
    probs = np.zeros((len(ids), len(mp), K), np.float32); hmm = {}
    gv = grp.values.astype(str)
    for g in fam.group.unique():
        rows = np.flatnonzero(gv == g)
        if len(rows) == 0: continue
        r = fam[fam.group == g].iloc[0]; ia, ib = founders.index(r.parent_a), founders.index(r.parent_b)
        fs = np.full((len(mp), K), -1, np.int8); fs[:, ia] = 0; fs[:, ib] = 1
        al = np.zeros((len(rows), K)); al[:, [ia, ib]] = 1
        sw, ee = switch_scale, eps
        if fit_hmm and (sw is None or ee is None) and len(rows) >= min_family:
            from .hmm import fit_hmm_params
            sw, ee, _ = fit_hmm_params(lo[rows], fs, chrom_a, cm_a, allowed=al, switch_grid=(sw,) if sw else (0.5, 1, 2, 4, 8, 16, 32),
                                       eps_grid=(ee,) if ee else (0.005, 0.01, 0.02, 0.05))
        sw = sw or (2.0 if kind == "nam" else 4.0); ee = ee or 0.01
        probs[rows] = reconstruct(lo[rows], fs, chrom_a, cm_a, ee, sw, al); hmm[g] = {"switch_scale": sw, "eps": ee, "lines": int(len(rows))}
    cov = pd.DataFrame({"family": gv}, index=ids)
    if covar:
        c2 = pd.read_csv(covar, index_col=0, dtype={0: str}); c2.index = c2.index.astype(str); cov = cov.join(c2.reindex(ids))
    pop = Population(probs, mp, ph.loc[ids], founders, cov, pd.Series(gv, index=ids, name="group"), kind, None, None, None, None, qc,
                     {"map_units": map_units, "cm_per_mb": cm_per_mb if map_units != "cM" else None, "common_founder": 0, "hmm_by_group": hmm,
                      "input_format": "parent_coded", "families": fam.to_dict("records"), "common_parent_shared": bool(shared)})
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


def convert_files(geno, founders, map_path, out_dir, groups=None, families=None, map_units="cM", cm_per_mb=4.0, missing="-"):
    """Translate raw calls to A/B (A = first founder's allele = common parent) WITHOUT any analysis; writes
    allele_map.csv, genotypes_AB_all_lines.csv, one genotypes_AB_family_<g>.csv per NAM family (only markers polymorphic between the
    common parent and that family's donor) and conversion_report.txt. Returns the summary dict."""
    import json as _json
    from pathlib import Path
    from .convert import convert_calls, to_ab_table
    mp = _read_map(map_path, map_units, cm_per_mb)
    G = _orient(_read(geno, index_col=0, comment="#"), mp.marker); Fg = _orient(_read(founders, index_col=0, comment="#"), mp.marker)
    cm = [m for m in mp.marker if m in G.columns and m in Fg.columns]
    if not cm: raise ValueError("no marker names shared by map, genotype and founder tables")
    mp = mp.set_index("marker").loc[cm].reset_index()
    c = convert_calls(G[cm], Fg[cm], ref_founder=0)
    order = _sort_markers(mp); mp = mp.iloc[order].reset_index(drop=True)
    lo, fo, tab = c.lines[:, order], c.founders[:, order], c.table.iloc[order].reset_index(drop=True)
    d = Path(out_dir); d.mkdir(parents=True, exist_ok=True); ids = list(G.index.astype(str)); mk = list(mp.marker)
    t = tab.copy(); t.insert(1, "chr", mp.chr.values); t.insert(2, "cM", mp.cM.values); t.to_csv(d / "allele_map.csv", index=False)
    to_ab_table(lo, ids, mk, missing=missing).to_csv(d / "genotypes_AB_all_lines.csv", index_label="line")
    fam_files = []
    if groups and families:
        from .convert import family_tables
        gr = _read_groups(groups, ids)
        for name, df in family_tables(lo, fo, ids, mk, gr.values, list(Fg.index), _read_families(families).to_dict("records"), missing).items():
            df.to_csv(d / name, index_label="line"); fam_files.append(name)
    summ = c.summary; summ["family_files"] = fam_files
    lines = [f"Namagic call conversion report", f"markers: {summ['markers']}  lines: {summ['lines']}  founders: {summ['founders']}",
             f"heterozygous calls (set missing): {summ['het_fraction']:.3%}   missing calls: {summ['missing_fraction']:.3%}",
             "A = allele of the first founder (common parent); B = most frequent other allele."] + [f"flag {k}: {v} markers" for k, v in summ["flag_counts"].items()]
    (d / "conversion_report.txt").write_text("\n".join(lines) + "\n")
    return summ


def merge_family_files(specs, out_dir, markers_in_rows=None):
    """Combine per-family parent-coded A/B files into the three tables `from_parent_coded` needs.
    specs: list of (group, path, parent_a, parent_b). Each file: lines x markers (or transposed; auto-detected as the shorter axis = lines
    unless markers_in_rows is given). Writes geno.csv (markers in rows, '-' where a marker is absent from a family), groups.csv, families.csv."""
    from pathlib import Path
    frames, groups = [], {}
    for g, path, pa, pb in specs:
        df = _read(path, index_col=0, comment="#")
        mir = markers_in_rows if markers_in_rows is not None else (df.shape[0] > df.shape[1])
        if mir: df = df.T                                    # now lines in rows
        df.index = df.index.astype(str)
        for i in df.index: groups[i] = g
        frames.append(df)
    allm = list(dict.fromkeys(m for f in frames for m in f.columns))
    merged = pd.concat([f.reindex(columns=allm) for f in frames]).fillna("-")
    if merged.index.duplicated().any(): raise ValueError("duplicate line IDs across family files: " + ", ".join(merged.index[merged.index.duplicated()][:5]))
    d = Path(out_dir); d.mkdir(parents=True, exist_ok=True)
    merged.T.rename_axis("marker").to_csv(d / "geno.csv")
    pd.Series(groups, name="group").rename_axis("id").to_csv(d / "groups.csv")
    pd.DataFrame([{"group": g, "parent_a": pa, "parent_b": pb} for g, _, pa, pb in specs]).to_csv(d / "families.csv", index=False)
    return {"lines": int(merged.shape[0]), "markers": int(merged.shape[1]), "families": len(specs)}
