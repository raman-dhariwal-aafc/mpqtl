"""Write small example datasets in each supported input format (templates for your own files, and test fixtures).

styles: 'calls'      nucleotide / symbolic calls + founder genotypes (+ groups/families for NAM)   [recommended]
        'parent_ab'  ICIM-style parent-coded A/B calls per family (NAM only) + groups + families
fmt (calls only): 'single' (A/G, IUPAC het R,Y,...), 'double' (AA/GG/AG, NN missing), 'symbolic' (A/B, H het)
"""
from pathlib import Path
import numpy as np
import pandas as pd
from .simulate import simulate

PAIRS = [("A", "G"), ("C", "T"), ("A", "C"), ("G", "T"), ("A", "T"), ("C", "G")]
IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("AC"): "M", frozenset("GT"): "K", frozenset("AT"): "W", frozenset("CG"): "S"}


def write_example(kind="nam", style="calls", out="example", n=90, seed=1, fmt="single", n_chr=2, chr_len=80.0, spacing=4.0, n_families=3, het_rate=0.01):
    kind = kind.lower()
    if style == "parent_ab" and kind != "nam": raise ValueError("parent_ab style is for NAM-type data only")
    pop = simulate(kind, n=n, n_chr=n_chr, chr_len=chr_len, spacing=spacing, n_qtl=2, h2=0.6, seed=seed, n_families=n_families,
                   qtl_mode="shared" if kind == "nam" else None, snp_error=0.01, missing=0.03)
    d = Path(out); d.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(seed + 1000)
    m, ids = pop.m, list(pop.pheno.index)
    mk = pop.markers.marker.tolist()
    mp = pop.markers[["marker", "chr", "cM"]].copy(); mp["bp"] = (pop.markers.Mb * 1e6).round().astype(int)
    mp.to_csv(d / "map.csv", index=False)
    pop.pheno.rename_axis("id").to_csv(d / "pheno.csv")
    if pop.groups is not None:
        pop.groups.rename("group").rename_axis("id").to_csv(d / "groups.csv")
        pd.DataFrame({"group": [f"fam{i}" for i in range(1, n_families + 1)], "parent_a": pop.founders[0], "parent_b": pop.founders[1:]}).to_csv(d / "families.csv", index=False)
    if style == "calls":
        pairs = [PAIRS[i] for i in rng.integers(0, len(PAIRS), m)]
        def enc(code, pair, het=False):
            a, b = pair
            if code < 0: return {"single": "N", "double": "NN", "symbolic": "-"}[fmt]
            if het: return {"single": IUPAC[frozenset(pair)], "double": a + b, "symbolic": "H"}[fmt]
            al = {"symbolic": ("A", "B")}.get(fmt, pair)[code]
            return al * 2 if fmt == "double" else al
        L = np.empty((m, len(ids)), object); F = np.empty((m, pop.K), object)
        for j in range(m):
            for i in range(len(ids)): L[j, i] = enc(pop.line_snp[i, j], pairs[j], het=rng.random() < het_rate)
            for k in range(pop.K): F[j, k] = enc(pop.founder_snp[j, k], pairs[j])
        pd.DataFrame(L, index=mk, columns=ids).rename_axis("marker").to_csv(d / "geno.csv")
        pd.DataFrame(F, index=mk, columns=pop.founders).rename_axis("marker").to_csv(d / "founders.csv")
    else:   # parent_ab: A = common parent allele, B = donor allele; markers monomorphic in the family are '-'
        T = np.full((m, len(ids)), "-", object)
        for i, g in enumerate(pop.groups):
            donor = pop.founders.index("F" + g.replace("fam", ""))
            poly = pop.founder_snp[:, 0] != pop.founder_snp[:, donor]
            for j in np.flatnonzero(poly):
                c = pop.line_snp[i, j]
                T[j, i] = "-" if c < 0 else ("A" if c == pop.founder_snp[j, 0] else "B")
        pd.DataFrame(T, index=mk, columns=ids).rename_axis("marker").to_csv(d / "geno.csv")
    return pop
