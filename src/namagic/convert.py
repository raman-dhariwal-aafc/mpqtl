"""Translate raw genotype calls into the A/B (0/1) coding Namagic works with, with an auditable allele map.

Accepted call styles (mixed styles within one file are fine):
  single letters   A C G T            homozygous call;  R Y S W K M = IUPAC heterozygous;  N = missing
  two letters      AA GG / AG         homozygous / heterozygous (also 'A/G', 'A:G', 'A|G')
  symbolic         A B  (and AB, H)   already A/B coded
  numeric          0 1 2 (dosage), 0/0 0/1 1/1 (VCF-like); ./. missing
  missing          '', NA, N, -, --, ., ?, NN, 00, NC
Heterozygous, missing and third-allele calls become missing (counted in the report).

Convention: allele **A (0)** at each marker is the allele of the FIRST founder (the common parent in a NAM; the first listed
founder in a MAGIC); **B (1)** is the most frequent other allele (founders first). So "A = common parent, B = other" holds in the output.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
import pandas as pd

NUC = set("ACGT")
IUPAC_HET = set("RYSWKM")
MISSING = {"", "NA", "N/A", "NAN", "N", "-", "--", ".", "?", "NN", "00", "NC", "NOCALL", "NULL", "./.", ".|.", ".:."}
HET_TOKENS = {"H", "HET", "HETERO", "1"}  # '1' only meaningful for 0/1/2 dosage files; see _classify


def _classify(tok, numeric_dosage):
    """-> ('miss'|'het'|'hom', allele_symbol)"""
    t = str(tok).strip().upper()
    if t in MISSING: return "miss", None
    for sep in ("/", "|", ":"):
        if sep in t:
            a = [x for x in t.split(sep) if x != ""]
            if len(a) == 2:
                if any(x in (".", "-", "N") for x in a): return "miss", None
                return ("hom", a[0]) if a[0] == a[1] else ("het", None)
            return "miss", None
    if numeric_dosage and t in {"0", "1", "2"}:
        return ("het", None) if t == "1" else ("hom", t)
    if t in {"H", "HET", "HETERO"}: return "het", None
    if len(t) == 1:
        if t in IUPAC_HET: return "het", None
        return "hom", t                      # A C G T, symbolic B, indel I/D ...
    if len(t) == 2: return ("hom", t[0]) if t[0] == t[1] else ("het", None)   # AA / AG / AB / BB
    return "hom", t                          # longer tokens (indel haplotypes): treat as one allele symbol


@dataclass
class Converted:
    lines: np.ndarray          # (n, m) int8: 0 = allele A, 1 = allele B, -1 missing / het / other
    founders: np.ndarray       # (K, m) int8
    table: pd.DataFrame        # per-marker allele map and flags
    summary: dict


def convert_calls(lines_df, founders_df, ref_founder=0, other_frac_max=0.10):
    """lines_df (n x m) and founders_df (K x m): DataFrames of call strings with identical marker columns."""
    L = lines_df.to_numpy(str); F = founders_df.to_numpy(str)
    n, m = L.shape; K = F.shape[0]
    uniq = np.unique(np.concatenate([L.ravel(), F.ravel()]))
    numeric_dosage = set(map(str.upper, uniq)) <= {"0", "1", "2"} | MISSING
    cls = [_classify(u, numeric_dosage) for u in uniq]
    vocab = sorted({a for k, a in cls if k == "hom"})
    vid = {a: i for i, a in enumerate(vocab)}; V = len(vocab)
    kind_of = np.array([{"miss": 0, "het": 1, "hom": 2}[k] for k, _ in cls], np.int8)
    allele_of = np.array([vid[a] if k == "hom" else -1 for k, a in cls], np.int32)
    Li = np.searchsorted(uniq, L); Fi = np.searchsorted(uniq, F)
    LA, FA = allele_of[Li], allele_of[Fi]; Lk, Fk = kind_of[Li], kind_of[Fi]
    lo = np.full((n, m), -1, np.int8); fo = np.full((K, m), -1, np.int8); rows = []
    for j in range(m):
        la, fa = LA[:, j], FA[:, j]
        tot = np.bincount(np.concatenate([la[la >= 0], fa[fa >= 0]]), minlength=max(V, 1)) if V else np.zeros(1, int)
        cf = np.bincount(fa[fa >= 0], minlength=max(V, 1)) if V else np.zeros(1, int)
        A = B = -1
        if V and tot.sum() > 0:
            A = int(fa[ref_founder]) if fa[ref_founder] >= 0 else (int(np.argmax(cf)) if cf.sum() else int(np.argmax(tot)))
            cand = cf.copy(); cand[A] = 0
            if cand.sum() > 0: B = int(np.argmax(cand))
            else:
                t2 = tot.copy(); t2[A] = 0
                if t2.sum() > 0: B = int(np.argmax(t2))
        if A >= 0:
            lo[:, j] = np.where(la == A, 0, np.where((B >= 0) & (la == B), 1, -1))
            fo[:, j] = np.where(fa == A, 0, np.where((B >= 0) & (fa == B), 1, -1))
        hom_l = la >= 0
        other = int((hom_l & (la != A) & (la != B)).sum() + ((fa >= 0) & (fa != A) & (fa != B)).sum())
        nA, nB = int((la == A).sum()) if A >= 0 else 0, int((la == B).sum()) if B >= 0 else 0
        aA = vocab[A] if A >= 0 else ""; aB = vocab[B] if B >= 0 else ""
        in_f = set(fa[fa >= 0].tolist())
        notf = int((hom_l & ~np.isin(la, list(in_f))).sum()) if in_f else int(hom_l.sum())
        flags = []
        if int((tot > 0).sum()) >= 3: flags.append("multiallelic")
        if B < 0 or len(set(fo[:, j][fo[:, j] >= 0].tolist())) < 2: flags.append("not_polymorphic_in_founders")
        if hom_l.sum() and notf / max(hom_l.sum(), 1) > 0.05: flags.append("line_alleles_absent_in_founders")
        if {aA, aB} in ({"A", "T"}, {"C", "G"}): flags.append("strand_ambiguous")
        if other / max(n + K, 1) > other_frac_max: flags.append("many_other_alleles")
        rows.append({"marker": lines_df.columns[j], "allele_A": aA, "allele_B": aB, "n_A": nA, "n_B": nB, "n_het": int((Lk[:, j] == 1).sum()),
                     "n_missing": int((Lk[:, j] == 0).sum()), "n_other_allele": other, "founder_calls": " ".join(f"{founders_df.index[k]}:{F[k, j]}" for k in range(min(K, 6))) + (" ..." if K > 6 else ""),
                     "flags": ";".join(flags)})
    t = pd.DataFrame(rows)
    fl = t["flags"].str.split(";").explode()
    summ = {"markers": m, "lines": n, "founders": K, "het_fraction": float((Lk == 1).mean()), "missing_fraction": float((Lk == 0).mean()),
            "flag_counts": {k: int((fl == k).sum()) for k in ["multiallelic", "not_polymorphic_in_founders", "line_alleles_absent_in_founders", "strand_ambiguous", "many_other_alleles"]},
            "numeric_dosage_input": bool(numeric_dosage), "alleles_seen": vocab[:12]}
    return Converted(lo, fo, t, summ)


def to_ab_table(codes, line_ids, markers, a="A", b="B", missing="-"):
    """0/1/-1 matrix -> DataFrame of A/B strings (rows = lines)."""
    s = np.where(codes == 0, a, np.where(codes == 1, b, missing))
    return pd.DataFrame(s, index=line_ids, columns=markers)


def family_tables(lo, fo, line_ids, markers, groups, founders, families, missing="-"):
    """Per-family A/B tables (ICIM-style): for each family only the markers polymorphic between its two parents, recoded so that
    A = parent_a's allele and B = parent_b's allele. families: list of dicts with group, parent_a, parent_b."""
    out = {}
    fl = [str(f) for f in founders]; ids = np.asarray(line_ids); g = np.asarray(groups).astype(str); mk = np.asarray(markers)
    for r in families:
        if r["parent_a"] not in fl or r["parent_b"] not in fl: continue
        ia, ib = fl.index(r["parent_a"]), fl.index(r["parent_b"])
        keep = (fo[ia] >= 0) & (fo[ib] >= 0) & (fo[ia] != fo[ib])
        rows = np.flatnonzero(g == str(r["group"]))
        if len(rows) == 0 or not keep.any(): continue
        sub = lo[np.ix_(rows, np.flatnonzero(keep))]; flip = (fo[ia, keep] == 1)
        sub = np.where(sub < 0, -1, np.where(flip[None, :], 1 - sub, sub))
        out[f"genotypes_AB_family_{r['group']}.csv"] = to_ab_table(sub, ids[rows], mk[keep], missing=missing)
    return out


def export_ab(pop, missing="-"):
    """A/B files from a Population imported from raw calls (A = first founder / common parent): one table for all lines and,
    when groups are known, one per family (see family_tables). Returns {filename: DataFrame}."""
    if pop.line_snp is None: raise ValueError("no SNP calls stored in this population (imported from parent-coded data or probabilities)")
    out = {"genotypes_AB_all_lines.csv": to_ab_table(pop.line_snp, pop.pheno.index, pop.markers.marker, missing=missing)}
    if pop.groups is not None and pop.founder_snp is not None:
        fam = pop.meta.get("families") or [{"group": g, "parent_a": str(pop.founders[0]), "parent_b": g} for g in sorted(set(map(str, pop.groups)))]
        out.update(family_tables(pop.line_snp, pop.founder_snp.T, pop.pheno.index, pop.markers.marker, pop.groups.values, pop.founders, fam, missing))
    return out
