"""Gene annotation for QTL intervals: GFF3 gene models, functional tables (descriptions, GO and other terms),
genes-in-interval lists, keyword search and enrichment tests that account for gene clustering.

Works for any species: you supply a GFF3 (optionally .gz) whose coordinates match the physical map of your markers,
and optionally a functional annotation table. Nothing is downloaded by the package.

Honest limits: a gene inside an interval is a candidate, not a finding. Genome build of GFF and marker positions must
match. In low-recombination regions an interval can hold hundreds of genes (flagged in the report).
"""
from __future__ import annotations
import gzip, re
from dataclasses import dataclass, field
from urllib.parse import unquote
import numpy as np
import pandas as pd
from scipy import stats


def _text(src):
    if isinstance(src, (bytes, bytearray)): data = bytes(src)
    elif isinstance(src, str) and ("\n" in src or "\t" in src) and not src.startswith("/"): return src
    else:
        with open(src, "rb") as fh: data = fh.read()
    if data[:2] == b"\x1f\x8b": data = gzip.decompress(data)
    return data.decode("utf-8", "replace")


def norm_chr(c):
    """'Chr1', 'chr01', '1' -> '1'; 'chr1A' -> '1A'; keeps other names (scaffolds) unchanged."""
    s = str(c).strip()
    low = s.lower()
    for pref in ("chromosome", "chrom", "chr"):
        if low.startswith(pref): s = s[len(pref):]; break
    s = s.lstrip("_- ")
    return str(int(s)) if s.isdigit() else s


def clean_id(x):
    s = str(x).strip()
    for pref in ("gene:", "gene-", "gene_", "transcript:", "mrna:", "rna-"):
        if s.lower().startswith(pref): s = s[len(pref):]
    return s


def _attrs(s):
    out = {}
    for part in s.strip().split(";"):
        if not part.strip(): continue
        if "=" in part: k, v = part.split("=", 1)
        elif " " in part.strip(): k, v = part.strip().split(" ", 1)      # GTF style
        else: continue
        out[k.strip()] = unquote(v.strip().strip('"'))
    return out


def read_gff(src, feature="gene", chr_map=None):
    """Read gene records from GFF3/GTF. Falls back to mRNA/transcript records if there are no 'gene' lines."""
    rows = {"gene": [], "mrna": [], "transcript": []}
    for line in _text(src).splitlines():
        if not line or line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9: continue
        t = f[2].lower()
        if t not in rows and t != feature.lower(): continue
        a = _attrs(f[8])
        gid = a.get("ID") or a.get("gene_id") or a.get("Name") or a.get("locus_tag")
        if gid is None: continue
        desc = next((a[k] for k in ("description", "Note", "product", "function", "annotation", "gene_description") if a.get(k)), "")
        rows.setdefault(t, []).append({"gene_id": clean_id(gid), "chr_raw": f[0], "start": int(f[3]), "end": int(f[4]), "strand": f[6],
                                       "name": a.get("Name") or a.get("gene_name") or a.get("symbol") or "", "description": desc,
                                       "biotype": a.get("biotype") or a.get("gene_biotype") or ""})
    chosen = rows.get(feature.lower()) or rows["gene"] or rows["mrna"] or rows["transcript"]
    if not chosen: raise ValueError("no gene records found in the GFF (looked for 'gene', then 'mRNA'/'transcript')")
    g = pd.DataFrame(chosen).drop_duplicates("gene_id")
    cm = {norm_chr(k): norm_chr(v) for k, v in (chr_map or {}).items()}
    g["chr"] = [cm.get(norm_chr(c), norm_chr(c)) for c in g.chr_raw]
    return g.sort_values(["chr", "start"]).reset_index(drop=True)[["gene_id", "chr", "start", "end", "strand", "name", "description", "biotype", "chr_raw"]]


def _guess(cols, options):
    low = {c.lower().strip(): c for c in cols}
    return next((low[o] for o in options if o in low), None)


def read_functional(src, gene_col=None, desc_col=None, go_col=None, term_cols=None, valid_genes=None):
    """Functional table (CSV/TSV, header row; long or wide). Returns (descriptions: dict, terms: {namespace: {gene: set}})."""
    txt = _text(src)
    first = txt.splitlines()[0] if txt else ""
    sep = "\t" if first.count("\t") >= first.count(",") and "\t" in first else ","
    df = pd.read_csv(pd.io.common.StringIO(txt), sep=sep, dtype=str, keep_default_na=False, comment="#")
    cols = list(df.columns)
    gene_col = gene_col or _guess(cols, ["gene_id", "gene", "geneid", "id", "locus", "locus_tag", "accession", "gene_name", "transcript_id", "transcript"]) or cols[0]
    desc_col = desc_col or _guess(cols, ["description", "desc", "annotation", "product", "function", "note", "gene_description", "defline"])
    go_col = go_col or _guess(cols, ["go", "go_terms", "go_ids", "go_id", "goid", "gene_ontology", "go_term", "go_accession"])
    valid = set(valid_genes) if valid_genes is not None else None
    def match(g):
        g = clean_id(g)
        if valid is None or g in valid: return g
        b = re.sub(r"\.\d+$", "", g)            # transcript -> gene (AT1G01010.1 -> AT1G01010)
        if b in valid: return b
        b = re.sub(r"[-_]?(T|t|RA|mRNA)\d+$", "", g)
        return b if b in valid else g
    df["_g"] = [match(g) for g in df[gene_col]]
    desc = {}
    if desc_col:
        for g, d in zip(df["_g"], df[desc_col]):
            if d and g not in desc: desc[g] = d
    terms = {}
    spec = {"go": go_col}
    for c in (term_cols or []): spec[c.lower()] = _guess(cols, [c.lower()]) or c
    for ns, col in spec.items():
        if not col or col not in df: continue
        d = {}
        for g, v in zip(df["_g"], df[col]):
            toks = re.findall(r"GO:\d{7}", v) if ns == "go" else [t.strip() for t in re.split(r"[;|,]", v) if t.strip()]
            if toks: d.setdefault(g, set()).update(toks)
        if d: terms[ns] = d
    return desc, terms


@dataclass
class Annotation:
    genes: pd.DataFrame
    terms: dict = field(default_factory=dict)        # namespace -> gene -> set(term)
    term_names: dict = field(default_factory=dict)   # term -> readable name
    meta: dict = field(default_factory=dict)

    @classmethod
    def from_files(cls, gff, functional=None, go_names=None, term_cols=None, chr_map=None, feature="gene"):
        g = read_gff(gff, feature, chr_map)
        terms, names = {}, {}
        if functional is not None:
            desc, terms = read_functional(functional, term_cols=term_cols, valid_genes=g.gene_id)
            miss = g.description.eq("") & g.gene_id.isin(desc)
            g.loc[miss, "description"] = g.loc[miss, "gene_id"].map(desc)
        if go_names is not None:
            t = pd.read_csv(pd.io.common.StringIO(_text(go_names)), sep=None, engine="python", dtype=str, keep_default_na=False)
            names = dict(zip(t.iloc[:, 0], t.iloc[:, 1]))
        matched = {ns: int(g.gene_id.isin(set(d)).sum()) for ns, d in terms.items()}
        return cls(g, terms, names, {"genes": len(g), "chromosomes": int(g.chr.nunique()), "genes_with_terms": matched})

    def summary(self):
        return {"genes": len(self.genes), "chromosomes": int(self.genes.chr.nunique()), "with_description": int((self.genes.description != "").sum()),
                "genes_with_terms": {ns: int(self.genes.gene_id.isin(set(d)).sum()) for ns, d in self.terms.items()}}


# ---------------- intervals and gene lists ----------------
def qtl_physical_intervals(pop, qtl, interval="lod", pad_kb=0.0):
    """Physical interval of each QTL from its cM interval. Needs marker physical positions (markers['Mb'])."""
    if "Mb" not in pop.markers:
        raise ValueError("markers have no physical positions: add a bp/Mb column to the map file to use annotation")
    lo_c, hi_c = ("lod_lo", "lod_hi") if interval == "lod" else ("bayes_lo", "bayes_hi")
    rows = []
    for r in qtl.itertuples():
        sl = np.flatnonzero(pop.chrom == r.chr)
        cm, mb = pop.cm[sl], pop.markers["Mb"].to_numpy(float)[sl]
        lo, hi = getattr(r, lo_c), getattr(r, hi_c)
        pts = [np.interp(lo, cm, mb), np.interp(hi, cm, mb)] + list(mb[(cm >= lo) & (cm <= hi)])
        a, b = min(pts) * 1e6 - pad_kb * 1e3, max(pts) * 1e6 + pad_kb * 1e3
        rows.append({"qtl": f"chr{r.chr}:{r.cM:.0f}", "chr": r.chr, "chr_norm": norm_chr(r.chr), "peak_marker": r.marker, "peak_bp": float(pop.markers["Mb"].iloc[int(r.index)]) * 1e6,
                     "start_bp": max(a, 0.0), "end_bp": b, "LOD": r.LOD})
    return pd.DataFrame(rows)


def genes_in_intervals(ann, intervals, keywords=None):
    G = ann.genes; out = []
    for r in intervals.itertuples():
        g = G[(G.chr == r.chr_norm) & (G.end >= r.start_bp) & (G.start <= r.end_bp)].copy()
        mid = (g.start + g.end) / 2
        g["distance_to_peak_kb"] = np.where((g.start <= r.peak_bp) & (g.end >= r.peak_bp), 0.0, np.minimum(abs(g.start - r.peak_bp), abs(g.end - r.peak_bp)) / 1e3)
        g.insert(0, "qtl", r.qtl)
        out.append(g)
    res = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    if len(res):
        for ns, d in ann.terms.items(): res[ns] = [";".join(sorted(d.get(x, []))) for x in res.gene_id]
        res = res.sort_values(["qtl", "distance_to_peak_kb"]).reset_index(drop=True)
        if keywords:
            kws = [k.lower() for k in keywords if k.strip()]
            hay = (res.name + " " + res.description + " " + res.gene_id).str.lower()
            for ns in ann.terms:
                names = res[ns].map(lambda s: " ".join(ann.term_names.get(t, "") for t in s.split(";")))
                hay = hay + " " + names.str.lower()
            res["keyword_hits"] = [";".join(k for k in kws if k in h) for h in hay]
    return res.drop(columns=["chr_raw"], errors="ignore")


def interval_summary(intervals, genes):
    n = genes.groupby("qtl").size() if len(genes) else pd.Series(dtype=int)
    s = intervals[["qtl", "chr", "peak_marker", "LOD"]].copy()
    s["start_Mb"] = intervals.start_bp / 1e6; s["end_Mb"] = intervals.end_bp / 1e6; s["width_kb"] = (intervals.end_bp - intervals.start_bp) / 1e3
    s["genes"] = s.qtl.map(n).fillna(0).astype(int)
    s["flag"] = np.where(s.genes > 300, "very many genes: low-recombination region?", np.where(s.genes == 0, "no annotated gene (check coordinates/chromosome names)", ""))
    return s


# ---------------- enrichment ----------------
def _bh(p):
    p = np.asarray(p, float); n = len(p)
    if n == 0: return p
    o = np.argsort(p); q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def enrichment(ann, intervals, namespace="go", min_genes=2, n_perm=5000, seed=0):
    """Term enrichment of genes in the QTL intervals.
    * Fisher (one-sided): universe = annotated genes. Fast but anti-conservative with tandem gene clusters.
    * Interval permutation (preferred): same number of consecutive genes placed at random positions in the genome,
      which preserves gene density and local clustering. Both are BH-adjusted over the tested terms.
    Permutation p-values cannot go below 1/(n_perm+1); with many tested terms use n_perm >= 5000 so BH-adjusted values can reach 0.05."""
    if namespace not in ann.terms: return pd.DataFrame()
    G = ann.genes.sort_values(["chr", "start"]).reset_index(drop=True)
    tm = ann.terms[namespace]; N = len(G)
    idx_by_chr = {c: np.flatnonzero(G.chr.values == c) for c in G.chr.unique()}
    obs_genes, wins = set(), []
    for r in intervals.itertuples():
        ix = np.flatnonzero((G.chr.values == r.chr_norm) & (G.end.values >= r.start_bp) & (G.start.values <= r.end_bp))
        obs_genes.update(G.gene_id.values[ix]); 
        if len(ix): wins.append(len(ix))
    annotated = G.gene_id.isin(set(tm)).values; U = int(annotated.sum())
    G_ann = [g for g in obs_genes if g in tm]
    from collections import Counter
    cnt = Counter(t for g in G_ann for t in tm[g])
    terms = [t for t, a in cnt.items() if a >= min_genes]
    if not terms: return pd.DataFrame()
    gene_set = set(G.gene_id.values)
    tsize = Counter(t for g, ts in tm.items() if g in gene_set for t in ts)
    # permutation: cumulative sums per term over the sorted gene list
    pos = {t: i for i, t in enumerate(terms)}
    C = np.zeros((len(terms), N + 1), np.int32)
    for i, g in enumerate(G.gene_id.values):
        for t in tm.get(g, ()):
            if t in pos: C[pos[t], i + 1] += 1
    C = np.cumsum(C, axis=1)
    rng = np.random.default_rng(seed)
    starts_all = []
    for w in wins:
        valid = np.concatenate([ix[: max(len(ix) - w + 1, 0)] for ix in idx_by_chr.values() if len(ix) >= w] or [np.array([0])])
        starts_all.append(rng.choice(valid, n_perm))
    perm = np.zeros((len(terms), n_perm), np.int32)
    for w, st in zip(wins, starts_all): perm += C[:, st + w] - C[:, st]
    obs = np.array([cnt[t] for t in terms])
    p_perm = (1 + (perm >= obs[:, None]).sum(1)) / (n_perm + 1)
    k = len(G_ann); rows = []
    for t, a, pp in zip(terms, obs, p_perm):
        K = tsize[t]
        rows.append({"term": t, "name": ann.term_names.get(t, ""), "genes_in_intervals": int(a), "term_size": int(K), "expected": k * K / max(U, 1),
                     "fold": a / max(k * K / max(U, 1), 1e-9), "p_fisher": float(stats.fisher_exact([[a, k - a], [K - a, U - K - (k - a)]], alternative="greater")[1]),
                     "p_perm": float(pp), "genes": ";".join(sorted(g for g in G_ann if t in tm[g])[:12])})
    df = pd.DataFrame(rows); df["q_fisher"] = _bh(df.p_fisher); df["q_perm"] = _bh(df.p_perm)
    df.attrs.update({"universe_annotated": U, "genes_annotated_in_intervals": k, "n_perm": n_perm})
    return df.sort_values(["p_perm", "p_fisher"]).reset_index(drop=True)


# ---------------- simulated annotation (for demos and tests) ----------------
def simulate_annotation(pop, genes_per_mb=60, n_terms=40, seed=0, plant=True):
    """Synthetic genome annotation on the physical coordinates of `pop.markers['Mb']`. With plant=True, the gene nearest to each
    true QTL (simulated populations) gets the term GO:9999999 (also given to ~20 random decoys), to test enrichment."""
    rng = np.random.default_rng(seed); rows = []; terms = {}
    chroms = list(pop.chr_slices())
    for c in chroms:
        mb = pop.markers["Mb"].to_numpy(float)[pop.chr_slices()[c]]; L = mb.max() * 1e6
        n = int(L / 1e6 * genes_per_mb); st = np.sort(rng.uniform(0, L, n)).astype(int); ln = rng.integers(800, 5000, n)
        for i in range(n):
            rows.append({"gene_id": f"SIM{norm_chr(c)}G{i:05d}", "chr": norm_chr(c), "start": int(st[i]) + 1, "end": int(st[i] + ln[i]), "strand": "+-"[i % 2],
                         "name": "", "description": "hypothetical protein", "biotype": "protein_coding", "chr_raw": c})
    g = pd.DataFrame(rows)
    w = 1 / np.arange(1, n_terms + 1) ** 0.8; w /= w.sum()
    for gid in g.gene_id:
        k = rng.choice([0, 1, 2, 3], p=[0.35, 0.35, 0.2, 0.1])
        if k: terms[gid] = {f"GO:{t:07d}" for t in rng.choice(np.arange(1, n_terms + 1), k, p=w, replace=False)}
    names = {f"GO:{t:07d}": f"simulated process {t}" for t in range(1, n_terms + 1)}
    if plant and pop.truth:
        names["GO:9999999"] = "planted trait process"
        for q in pop.truth:
            pk = pop.markers["Mb"].iloc[q["index"]] * 1e6
            gg = g[g.chr == norm_chr(q["chr"])]; j = (abs((gg.start + gg.end) / 2 - pk)).idxmin()
            terms.setdefault(g.gene_id[j], set()).add("GO:9999999"); g.loc[j, "description"] = "flowering time regulator (planted)"
        for j in rng.choice(len(g), 20, replace=False): terms.setdefault(g.gene_id[j], set()).add("GO:9999999")
    return Annotation(g.sort_values(["chr", "start"]).reset_index(drop=True), {"go": terms}, names, {"simulated": True})
