"""Population container. Core object: founder-probability array (lines x markers x founders)."""
from __future__ import annotations
import json
from dataclasses import dataclass, field
from pathlib import Path
import numpy as np
import pandas as pd


def natural_key(s):
    s = str(s)
    digits = "".join(ch for ch in s if ch.isdigit())
    return (0, int(digits), s) if digits else (1, 0, s)


@dataclass
class Population:
    probs: np.ndarray                    # (n, m, K) founder probabilities, float32
    markers: pd.DataFrame                # columns: marker, chr, cM ; contiguous by chromosome, sorted by cM
    pheno: pd.DataFrame                  # index = line ids, numeric trait columns
    founders: list
    covar: pd.DataFrame | None = None    # index = line ids
    groups: pd.Series | None = None      # family / subpopulation label per line (NAM family)
    kind: str = "magic"
    truth: list | None = None            # simulated truth (list of dicts)
    line_snp: np.ndarray | None = None   # (n, m) int8 allele 0/1, -1 missing (optional)
    founder_snp: np.ndarray | None = None  # (m, K) int8 allele 0/1, -1 missing (optional)
    true_founder: np.ndarray | None = None  # (n, m) simulated truth for reconstruction checks
    qc: dict = field(default_factory=dict)
    meta: dict = field(default_factory=dict)
    allele_map: pd.DataFrame | None = None  # per-marker allele conversion table (raw-call imports)

    @property
    def n(self): return self.probs.shape[0]
    @property
    def m(self): return self.probs.shape[1]
    @property
    def K(self): return self.probs.shape[2]
    @property
    def chrom(self): return self.markers["chr"].astype(str).to_numpy()
    @property
    def cm(self): return self.markers["cM"].to_numpy(float)
    @property
    def line_ids(self): return list(self.pheno.index)

    def chr_slices(self):
        """Ordered {chr: slice} (markers must be contiguous per chromosome)."""
        out, ch = {}, self.chrom
        start = 0
        for i in range(1, len(ch) + 1):
            if i == len(ch) or ch[i] != ch[start]:
                if ch[start] in out:
                    raise ValueError("markers must be contiguous per chromosome")
                out[ch[start]] = slice(start, i)
                start = i
        return out

    def validate(self):
        assert self.probs.ndim == 3 and self.probs.shape[0] == len(self.pheno)
        assert self.probs.shape[1] == len(self.markers) and self.probs.shape[2] == len(self.founders)
        s = self.probs.sum(2)
        if not np.allclose(s, 1, atol=1e-3):
            raise ValueError("founder probabilities must sum to 1 per line and marker")
        self.chr_slices()
        for sl in self.chr_slices().values():
            if np.any(np.diff(self.cm[sl]) < 0):
                raise ValueError("markers must be sorted by cM within chromosome")
        return True

    def subset(self, rows):
        rows = np.asarray(rows)
        ids = self.pheno.index[rows]
        return Population(
            self.probs[rows], self.markers, self.pheno.iloc[rows],
            self.founders, None if self.covar is None else self.covar.loc[ids],
            None if self.groups is None else self.groups.iloc[rows], self.kind, self.truth,
            None if self.line_snp is None else self.line_snp[rows], self.founder_snp,
            None if self.true_founder is None else self.true_founder[rows], self.qc, self.meta)

    def summary(self):
        return {"kind": self.kind, "lines": self.n, "markers": self.m, "founders": self.K,
                "chromosomes": len(self.chr_slices()), "traits": list(self.pheno.columns),
                "genetic_length_cM": float(sum(np.ptp(self.cm[s]) for s in self.chr_slices().values()))}

    # ---- persistence (plain, language-neutral files) ----
    def save(self, d):
        d = Path(d); d.mkdir(parents=True, exist_ok=True)
        extra = {}
        if self.line_snp is not None: extra["line_snp"] = self.line_snp
        if self.founder_snp is not None: extra["founder_snp"] = self.founder_snp
        if self.true_founder is not None: extra["true_founder"] = self.true_founder
        np.savez_compressed(d / "probs.npz", probs=self.probs, **extra)
        self.markers.to_csv(d / "markers.csv", index=False)
        self.pheno.to_csv(d / "pheno.csv")
        if self.covar is not None: self.covar.to_csv(d / "covar.csv")
        if self.groups is not None: self.groups.rename("group").to_csv(d / "groups.csv")
        if self.allele_map is not None: self.allele_map.to_csv(d / "allele_map.csv", index=False)
        meta = {"founders": self.founders, "kind": self.kind, "truth": self.truth, "qc": self.qc, "meta": self.meta}
        (d / "meta.json").write_text(json.dumps(meta, indent=1, default=_jd))
        return d

    @classmethod
    def load(cls, d):
        d = Path(d); z = np.load(d / "probs.npz"); meta = json.loads((d / "meta.json").read_text())
        pheno = pd.read_csv(d / "pheno.csv", index_col=0, dtype={0: str}); pheno.index = pheno.index.astype(str)
        markers = pd.read_csv(d / "markers.csv", dtype={"chr": str})
        covar = pd.read_csv(d / "covar.csv", index_col=0) if (d / "covar.csv").exists() else None
        if covar is not None: covar.index = covar.index.astype(str)
        groups = None
        if (d / "groups.csv").exists():
            g = pd.read_csv(d / "groups.csv", index_col=0, dtype=str); groups = g.iloc[:, 0]; groups.index = groups.index.astype(str)
            groups = groups.loc[pheno.index]
        g = lambda k: z[k] if k in z.files else None
        amap = pd.read_csv(d / "allele_map.csv", keep_default_na=False) if (d / "allele_map.csv").exists() else None
        return cls(z["probs"], markers, pheno, meta["founders"], covar, groups, meta.get("kind", "magic"),
                   meta.get("truth"), g("line_snp"), g("founder_snp"), g("true_founder"),
                   meta.get("qc", {}), meta.get("meta", {}), amap)


def _jd(o):
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, np.ndarray): return o.tolist()
    return str(o)
