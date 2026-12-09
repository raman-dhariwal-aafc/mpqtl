"""Integrate several mapping populations that share founders (e.g. NAM families, or AC Barrie/Reeder + Cutler/AC Barrie)."""
import numpy as np
import pandas as pd
from .popgen import Population


def combine(pops, names=None):
    """Stack populations over the markers they share; founders are matched BY NAME (rename founders that differ
    only by label). Founder probabilities of founders absent from a population are 0. A group label per line is stored in
    pop.groups and as covariate 'population'. Markers monomorphic/missing in one population are dropped (intersection)."""
    names = names or [f"pop{i+1}" for i in range(len(pops))]
    common = [m for m in pops[0].markers.marker if all(m in set(p.markers.marker) for p in pops[1:])]
    founders = []
    for p in pops:
        for f in p.founders:
            if f not in founders: founders.append(f)
    base = pops[0].markers.set_index("marker").loc[common].reset_index()
    probs, ph, grp, cov, lsnp = [], [], [], [], []
    fsnp = None
    for p, nm in zip(pops, names):
        pos = p.markers.reset_index(drop=True); ix = [int(np.flatnonzero(pos.marker.values == m)[0]) for m in common]
        P = np.zeros((p.n, len(common), len(founders)), np.float32)
        for j, f in enumerate(p.founders): P[:, :, founders.index(f)] = p.probs[:, ix, j]
        probs.append(P); ph.append(p.pheno.set_axis([f"{nm}:{i}" for i in p.pheno.index])); grp += [nm] * p.n
        if p.founder_snp is not None:
            F = np.full((len(common), len(founders)), -1, np.int8)
            for j, f in enumerate(p.founders): F[:, founders.index(f)] = p.founder_snp[ix, j]
            fsnp = F if fsnp is None else np.where(fsnp < 0, F, fsnp)
    ph = pd.concat(ph)
    ids = list(ph.index)
    groups = pd.Series(grp, index=ids, name="group")
    return Population(np.concatenate(probs), base, ph, founders, pd.DataFrame({"population": grp}, index=ids), groups,
                      "nam", None, None, fsnp, None, {"markers_shared": len(common)}, {"combined_from": names})
