"""Pairwise interaction scan: type I error under additivity, power with and without main effects."""
import sys, time, warnings
import numpy as np, pandas as pd
from namagic import simulate, scan, multi_qtl, pairwise_scan
warnings.filterwarnings("ignore")
SCEN = {"additive only (null)": dict(n_qtl=3, n_epi=0),
        "epistasis + main effects": dict(n_qtl=2, n_epi=1, epi_pure=False),
        "pure epistasis": dict(n_qtl=2, n_epi=1, epi_pure=True)}

def hit(pw, e, tol=15.0):
    if not len(pw): return False
    s = pw[pw.p_bonf < 0.05]
    for r in s.itertuples():
        a = (r.chr1 == e["chr1"] and abs(r.cM1 - e["cM1"]) <= tol and r.chr2 == e["chr2"] and abs(r.cM2 - e["cM2"]) <= tol)
        b = (r.chr1 == e["chr2"] and abs(r.cM1 - e["cM2"]) <= tol and r.chr2 == e["chr1"] and abs(r.cM2 - e["cM1"]) <= tol)
        if a or b: return True
    return False

def run(kind, scen, reps, n, biallelic, out, grid=12.5):
    rows = []
    for rep in range(reps):
        kw = dict(SCEN[scen]); pop = simulate(kind, n=n, h2=0.5, seed=900 + rep, epi_sd=1.0, epi_biallelic=biallelic,
                                              qtl_mode="biallelic" if biallelic else None, **kw)
        cov = ["family"] if kind == "nam" else None; st = pop.groups.values if cov else None
        r = scan(pop, "y", covar_cols=cov, nperm=100, strata=st, seed=rep)
        q = multi_qtl(pop, "y", r.thresholds[0.05], covar_cols=cov, strata=st, refine=False)
        adj = [int(i) for i in q["index"]]
        for enc in ("founder", "snp"):
            pw = pairwise_scan(pop, "y", grid_cM=grid, encoding=enc, covar_cols=cov, adjust_idx=adj)
            nsig = int((pw.p_bonf < 0.05).sum()) if len(pw) else 0
            epi = pop.meta["truth_epi"]
            rows.append({"kind": kind, "scenario": scen, "arch": "biallelic" if biallelic else "multi-allelic", "enc": enc, "rep": rep,
                         "pairs": len(pw), "df": float(pw.df1.median()) if len(pw) else np.nan, "any_sig": nsig > 0,
                         "detected": hit(pw, epi[0]) if epi else np.nan})
    df = pd.DataFrame(rows); df.to_csv(out, mode="a", header=not __import__("os").path.exists(out), index=False); return df

if __name__ == "__main__":
    kind, scen, reps, n, bi, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5] == "1", sys.argv[6]
    t = time.time(); df = run(kind, scen, reps, n, bi, out)
    print(kind, scen, "biallelic" if bi else "multi", round(time.time() - t), "s"); print(df.groupby("enc").agg(any_sig=("any_sig", "mean"), detected=("detected", "mean"), df=("df", "median")).round(2))
