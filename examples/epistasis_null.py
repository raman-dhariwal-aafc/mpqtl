"""Type I error of the pairwise interaction scan under purely additive phenotypes."""
import sys, time, warnings
import pandas as pd
from namagic import simulate, scan, multi_qtl, pairwise_scan
warnings.filterwarnings("ignore")
kind, reps, seed0, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rows = []
for rep in range(reps):
    pop = simulate(kind, n=400, h2=0.5, seed=seed0 + rep, n_qtl=3, n_epi=0)
    cov = ["family"] if kind == "nam" else None; st = pop.groups.values if cov else None
    r = scan(pop, "y", covar_cols=cov, nperm=50, strata=st, seed=rep)
    q = multi_qtl(pop, "y", r.thresholds[0.05], covar_cols=cov, strata=st, refine=False)
    adj = [int(i) for i in q["index"]]
    for enc in ("founder", "snp"):
        pw = pairwise_scan(pop, "y", grid_cM=12.5, encoding=enc, covar_cols=cov, adjust_idx=adj)
        rows.append({"kind": kind, "enc": enc, "any_sig_bonf": bool((pw.p_bonf < 0.05).any()), "any_sig_bh": bool((pw.q_bh < 0.05).any()),
                     "frac_p05": float((pw.p < 0.05).mean())})
pd.DataFrame(rows).to_csv(out, mode="a", header=False, index=False)
