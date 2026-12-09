"""Does pooling (NAM) or multi-generation intercrossing (MAGIC) improve mapping resolution? Simulation study."""
import sys, time, warnings
import numpy as np, pandas as pd
from namagic import simulate, scan, multi_qtl
from namagic.benchmark import evaluate
warnings.filterwarnings("ignore")
SC = {  # name: (kind, simulate kwargs)
 "RIL n=100 (one family)":          ("nam",   dict(n=100, n_families=1, qtl_mode="shared")),
 "RIL n=500 (one family)":          ("nam",   dict(n=500, n_families=1, qtl_mode="shared")),
 "NAM 5x100, shared QTL allele":    ("nam",   dict(n=500, n_families=5, qtl_mode="shared")),
 "NAM 5x100, donor-specific allele": ("nam",  dict(n=500, n_families=5, qtl_mode="donor_specific")),
 "MAGIC n=500 (4 bp/100cM)":        ("magic", dict(n=500, breakpoints=4.0, qtl_mode="biallelic_fixed")),
 "MAGIC n=500 (8 bp/100cM)":        ("magic", dict(n=500, breakpoints=8.0, qtl_mode="biallelic_fixed")),
}
def run(reps, out):
    rows = []
    for name, (kind, kw) in SC.items():
        for rep in range(reps):
            pop = simulate(kind, n_chr=3, spacing=0.5, noise_sd=1.0, n_qtl=2, seed=500 + rep, **kw)
            nam = kind == "nam"; cov = ["family"] if nam and kw.get("n_families", 1) > 1 else None
            strata = pop.groups.values if cov else None
            for enc in ("founder", "snp"):
                r = scan(pop, "y", encoding=enc, covar_cols=cov, nperm=100, strata=strata, seed=rep)
                calls = multi_qtl(pop, "y", r.thresholds[0.05], encoding=enc, covar_cols=cov, strata=strata, max_qtl=4)
                rows.append({"scenario": name, "encoding": enc, "rep": rep, **evaluate(pop, calls)})
    df = pd.DataFrame(rows); df.to_csv(out, index=False); return df
if __name__ == "__main__":
    t = time.time(); df = run(int(sys.argv[1]), sys.argv[2])
    g = df.groupby(["scenario", "encoding"], sort=False).agg(power=("tp", "sum"), true=("true_qtl", "sum"), fp=("fp", "mean"), err_cM=("err_cM", "mean"),
        width_lod=("width_lod", "mean"), width_bayes=("width_bayes", "mean"), cover_bayes=("cover_bayes", "mean"))
    g["power"] = g.power / g.pop("true"); print(round(time.time() - t), "s"); print(g.round(2).to_string())
