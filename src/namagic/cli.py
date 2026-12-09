import argparse, sys, warnings
from .popgen import Population


def main(argv=None):
    ap = argparse.ArgumentParser(prog="namagic", description="NAM/MAGIC QTL mapping with honest validation")
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("simulate"); s.add_argument("--kind", default="magic", choices=["magic", "nam"]); s.add_argument("--n", type=int, default=500)
    s.add_argument("--qtl", type=int, default=3); s.add_argument("--h2", type=float, default=0.6); s.add_argument("--seed", type=int, default=1)
    s.add_argument("--biallelic", action="store_true"); s.add_argument("--out", required=True)
    q = sub.add_parser("import-qtl2", help="R/qtl2 control file -> native population dir"); q.add_argument("control"); q.add_argument("--out", required=True)
    q.add_argument("--kind", default="magic"); q.add_argument("--switch-scale", type=float); q.add_argument("--eps", type=float)
    t = sub.add_parser("import-tables", help="CSV tables -> native population dir")
    for a in ("geno", "founders", "map", "pheno"): t.add_argument(f"--{a}", required=True)
    t.add_argument("--covar"); t.add_argument("--groups"); t.add_argument("--nam-restrict", action="store_true", help="restrict each line to founder 1 + the founder named like its group"); t.add_argument("--kind", default="magic"); t.add_argument("--out", required=True)
    t.add_argument("--switch-scale", type=float); t.add_argument("--eps", type=float); t.add_argument("--map-units", default="cM", choices=["cM", "Mb", "bp"]); t.add_argument("--cm-per-mb", type=float, default=4.0)
    i = sub.add_parser("inspect"); i.add_argument("dir")
    r = sub.add_parser("run"); r.add_argument("dir"); r.add_argument("--trait", action="append"); r.add_argument("--out", required=True)
    r.add_argument("--methods", default="hk-founder,hk-snp"); r.add_argument("--nperm", type=int, default=1000)
    r.add_argument("--n-sub", type=int, default=100); r.add_argument("--n-null", type=int, default=10); r.add_argument("--cv", action="store_true")
    r.add_argument("--covar", action="append"); r.add_argument("--epistasis", action="store_true"); r.add_argument("--gff"); r.add_argument("--functional"); r.add_argument("--go-names"); r.add_argument("--term-cols", action="append"); r.add_argument("--ann-interval", default="lod", choices=["lod", "bayes"]); r.add_argument("--pad-kb", type=float, default=0.0); r.add_argument("--keywords", help="comma-separated"); r.add_argument("--chr-map", help="e.g. Chr1=1,ChrC=C"); r.add_argument("--grid", type=float, default=10.0); r.add_argument("--seed", type=int, default=1); r.add_argument("--offline", action="store_true")
    b = sub.add_parser("benchmark"); b.add_argument("--kind", default="magic"); b.add_argument("--reps", type=int, default=10)
    b.add_argument("--methods", default="hk-founder,hk-snp"); b.add_argument("--n", type=int, default=300); b.add_argument("--h2", type=float, default=0.5)
    b.add_argument("--biallelic", action="store_true"); b.add_argument("--csv")
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore")
    if a.cmd == "simulate":
        from .simulate import simulate
        p = simulate(a.kind, n=a.n, n_qtl=a.qtl, h2=a.h2, seed=a.seed, qtl_biallelic=a.biallelic); p.save(a.out); print(p.summary())
    elif a.cmd == "import-qtl2":
        from .io import read_qtl2
        p = read_qtl2(a.control, kind=a.kind, switch_scale=a.switch_scale, eps=a.eps); p.save(a.out); print(p.summary()); print(p.qc)
    elif a.cmd == "import-tables":
        from .io import from_tables
        p = from_tables(a.geno, a.founders, a.map, a.pheno, a.covar, a.groups, a.kind, switch_scale=a.switch_scale, eps=a.eps, map_units=a.map_units, cm_per_mb=a.cm_per_mb, allowed_by_group=a.nam_restrict); p.save(a.out); print(p.summary()); print(p.qc)
    elif a.cmd == "inspect":
        from .hmm import reconstruction_confidence
        p = Population.load(a.dir); print(p.summary()); print(p.qc)
        c = reconstruction_confidence(p.probs); print(f"reconstruction confidence: mean {c.mean():.3f}, min {c.min():.3f}")
        print(p.pheno.describe().T)
    elif a.cmd == "run":
        from .pipeline import run_analysis
        p = Population.load(a.dir); ann = None
        if a.gff:
            from .annotate import Annotation
            cmap = dict(x.split("=") for x in a.chr_map.split(",")) if a.chr_map else None
            ann = Annotation.from_files(a.gff, a.functional, a.go_names, a.term_cols, cmap); print("annotation:", ann.summary())
        for tr in (a.trait or list(p.pheno.columns)):
            run_analysis(p, tr, a.out, a.methods.split(","), a.nperm, a.n_sub, a.n_null, cv=a.cv, covar_cols=a.covar, seed=a.seed, offline=a.offline, epistasis=a.epistasis, grid_cM=a.grid, annotation=ann, ann_interval=a.ann_interval, ann_pad_kb=a.pad_kb,
                         keywords=a.keywords.split(',') if a.keywords else None)
    elif a.cmd == "benchmark":
        from .benchmark import run_benchmark, summarize
        df = run_benchmark(a.kind, a.reps, tuple(a.methods.split(",")), a.n, a.h2, qtl_biallelic=a.biallelic)
        if a.csv: df.to_csv(a.csv, index=False)
        print(summarize(df).round(3).to_string())


if __name__ == "__main__":
    main()
