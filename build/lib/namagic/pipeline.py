"""End-to-end analysis for one trait: scan(s) -> stepwise QTL -> stability -> effects -> (nested CV) -> report."""
from pathlib import Path
import numpy as np
import pandas as pd
from .scan import scan, multi_qtl
from .select import stability_selection, nested_cv
from .finemap import founder_effects, cosegregation_blocks
from .report import build_report
from .variance import pve_table
from .epistasis import pairwise_scan, qtl_interactions
from .benchmark import METHODS


def _add_mb(df, pop):
    k = pop.meta.get("cm_per_mb")
    if k and len(df):
        df["Mb"] = df["cM"] / k; df["lod_lo_Mb"] = df["lod_lo"] / k; df["lod_hi_Mb"] = df["lod_hi"] / k
        df["bayes_lo_Mb"] = df["bayes_lo"] / k; df["bayes_hi_Mb"] = df["bayes_hi"] / k
    return df


def run_analysis(pop, trait, out_dir, methods=("hk-founder", "hk-snp"), nperm=1000, n_sub=100, n_null=10, n_sub_null=20,
                 cv=False, cv_repeats=2, covar_cols=None, seed=1, log=print, offline=False, epistasis=False, grid_cM=10.0,
                 annotation=None, ann_interval="lod", ann_pad_kb=0.0, keywords=None, enrich_perm=5000, enrich_namespaces=None,
                 fig_format="png", fig_scale=3, offline_copy=False, save_figures=True):
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    if covar_cols is None: covar_cols = list(pop.covar.columns) if pop.covar is not None else []
    covar_cols = covar_cols or None
    strata = pop.groups.values if pop.groups is not None else None
    methods = [m for m in methods if not (METHODS[m][1] == "snp" and pop.founder_snp is None)]
    results, calls = {}, {}
    for name in methods:
        model, enc = METHODS[name]
        log(f"[{trait}] scan {name} ({nperm} permutations)")
        r = scan(pop, trait, model, enc, covar_cols, nperm, seed=seed, strata=strata)
        results[name] = r
        calls[name] = _add_mb(multi_qtl(pop, trait, r.thresholds[0.05], model, enc, covar_cols, strata), pop)
        r.table().to_csv(out / f"scan_{trait}_{name}.csv", index=False)
        calls[name].to_csv(out / f"qtl_{trait}_{name}.csv", index=False)
        log(f"    threshold(5%)={r.thresholds[0.05]:.2f}  QTL called: {len(calls[name])}")
    primary = methods[0]; model, enc = METHODS[primary]
    qtl = calls[primary]
    log(f"[{trait}] stability selection ({n_sub} subsamples, {n_null} permutation nulls) on {primary}")
    stab = stability_selection(pop, trait, results[primary].thresholds[0.05], model, enc, covar_cols, strata,
                               n_sub=n_sub, n_null=n_null, n_sub_null=n_sub_null, seed=seed)
    effects = {}
    for r in qtl.itertuples():
        effects[f"chr {r.chr} {r.cM:.0f} cM"] = founder_effects(pop, trait, int(r.index), covar_cols)
    _, blocks = cosegregation_blocks(pop.probs, pop.chrom, pop.cm)
    blocks.to_csv(out / "cosegregation_blocks.csv", index=False)
    pvet = pve_table(pop, trait, qtl, covar_cols, enc) if len(qtl) else None
    if pvet is not None: pvet.to_csv(out / f"pve_{trait}.csv", index=False)
    epi = None
    if epistasis:
        log(f"[{trait}] pairwise interaction scan (grid {grid_cM} cM)")
        epi = pairwise_scan(pop, trait, grid_cM=grid_cM, covar_cols=covar_cols, adjust_idx=[int(i) for i in qtl["index"]])
        epi.to_csv(out / f"epistasis_{trait}.csv", index=False)
        log(f"    {epi.attrs.get('pairs')} pairs, encoding={epi.attrs.get('encoding')}, significant (Bonferroni 5%): {int((epi.p_bonf < 0.05).sum()) if len(epi) else 0}")
    qpairs = None
    if epistasis and len(qtl) > 1:
        qpairs = qtl_interactions(pop, trait, list(qtl["index"]), covar_cols)
        qpairs.to_csv(out / f"qtl_pair_interactions_{trait}.csv", index=False)
        log(f"    QTL x QTL class-based test: {len(qpairs)} pairs, BH<0.05: {int((qpairs.q_bh < 0.05).sum()) if len(qpairs) else 0}")
    ann_res = None
    if annotation is not None and len(qtl):
        from .annotate import qtl_physical_intervals, genes_in_intervals, interval_summary, enrichment
        log(f"[{trait}] annotation: {len(annotation.genes)} genes")
        ivs = qtl_physical_intervals(pop, qtl, ann_interval, ann_pad_kb)
        genes = genes_in_intervals(annotation, ivs, keywords)
        sm = interval_summary(ivs, genes)
        ens = [enrichment(annotation, ivs, ns, n_perm=enrich_perm, seed=seed) for ns in (enrich_namespaces or list(annotation.terms))]
        en = None
        for ns, e in zip(enrich_namespaces or list(annotation.terms), ens):
            if len(e): e.insert(0, "namespace", ns)
        en = __import__("pandas").concat([e for e in ens if len(e)], ignore_index=True).sort_values("p_perm") if any(len(e) for e in ens) else None
        ivs.to_csv(out / f"qtl_intervals_{trait}.csv", index=False); genes.to_csv(out / f"candidate_genes_{trait}.csv", index=False)
        if en is not None: en.to_csv(out / f"enrichment_{trait}.csv", index=False)
        log(f"    {len(genes)} genes in {len(ivs)} intervals; enrichment terms tested: {0 if en is None else len(en)}")
        ann_res = {"summary": sm, "genes": genes, "enrichment": en, "intervals": ivs, "interval_type": ann_interval, "pad_kb": ann_pad_kb}
    cvdf = None
    if cv:
        log(f"[{trait}] nested cross-validation")
        cvdf = nested_cv(pop, trait, repeats=cv_repeats, covar_cols=covar_cols, seed=seed, model=model,
                         models=("scan_ols", "ridge_all", "ridge_sel", "rf_sel", "gbm_sel", "mlp_sel"))
        cvdf.to_csv(out / f"cv_{trait}.csv", index=False)
    note = (f"{len(blocks)} co-segregation blocks over {pop.m} markers (median {blocks.markers.median():.0f} markers/block)."
            " Peak resolution is limited by recombination in this population, not by marker density.")
    rpt = dict(params={"methods": methods, "nperm": nperm, "n_sub": n_sub, "n_null": n_null, "covariates": covar_cols,
                       "seed": seed, "population": pop.summary(), "n_used": results[primary].n},
               benchmark_note=note, pve=pvet, epi=epi, qpairs=qpairs, ann_res=ann_res, fig_format=fig_format, fig_scale=fig_scale)
    rep = build_report(pop, trait, results, qtl, stab, cvdf, effects, out=str(out / f"report_{trait}.html"), offline=offline,
                       figures_dir=str(out / "figures") if save_figures else None, **rpt)
    if offline_copy and not offline:
        build_report(pop, trait, results, qtl, stab, cvdf, effects, out=str(out / f"report_{trait}_offline.html"), offline=True, **rpt)
    from .export import qtl_summary, parameters, write_readme, make_zip
    qtl_summary(trait, calls, primary, stab, pvet, results[primary].n).to_csv(out / f"qtl_summary_{trait}.csv", index=False)
    import json as _json
    settings = {"nperm": nperm, "n_sub": n_sub, "n_null": n_null, "n_sub_null": n_sub_null, "cv": bool(cv), "epistasis": bool(epistasis), "seed": seed,
                "covariates": covar_cols, "annotation_interval": ann_interval if annotation is not None else None}
    (out / f"parameters_{trait}.json").write_text(_json.dumps(parameters(pop, trait, methods, results, settings, None if annotation is None else annotation.summary()), indent=1, default=str))
    write_readme(out, trait); zp = make_zip(out, trait)
    log(f"[{trait}] report: {rep}")
    return {"results": results, "calls": calls, "stability": stab, "cv": cvdf, "report": rep, "zip": str(zp)}
