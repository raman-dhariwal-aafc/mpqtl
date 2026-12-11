"""One-file interactive HTML report (shareable; opens in any browser)."""
import html, json, datetime, re
from pathlib import Path
import numpy as np
import pandas as pd
from . import __version__
from . import plots as P


def _slug(title):
    t = str(title)
    m = re.match(r"Founder effects at chr (\S+) (\S+) cM", t)
    if m: return f"founder_effects_chr{m.group(1)}_{m.group(2)}cM"
    m = re.match(r"(chr\w+):(\d+)", t)
    if m: return f"gene_track_{m.group(1)}_{m.group(2)}"
    for pre, name in (("Genome scan", "genome_scan"), ("Founder contribution", "founder_contribution"), ("Founder-reconstruction", "reconstruction_confidence"),
                      ("Marker / line", "marker_filtering"), ("Phenotypic variance", "variance_explained"), ("Pairwise interaction", "epistasis_heatmap"),
                      ("Term enrichment", "term_enrichment"), ("Out-of-fold", "cross_validation")):
        if t.startswith(pre): return name
    g = re.sub(r"[^a-z0-9]+", "_", t.lower()).strip("_")
    return (g[:40].rsplit("_", 1)[0] if len(g) > 40 else g) or "figure"


def _tbl(df, floats=2):
    if df is None or len(df) == 0: return "<p><i>none</i></p>"
    return df.round(floats).to_html(index=False, border=0, classes="t", na_rep="–")


def build_report(pop, trait, scans, qtl, stability=None, cv=None, effects=None, params=None, out="report.html",
                 offline=False, benchmark_note=None, pve=None, epi=None, qpairs=None, ann_res=None,
                 fig_format="png", fig_scale=3, figures_dir=None):
    figs, first = [], [True]
    used = set()
    def add(fig, caption=""):
        if fig is None: return
        title = (fig.layout.title.text or "figure") if fig.layout.title else "figure"
        slug = _slug(title)
        while slug in used: slug += "_2"
        used.add(slug)
        cfg = {"displaylogo": False, "responsive": True, "toImageButtonOptions": {"format": fig_format, "scale": fig_scale, "filename": f"namagic_{trait}_{slug}"}}
        if figures_dir:
            Path(figures_dir).mkdir(parents=True, exist_ok=True)
            fig.write_html(str(Path(figures_dir) / f"{trait}_{slug}.html"), include_plotlyjs="cdn", config=cfg)
        h = fig.to_html(full_html=False, config=cfg, include_plotlyjs=("cdn" if not offline else True) if first[0] else False)
        first[0] = False
        figs.append(f"<div class='fig'>{h}<p class='cap'>{caption}</p></div>")
    parts = []
    s = pop.summary()
    parts.append("<h2>Population</h2>" + _tbl(pd.DataFrame([{k: (", ".join(v) if isinstance(v, list) else v) for k, v in s.items()}])))
    figs = []
    add(P.fig_founder_contrib(pop), "Mean founder probability per marker. Strong departures from expectation can indicate segregation distortion, genotyping artefacts or reconstruction problems.")
    add(P.fig_conf(pop), "Lines with low confidence usually have poor genotype quality or sit in regions with uninformative founder SNPs.")
    if pop.qc: add(P.fig_funnel(pop.qc))
    parts.append("<h2>Quality control</h2>" + "".join(figs)); figs = []
    add(P.fig_scan(pop, scans, qtl, stability, title=f"Genome scan: {trait}"),
        "LOD curves with permutation thresholds (dashed). Diamonds: QTL from the stepwise conditional search. "
        "Lower panel: fraction of resamples in which a QTL was called near each position; dotted line = 95th percentile of the maximum under phenotype permutation.")
    parts.append("<h2>Genome scan</h2>" + "".join(figs)); figs = []
    if qtl is not None:
        q = qtl.copy()
        if stability is not None: q["resample_incl"] = [stability.freq[i] for i in q["index"]]
        cols = [c for c in ["chr", "marker", "Mb", "cM", "LOD", "p", "lod_lo_Mb", "lod_hi_Mb", "lod_lo", "lod_hi", "bayes_lo", "bayes_hi", "resample_incl"] if c in q]
        parts.append("<h2>QTL (stepwise, conditional LOD)</h2>" + _tbl(q[cols], 3) +
                     "<p class='n'>lod_lo/hi: 1.5-LOD support interval. bayes_lo/hi: approximate 95% Bayes credible interval (flat prior; one QTL per chromosome region). "
                     "Markers inside an interval that are co-segregating cannot be separated by this population: treat intervals as candidate regions, not as proof of a single gene.</p>")
    if effects:
        for name, e in effects.items(): add(P.fig_effects(e, f"Founder effects at {name}"))
        parts.append("<h2>Founder effects</h2>" + "".join(figs)); figs = []
    if pve is not None and len(pve):
        add(P.fig_pve(pve), "Drop-one partial PVE per QTL in the combined population and, where groups exist, within each group (family / population). Groups are small, so their estimates are noisy. Compare 'ALL QTL' with the out-of-fold R2 in the prediction section.")
        wide = pve.pivot_table(index="QTL", columns="scope", values="partial_pve", sort=False).reset_index()
        parts.append("<h2>Variance explained</h2>" + "".join(figs) + _tbl(wide, 3)); figs = []
    if qpairs is not None and len(qpairs):
        cols = [c for c in ["chr1", "cM1", "chr2", "cM2", "lod_int", "df1", "p", "q_bh"] if c in qpairs]
        parts.append("<h2>Epistasis among called QTL (founder-class test)</h2><p class='n'>Founders at each QTL are grouped into two allele classes by their additive effects; 1 df per pair, BH-adjusted over pairs. Detects interactions between functionally distinct alleles that also differ additively; cannot detect pure epistasis.</p>" + _tbl(qpairs[cols], 4))
    if epi is not None and len(epi):
        add(P.fig_epistasis(epi, pop), "Digenic interaction test (conditional on additive effects of both loci and on the main QTL found). Pairs on the same chromosome closer than 20 cM are skipped.")
        cols = [c for c in ["chr1", "cM1", "chr2", "cM2", "lod_int", "df1", "p", "p_bonf", "q_bh"] if c in epi]
        parts.append("<h2>Epistasis</h2>" + "".join(figs) + _tbl(epi.head(10)[cols], 4)); figs = []
    if ann_res is not None:
        sm, genes, en, ivs = ann_res["summary"], ann_res["genes"], ann_res["enrichment"], ann_res["intervals"]
        top = scans[next(iter(scans))]
        for iv in list(ivs.itertuples())[:6]:
            g = genes[genes.qtl == iv.qtl]
            if len(g) <= 400: add(P.fig_gene_track(pop, top, iv, g), "")
        gcols = [c for c in ["qtl", "gene_id", "name", "start", "end", "distance_to_peak_kb", "description", "go", "keyword_hits"] if c in genes]
        parts.append("<h2>Candidate genes in QTL intervals</h2><p class='n'>Genes overlapping the QTL interval (" + html.escape(ann_res["interval_type"]) + " interval" + (f", +/- {ann_res['pad_kb']:.0f} kb" if ann_res["pad_kb"] else "") +
                     "). A gene in an interval is a candidate, not a finding: markers inside a co-segregating block cannot be separated, annotation and map coordinates must come from the same genome build, and low-recombination regions hold many genes.</p>"
                     + _tbl(sm, 2) + "".join(figs) + "<h3>Genes nearest each peak</h3>" + _tbl(genes.groupby("qtl").head(15)[gcols], 1)); figs = []
        if en is not None and len(en):
            add(P.fig_enrichment(en), "Grey: Fisher exact (assumes independent genes, anti-conservative for tandem clusters). Green: interval-permutation p (same number of consecutive genes at random positions); prefer this one. Permutation p cannot go below 1/(n+1).")
            parts.append("<h3>Term enrichment</h3>" + "".join(figs) + _tbl(en.head(20).drop(columns=["genes"]), 4)
                         + f"<p class='n'>Universe: {en.attrs.get('universe_annotated')} annotated genes; {en.attrs.get('genes_annotated_in_intervals')} annotated genes in intervals; {en.attrs.get('n_perm')} permutations.</p>"); figs = []
        elif en is not None:
            parts.append("<p class='n'>No term with at least 2 genes in the intervals, or no functional terms supplied.</p>")
    if pop.truth:
        parts.append("<h2>Simulated truth</h2>" + _tbl(pd.DataFrame([{k: v for k, v in t.items() if k != "effects"} for t in pop.truth])))
    if cv is not None:
        add(P.fig_cv(cv), "Models see only training-fold data for QTL selection, thresholding and tuning. Compare with mean_only (no information).")
        summ = cv.groupby("model")[["r", "R2"]].agg(["mean", "std"]).round(3); summ.columns = ["_".join(c) for c in summ.columns]
        parts.append("<h2>Prediction (nested cross-validation)</h2>" + "".join(figs) + _tbl(summ.reset_index(), 3)); figs = []
    if benchmark_note: parts.append(f"<h2>Notes</h2><p>{html.escape(benchmark_note)}</p>")
    parts.append("<h2>Reproducibility</h2><pre>" + html.escape(json.dumps({"namagic": __version__, "date": datetime.date.today().isoformat(),
                 "trait": trait, **(params or {})}, indent=1, default=str)) + "</pre>")
    css = ("body{font:15px/1.5 system-ui,sans-serif;max-width:1000px;margin:0 auto;padding:16px;color:#1c1c1c}h1{font-size:22px}h2{margin-top:28px;border-bottom:1px solid #ddd}"
           "table.t{border-collapse:collapse;font-size:13px}table.t td,table.t th{border-bottom:1px solid #eee;padding:3px 8px;text-align:left}.cap,.n{color:#666;font-size:12px}pre{background:#f6f6f6;padding:10px;overflow:auto}"
           ".fig{margin:8px 0}")
    doc = f"<!doctype html><html><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'><title>Namagic report: {html.escape(trait)}</title><style>{css}</style></head><body><h1>Namagic report: {html.escape(trait)}</h1>{''.join(parts)}</body></html>"
    open(out, "w").write(doc)
    return out
