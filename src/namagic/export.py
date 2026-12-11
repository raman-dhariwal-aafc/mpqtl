"""Reusable result files: consolidated QTL table, run parameters, README for the results folder, and a ZIP of everything."""
from __future__ import annotations
import datetime, json, re, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from . import __version__

# (regex on file name, description) in priority order
FILE_INFO = [
    (r"^qtl_summary_", "CONSOLIDATED QTL TABLE: one row per QTL per method with position, LOD, p-value, intervals, stability and variance explained (start here)"),
    (r"^report_.*_offline\.html$", "Interactive report, self-contained (works offline)"),
    (r"^report_.*\.html$", "Interactive report (loads plotly.js from the internet; open in a browser, print to PDF)"),
    (r"^parameters_.*\.json$", "All settings, thresholds, software version and data summary for this run (for methods sections and reproducibility)"),
    (r"^README_results\.txt$", "Explains every file in this download"),
    (r"^qtl_intervals_", "Physical interval (bp) of each QTL used for annotation"),
    (r"^qtl_pair_interactions_", "Interaction tests among the called QTL (founder-class test)"),
    (r"^qtl_.*\.csv$", "QTL table for one method (conditional LOD, 1.5-LOD and Bayes intervals)"),
    (r"^scan_.*\.csv$", "LOD profile along the genome, one row per marker, with p-values (for your own plots)"),
    (r"^pve_.*\.csv$", "Phenotypic variance explained per QTL: combined population and per family/group"),
    (r"^epistasis_.*\.csv$", "All tested marker pairs: interaction LOD, p, Bonferroni and BH-adjusted values"),
    (r"^cosegregation_blocks\.csv$", "Groups of adjacent markers that cannot be told apart in this population (real mapping resolution)"),
    (r"^cv_.*\.csv$", "Cross-validation results (out-of-fold prediction of several models)"),
    (r"^candidate_genes_", "Genes overlapping each QTL interval, ordered by distance to the peak"),
    (r"^enrichment_", "Term enrichment in the QTL intervals (Fisher and permutation p-values)"),
    (r"^allele_map\.csv$", "Per-marker translation of raw calls to A/B with counts and QC flags"),
    (r"^genotypes_AB_", "Genotypes translated to A/B (A = first founder / common parent allele)"),
]


def describe(name):
    base = Path(name).name
    for rx, d in FILE_INFO:
        if re.search(rx, base): return d
    return ""


def qtl_summary(trait, calls, primary, stab, pvet, n_used):
    cols = ["trait", "method", "n_lines", "chr", "marker", "position_cM", "position_Mb", "LOD_conditional", "p_value", "ci_1.5LOD_low_cM", "ci_1.5LOD_high_cM",
            "ci_1.5LOD_low_Mb", "ci_1.5LOD_high_Mb", "bayes95_low_cM", "bayes95_high_cM", "bayes95_low_Mb", "bayes95_high_Mb", "resample_inclusion", "partial_PVE_combined"]
    rows = []
    for m, c in calls.items():
        if not len(c): continue
        d = pd.DataFrame({"trait": trait, "method": m, "n_lines": n_used, "chr": c["chr"].values, "marker": c["marker"].values, "position_cM": c["cM"].values,
                          "LOD_conditional": c["LOD"].values, "p_value": c["p"].values, "ci_1.5LOD_low_cM": c["lod_lo"].values, "ci_1.5LOD_high_cM": c["lod_hi"].values,
                          "bayes95_low_cM": c["bayes_lo"].values, "bayes95_high_cM": c["bayes_hi"].values})
        if "Mb" in c:
            d["position_Mb"] = c["Mb"].values; d["ci_1.5LOD_low_Mb"] = c["lod_lo_Mb"].values; d["ci_1.5LOD_high_Mb"] = c["lod_hi_Mb"].values
            d["bayes95_low_Mb"] = c["bayes_lo_Mb"].values; d["bayes95_high_Mb"] = c["bayes_hi_Mb"].values
        if m == primary:
            if stab is not None: d["resample_inclusion"] = [float(stab.freq[int(i)]) for i in c["index"]]
            if pvet is not None and len(pvet):
                comb = pvet[pvet.scope == "combined"].set_index("QTL")["partial_pve"]
                d["partial_PVE_combined"] = [float(comb.get(f"chr{r.chr}:{r.cM:.0f}", np.nan)) for r in c.itertuples()]
        rows.append(d)
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=cols)
    return out.reindex(columns=[c for c in cols if c in out.columns or c in ("position_Mb",)]).dropna(axis=1, how="all") if len(out) else out


def parameters(pop, trait, methods, results, settings, ann=None):
    thr = {m: {str(a): v for a, v in r.thresholds.items()} for m, r in results.items()}
    meta = {k: v for k, v in pop.meta.items() if k in ("eps", "switch_scale", "map_units", "cm_per_mb", "hmm_by_group", "input_format", "common_founder", "conversion", "families")}
    return {"software": "Namagic", "version": __version__, "date": datetime.date.today().isoformat(), "trait": trait, "methods": list(methods),
            "permutation_thresholds_LOD": thr, "n_lines_used": next(iter(results.values())).n, "settings": settings, "population": pop.summary(),
            "import_summary": pop.qc, "import_meta": meta, "annotation": ann,
            "notes": "LOD thresholds are genome-wide maxima from phenotype permutations. Intervals: 1.5-LOD support and approximate 95% Bayes. PVE values are in-sample (upper bounds)."}


def write_readme(out_dir, trait):
    out = Path(out_dir); files = sorted(f.name for f in out.iterdir() if f.is_file())
    fig = sorted((out / "figures").glob("*.html")) if (out / "figures").exists() else []
    L = [f"NAMAGIC RESULTS for trait '{trait}'  (software version {__version__}, {datetime.date.today().isoformat()})", "",
         "Open the report (report_*.html) in a browser for the interactive figures and tables; print it to PDF from the browser to get a PDF.",
         "All tables are comma-separated UTF-8 text with a header row; they open in Excel, R (read.csv), Python (pandas.read_csv).", "", "FILES", ""]
    for f in files:
        d = describe(f)
        if d: L.append(f"  {f}\n      {d}")
    if fig: L += ["", f"  figures/  ({len(fig)} interactive figures, one HTML file each; the camera icon in a figure's toolbar saves it as an image)"]
    L += ["", "COLUMNS OF THE CONSOLIDATED QTL TABLE (qtl_summary_*.csv)", "",
          "  method               analysis model: hk-founder = founder-haplotype effects; hk-snp = single SNP; hk-common = common parent vs donors",
          "  chr, marker          chromosome and the marker at the QTL peak",
          "  position_cM/Mb       peak position (Mb only when the map has physical positions; a constant cM/Mb proxy is noted in parameters_*.json if used)",
          "  LOD_conditional      LOD of this QTL given the other QTL in the model", "  p_value              nominal F-test p-value at the peak (use the permutation threshold in parameters_*.json for genome-wide significance)",
          "  ci_1.5LOD_*          1.5-LOD support interval", "  bayes95_*            approximate 95% Bayes credible interval (assumes one QTL in the region)",
          "  resample_inclusion   fraction of 50% subsamples in which a QTL was called near this position (primary method only; higher = more stable)",
          "  partial_PVE_combined drop-one share of phenotypic variance explained in the combined population (in-sample, an upper bound; primary method only)", "",
          "CAUTION: a gene or marker inside an interval is a candidate, not a finding. See the report notes and the project documentation."]
    (out / "README_results.txt").write_text("\n".join(L) + "\n")


def make_zip(out_dir, trait):
    out = Path(out_dir); root = f"namagic_results_{trait}"; zp = out / f"{root}.zip"
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(out.iterdir()):
            if not f.is_file() or f.suffix == ".zip": continue
            top = f.suffix in (".html", ".json") or f.name == "README_results.txt"
            z.write(f, f"{root}/{f.name}" if top else f"{root}/tables/{f.name}")
        if (out / "figures").exists():
            for f in sorted((out / "figures").glob("*.html")): z.write(f, f"{root}/figures/{f.name}")
    return zp
