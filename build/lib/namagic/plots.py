"""Interactive Plotly figures (also work in the browser via Pyodide)."""
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

COL = {"hk-founder": "#1f6feb", "hk-snp": "#d9480f", "lmm-founder": "#7048e8", "lmm-snp": "#c2255c", "hk-common": "#0b7285", "lmm-common": "#0b7285"}
GREEN = "#2b8a3e"


def _layout(pop, gap=8.0):
    off, mids, start = {}, [], 0.0
    for c, sl in pop.chr_slices().items():
        off[c] = start; length = pop.cm[sl].max()
        mids.append((c, start + length / 2)); start += length + gap
    x = np.array([off[c] + v for c, v in zip(pop.chrom, pop.cm)])
    return x, off, mids, start


def _shade(fig, pop, off, row=None):
    for i, (c, sl) in enumerate(pop.chr_slices().items()):
        if i % 2 == 0:
            kw = dict(row=row, col=1) if row else {}
            fig.add_vrect(x0=off[c], x1=off[c] + pop.cm[sl].max(), fillcolor="rgba(128,128,128,0.08)", line_width=0, layer="below", **kw)


def fig_scan(pop, results, qtl=None, stability=None, title="Genome scan"):
    x, off, mids, _ = _layout(pop)
    rows = 2 if stability is not None else 1
    fig = make_subplots(rows=rows, cols=1, shared_xaxes=True, vertical_spacing=0.04, row_heights=[0.75, 0.25] if rows == 2 else [1])
    _shade(fig, pop, off, 1 if rows == 2 else None)
    for name, r in results.items():
        col = COL.get(name, "#444")
        for c, sl in pop.chr_slices().items():
            fig.add_trace(go.Scatter(x=x[sl], y=r.lod[sl], mode="lines", name=name, legendgroup=name, showlegend=(c == list(pop.chr_slices())[0]),
                                     line=dict(color=col, width=1.8), hovertemplate=f"{name}<br>chr {c} %{{customdata:.1f}} cM<br>LOD %{{y:.2f}}<extra></extra>",
                                     customdata=pop.cm[sl]), row=1, col=1)
        t = r.thresholds.get(0.05)
        if t: fig.add_hline(y=t, line=dict(color=col, dash="dash", width=1), row=1, col=1, annotation_text=f"{name} 5%: {t:.1f}", annotation_position="top right", annotation_font_size=10)
    if pop.truth:
        fig.add_trace(go.Scatter(x=[x[q["index"]] for q in pop.truth], y=[0] * len(pop.truth), mode="markers", name="true QTL",
                                 marker=dict(symbol="triangle-up", size=12, color="black"),
                                 hovertext=[f"true QTL chr {q['chr']} {q['cM']:.0f} cM" for q in pop.truth]), row=1, col=1)
    if qtl is not None and len(qtl):
        fig.add_trace(go.Scatter(x=[x[i] for i in qtl["index"]], y=qtl["LOD"], mode="markers", name="called QTL",
                                 marker=dict(symbol="diamond", size=10, color="#f08c00", line=dict(color="black", width=1)),
                                 hovertext=[f"chr {r.chr}:{r.cM:.0f} cM, LOD {r.LOD:.1f}<br>1.5-LOD {r.lod_lo:.0f}-{r.lod_hi:.0f}, Bayes95 {r.bayes_lo:.0f}-{r.bayes_hi:.0f}" for r in qtl.itertuples()]), row=1, col=1)
    if stability is not None:
        fig.add_trace(go.Bar(x=x, y=stability.freq, marker_color=GREEN, name="resample inclusion", width=1.6), row=2, col=1)
        nq = stability.null_quantile(0.95)
        if nq == nq: fig.add_hline(y=nq, line=dict(color="gray", dash="dot"), row=2, col=1, annotation_text=f"permutation null 95%: {nq:.2f}", annotation_font_size=10)
        fig.update_yaxes(title_text="inclusion", range=[0, 1.02], row=2, col=1)
    fig.update_yaxes(title_text="LOD", row=1, col=1, rangemode="tozero")
    fig.update_xaxes(tickmode="array", tickvals=[m for _, m in mids], ticktext=[c for c, _ in mids], title_text="chromosome", row=rows, col=1)
    fig.update_layout(title=title, height=520 if rows == 2 else 400, margin=dict(l=50, r=20, t=50, b=40), hovermode="closest",
                      legend=dict(orientation="h", y=1.1), template="plotly_white")
    return fig


def fig_effects(eff, title="Founder effects"):
    e = eff.dropna(subset=["effect"])
    fig = go.Figure(go.Bar(x=e["founder"], y=e["effect"], error_y=dict(type="data", array=1.96 * e["se"]), marker_color="#1f6feb",
                           hovertemplate="%{x}<br>effect %{y:.2f}<extra></extra>"))
    fig.update_layout(title=title, yaxis_title="effect vs founder mean (±1.96 SE)", height=320, template="plotly_white", margin=dict(l=50, r=20, t=50, b=40))
    return fig


def fig_cv(cv):
    order = cv.groupby("model")["r"].mean().sort_values().index.tolist()
    fig = go.Figure()
    for m in order:
        d = cv[cv.model == m]
        fig.add_trace(go.Box(y=d["r"], name=m, boxpoints="all", jitter=0.4, marker_color="#7048e8" if m == "mean_only" else "#1f6feb"))
    fig.update_layout(title="Out-of-fold prediction (selection + tuning inside each training fold)", yaxis_title="Pearson r", showlegend=False,
                      height=380, template="plotly_white", margin=dict(l=50, r=20, t=50, b=40))
    return fig


def fig_founder_contrib(pop):
    x, off, mids, _ = _layout(pop)
    Z = pop.probs.mean(0).T
    fig = go.Figure(go.Heatmap(x=x, y=pop.founders, z=Z, colorscale="Viridis", colorbar=dict(title="mean prob")))
    fig.update_xaxes(tickmode="array", tickvals=[m for _, m in mids], ticktext=[c for c, _ in mids])
    fig.update_layout(title="Founder contribution along the genome (segregation distortion check)", height=60 + 22 * pop.K + 120,
                      template="plotly_white", margin=dict(l=60, r=20, t=50, b=40))
    return fig


def fig_funnel(qc):
    keys = [k for k in qc if isinstance(qc[k], (int, float))]
    if not keys: return None
    fig = go.Figure(go.Bar(y=keys[::-1], x=[qc[k] for k in keys][::-1], orientation="h", marker_color="#1f6feb"))
    fig.update_layout(title="Marker / line filtering", height=60 + 40 * len(keys), template="plotly_white", margin=dict(l=220, r=20, t=50, b=30))
    return fig


def fig_ld(C, labels, title="Marker correlation (founder-probability)"):
    fig = go.Figure(go.Heatmap(z=C, x=labels, y=labels, zmin=0, zmax=1, colorscale="Blues"))
    fig.update_layout(title=title, height=420, width=480, template="plotly_white", margin=dict(l=50, r=20, t=50, b=40))
    return fig


def fig_conf(pop):
    from .hmm import reconstruction_confidence
    c = reconstruction_confidence(pop.probs)
    fig = go.Figure(go.Histogram(x=c, nbinsx=30, marker_color="#1f6feb"))
    fig.update_layout(title="Founder-reconstruction confidence per line (mean max posterior)", height=300, template="plotly_white", margin=dict(l=50, r=20, t=50, b=40))
    return fig


def fig_pve(tab):
    fig = go.Figure()
    for scope in tab["scope"].unique():
        d = tab[tab.scope == scope]
        fig.add_trace(go.Bar(x=d["QTL"], y=d["partial_pve"], name=f"{scope} (n={int(d.n.iloc[0])})"))
    fig.update_layout(barmode="group", title="Phenotypic variance explained (in-sample; upper bound)", yaxis_title="PVE (partial, drop-one)",
                      height=380, template="plotly_white", margin=dict(l=50, r=20, t=50, b=60))
    return fig


def fig_epistasis(pw, pop, top=1):
    if pw is None or not len(pw): return None
    lab = lambda c, m: f"{c}:{m:.0f}"
    names = sorted({(r.chr1, r.cM1) for r in pw.itertuples()} | {(r.chr2, r.cM2) for r in pw.itertuples()},
                   key=lambda t: (list(pop.chr_slices()).index(t[0]), t[1]))
    pos = {n: i for i, n in enumerate(names)}
    Z = np.full((len(names), len(names)), np.nan)
    for r in pw.itertuples():
        i, j = pos[(r.chr1, r.cM1)], pos[(r.chr2, r.cM2)]
        Z[i, j] = Z[j, i] = r.lod_int
    labs = [lab(c, m) for c, m in names]
    fig = go.Figure(go.Heatmap(z=Z, x=labs, y=labs, colorscale="Viridis", colorbar=dict(title="LOD interaction"),
                               hovertemplate="%{x} x %{y}<br>LOD_int %{z:.2f}<extra></extra>"))
    thr = pw[pw.p_bonf < 0.05]
    fig.update_layout(title=f"Pairwise interaction scan ({pw.attrs.get('encoding')} encoding, {pw.attrs.get('pairs')} pairs; {len(thr)} significant at Bonferroni 5%)",
                      height=560, width=640, template="plotly_white", margin=dict(l=70, r=20, t=50, b=70))
    return fig


def fig_gene_track(pop, scan_res, iv, genes, flank_frac=0.35):
    """Locus view for one QTL: LOD against physical position (top) and gene models (bottom, packed into lanes)."""
    chrom, mb = pop.chrom, pop.markers["Mb"].to_numpy(float)
    a, b = iv.start_bp / 1e6, iv.end_bp / 1e6; pad = max((b - a) * flank_frac, 0.05)
    sel = np.flatnonzero((chrom == iv.chr) & (mb >= a - pad) & (mb <= b + pad))
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.03, row_heights=[0.45, 0.55])
    if len(sel):
        fig.add_trace(go.Scatter(x=mb[sel], y=scan_res.lod[sel], mode="lines", line=dict(color="#1f6feb"), name="LOD", hovertemplate="%{x:.3f} Mb<br>LOD %{y:.1f}<extra></extra>"), row=1, col=1)
    fig.add_vrect(x0=a, x1=b, fillcolor="rgba(240,140,0,0.15)", line_width=0, row="all", col=1)
    fig.add_vline(x=iv.peak_bp / 1e6, line=dict(color="#d9480f", dash="dot"), row="all", col=1)
    g = genes.sort_values("start"); lanes_end, ys = [], []
    for r in g.itertuples():
        for k, e in enumerate(lanes_end):
            if r.start > e + 2000: lanes_end[k] = r.end; ys.append(k); break
        else: lanes_end.append(r.end); ys.append(len(lanes_end) - 1)
    for r, y in zip(g.itertuples(), ys):
        hit = bool(getattr(r, "keyword_hits", ""))
        fig.add_trace(go.Scatter(x=[r.start / 1e6, r.end / 1e6], y=[-y, -y], mode="lines", line=dict(width=7, color="#c2255c" if hit else "#868e96"), showlegend=False,
                                 hovertext=f"{r.gene_id} {r.name}<br>{str(r.description)[:90]}<br>{r.distance_to_peak_kb:.0f} kb from peak", hoverinfo="text"), row=2, col=1)
    fig.update_yaxes(title_text="LOD", row=1, col=1, rangemode="tozero"); fig.update_yaxes(visible=False, row=2, col=1)
    fig.update_xaxes(title_text=f"chr {iv.chr} position (Mb)", row=2, col=1)
    fig.update_layout(title=f"{iv.qtl}: {len(g)} genes in {(b - a) * 1000:.0f} kb (red = keyword match)", height=420, template="plotly_white", margin=dict(l=50, r=20, t=50, b=40))
    return fig


def fig_enrichment(en, top=12):
    if en is None or not len(en): return None
    d = en.head(top).iloc[::-1]
    lab = [f"{t} {n[:40]}" for t, n in zip(d.term, d.name)]
    fig = go.Figure(go.Bar(y=lab, x=-np.log10(d.p_perm), orientation="h", marker_color="#2b8a3e", name="-log10 p (permutation)",
                           hovertemplate="%{y}<br>-log10 p %{x:.2f}<extra></extra>"))
    fig.add_trace(go.Bar(y=lab, x=-np.log10(d.p_fisher), orientation="h", marker_color="#adb5bd", name="-log10 p (Fisher)"))
    fig.update_layout(barmode="group", title="Term enrichment in QTL intervals", height=120 + 34 * len(d), template="plotly_white", margin=dict(l=260, r=20, t=50, b=40))
    return fig
