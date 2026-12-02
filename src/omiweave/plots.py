"""Plot helpers (plotly). One muted, colour-blind-safe palette everywhere."""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go

PALETTE = ["#3B6E8F", "#C8963E", "#6A9F6B", "#B5546A", "#7D6BA8", "#4F9E9A", "#A6763A",
           "#8E8E8E", "#2F4B5E", "#D4B483", "#9CB380", "#C98A9B", "#A99BC9", "#86B9B5",
           "#5C5C5C", "#E0C9A6"]
OTHER = "#D9D9D9"
TEMPLATE = "simple_white"


def natural_key(value) -> tuple:
    """Sort key that orders '0-5', '5-10', '10-15' numerically and 'S2' before 'S10'."""
    import re
    parts = re.split(r"(\d+(?:\.\d+)?)", str(value))
    return tuple((0, float(p)) if re.fullmatch(r"\d+(?:\.\d+)?", p) else (1, p.lower()) for p in parts if p != "")


def natural_sorted(values) -> list:
    return sorted(pd.unique(pd.Series(list(values)).astype(str)), key=natural_key)


def _style(fig: go.Figure, title: str | None = None, height: int = 450) -> go.Figure:
    fig.update_layout(template=TEMPLATE, title=title, height=height, font=dict(size=13),
                      legend=dict(font=dict(size=11)), margin=dict(l=60, r=20, t=60, b=60))
    return fig


def _ordinal(cats: list[str]) -> bool:
    """Labels that encode an ordered numeric position (depth slices '0-5', '5-10', ...;
    time points 'W1', 'W2', ...): coloured with a sequential scale so neighbours look alike."""
    import re
    return len(cats) >= 5 and all(re.search(r"\d", c) for c in cats) and \
        len({re.sub(r"[\d.]+", "#", c) for c in cats}) == 1


def colour_map(values, keep_order: bool = False, ordinal: bool = True) -> dict:
    """Colour per category. Ordinal labels get a sequential (viridis) scale in natural
    order; others the categorical palette. 'Other'/'Unassigned' are grey."""
    cats = list(pd.unique(pd.Series(list(values)).astype(str))) if keep_order else natural_sorted(values)
    special = {"Other", "Unassigned"}
    plain = [c for c in cats if c not in special]
    if ordinal and _ordinal(plain):
        from plotly.colors import sample_colorscale
        cols = sample_colorscale("Viridis", [i / max(1, len(plain) - 1) for i in range(len(plain))])
        cmap = dict(zip(plain, cols))
    else:
        cmap = {c: PALETTE[i % len(PALETTE)] for i, c in enumerate(plain)}
    cmap.update({c: OTHER for c in cats if c in special})
    return cmap


def stacked_bar(rel: pd.DataFrame, sample_meta: pd.Series | None, title: str) -> go.Figure:
    long = rel.reset_index(names="sample").melt(id_vars="sample", var_name="taxon", value_name="abundance")
    order = natural_sorted(rel.index)
    if sample_meta is not None:
        grp = sample_meta.reindex(rel.index).astype(str)
        order = sorted(rel.index.astype(str), key=lambda s: (natural_key(grp[s]), natural_key(s)))
    fig = px.bar(long, x="sample", y="abundance", color="taxon", category_orders={"sample": order, "taxon": list(rel.columns)},
                 color_discrete_map=colour_map(rel.columns, keep_order=True, ordinal=False))
    fig.update_layout(barmode="stack", yaxis_title="Relative abundance", xaxis_title=None)
    return _style(fig, title, 500)


def heatmap(df: pd.DataFrame, title: str, zmid: float | None = None, colorscale="RdBu_r", text=True) -> go.Figure:
    fig = go.Figure(go.Heatmap(z=df.to_numpy(), x=[str(c) for c in df.columns], y=[str(i) for i in df.index],
                               colorscale=colorscale, zmid=zmid,
                               text=np.round(df.to_numpy(), 2) if text and df.size <= 900 else None,
                               texttemplate="%{text}" if text and df.size <= 900 else None))
    return _style(fig, title, max(350, 22 * len(df) + 150))


def boxplot(df: pd.DataFrame, x: str, y: str, title: str, facet: str | None = None) -> go.Figure:
    order = natural_sorted(df[x])
    fig = px.box(df.assign(**{x: df[x].astype(str)}), x=x, y=y, color=x, points="all", facet_col=facet, facet_col_wrap=2,
                 color_discrete_map=colour_map(df[x]), category_orders={x: order})
    fig.update_yaxes(matches=None, showticklabels=True)
    fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1]))
    return _style(fig, title, 380 * max(1, int(np.ceil(df[facet].nunique() / 2))) if facet else 420)


def ordination(scores: pd.DataFrame, colour: pd.Series | None, title: str, labels=("Axis 1", "Axis 2"),
               arrows: pd.DataFrame | None = None) -> go.Figure:
    d = scores.iloc[:, :2].copy()
    d.columns = ["x", "y"]
    d["sample"] = d.index
    if colour is not None:
        d[colour.name or "group"] = colour.loc[d.index].values
        cname = colour.name or "group"
        if pd.api.types.is_numeric_dtype(colour):
            fig = px.scatter(d, x="x", y="y", color=cname, hover_name="sample", color_continuous_scale="Viridis")
        else:
            d[cname] = d[cname].astype(str)
            fig = px.scatter(d, x="x", y="y", color=cname, hover_name="sample", color_discrete_map=colour_map(d[cname]),
                             category_orders={cname: natural_sorted(d[cname])})
    else:
        fig = px.scatter(d, x="x", y="y", hover_name="sample")
    fig.update_traces(marker=dict(size=10, line=dict(width=0.5, color="white")))
    if arrows is not None and len(arrows):
        span = max(d["x"].abs().max(), d["y"].abs().max())
        a = arrows.iloc[:, :2].to_numpy()
        scale = 0.8 * span / max(np.abs(a).max(), 1e-12)
        for name, (ax, ay) in zip(arrows.index, a * scale):
            fig.add_annotation(x=ax, y=ay, ax=0, ay=0, xref="x", yref="y", axref="x", ayref="y",
                               showarrow=True, arrowhead=2, arrowwidth=1.5, arrowcolor="#444", text="")
            fig.add_annotation(x=ax * 1.08, y=ay * 1.08, xref="x", yref="y", showarrow=False, text=str(name),
                               font=dict(size=11, color="#222"), bgcolor="rgba(255,255,255,0.7)")
    fig.update_layout(xaxis_title=labels[0], yaxis_title=labels[1])
    return _style(fig, title, 480)


def bar(df: pd.DataFrame, x: str, y: str, colour: str | None, title: str, orientation="h") -> go.Figure:
    fig = px.bar(df, x=x, y=y, color=colour, orientation=orientation,
                 color_discrete_map=colour_map(df[colour]) if colour else None,
                 category_orders={colour: natural_sorted(df[colour])} if colour else None)
    return _style(fig, title, max(380, 20 * len(df) + 150))


def network(nodes: pd.DataFrame, edges: pd.DataFrame, pos: dict, title: str, colour: str = "layer") -> go.Figure:
    """Edges blue (positive) / red (negative); nodes coloured by `colour` (layer or module), sized by degree."""
    fig = go.Figure()
    for sign, colr in [(1, "#3B6E8F"), (-1, "#B5546A")]:
        ex, ey = [], []
        for _, e in edges[np.sign(edges["weight"] if "weight" in edges else edges["rho"]) == sign].iterrows():
            if e["source"] not in pos or e["target"] not in pos:
                continue
            x0, y0 = pos[e["source"]]
            x1, y1 = pos[e["target"]]
            ex += [x0, x1, None]
            ey += [y0, y1, None]
        fig.add_trace(go.Scatter(x=ex, y=ey, mode="lines", line=dict(width=0.8, color=colr), opacity=0.6,
                                 hoverinfo="none", name="attraction (+)" if sign > 0 else "repulsion (−)"))
    cmap = colour_map(nodes[colour].astype(str), ordinal=False)
    for val in natural_sorted(nodes[colour].astype(str)):
        sub = nodes[nodes[colour].astype(str) == val]
        fig.add_trace(go.Scatter(x=[pos[n][0] for n in sub.index], y=[pos[n][1] for n in sub.index], mode="markers",
                                 marker=dict(size=7 + 2 * np.sqrt(sub["degree"].to_numpy()), color=cmap[val],
                                             line=dict(width=0.5, color="white")),
                                 text=sub["label"] if "label" in sub else sub.index, hoverinfo="text", name=str(val)))
    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False)
    return _style(fig, title, 650)
