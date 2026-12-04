"""Shared look and building blocks of the OmiWeave web app.

Visual idea: a lagoon sediment core. The project's layers are drawn as strata at the top of every
page (one band per layer, surface to depth), the palette comes from porewater, lagoon water, silt
and sulfur. Colours and fonts are defined once here; the Streamlit theme flags in `cli.web_app`
use the same values.
"""
from __future__ import annotations

import os
import html

import pandas as pd
import streamlit as st

_BRAND = os.path.join(os.path.dirname(os.path.abspath(__file__)), "static", "brand")
BRAND_MARK = os.path.join(_BRAND, "omiweave-mark.png")    # three layers woven by two threads
BRAND_LOGO = os.path.join(_BRAND, "omiweave-logo.png")

PAPER = "#F2F5F3"      # porewater: page background
PANEL = "#E4EAE6"      # slightly darker panels, sidebar
INK = "#17262B"        # text
LAGOON = "#1D6A6E"     # primary: links, active controls
SULFUR = "#C79A1E"     # highlight: the current selection only
SILT = "#7D7266"       # secondary text
RULE = "#CFD8D2"       # hairlines
STRATA = ["#B4CCC6", "#7FA6A2", "#4F8382", "#8E8272", "#6F6254", "#4E4238", "#342C26"]   # surface -> depth


def strata_colours(n: int) -> list[str]:
    """n colours running continuously from the surface to the deepest stratum."""
    if n <= 1:
        return STRATA[:1]
    out = []
    for i in range(n):
        x = i * (len(STRATA) - 1) / (n - 1)
        a, t = int(x), x - int(x)
        b = min(a + 1, len(STRATA) - 1)
        ca = [int(STRATA[a][j:j + 2], 16) for j in (1, 3, 5)]
        cb = [int(STRATA[b][j:j + 2], 16) for j in (1, 3, 5)]
        out.append("#" + "".join(f"{round(u + (v - u) * t):02X}" for u, v in zip(ca, cb)))
    return out

FONT_FACES = "".join(
    f"@font-face {{ font-family: '{fam}'; font-style: normal; font-weight: {w}; font-display: swap; "
    f"src: url('app/static/fonts/{file}') format('woff2'); }}\n"
    for fam, w, file in [("IBM Plex Sans", 400, "ibm-plex-sans-latin-400-normal.woff2"),
                         ("IBM Plex Sans", 500, "ibm-plex-sans-latin-500-normal.woff2"),
                         ("IBM Plex Sans", 600, "ibm-plex-sans-latin-600-normal.woff2"),
                         ("Spectral", 500, "spectral-latin-500-normal.woff2"),
                         ("Spectral", 600, "spectral-latin-600-normal.woff2")])

CSS = f"""
<style>
{FONT_FACES}
.stApp, .stApp p, .stApp li, .stApp label, .stApp input, .stApp textarea, .stApp button, .stApp td, .stApp th,
.stApp [data-testid="stMarkdownContainer"], .stApp [data-testid="stWidgetLabel"], .stApp [data-testid="stSidebarNav"] span {{
  font-family: 'IBM Plex Sans', 'DejaVu Sans', 'Segoe UI', system-ui, sans-serif;
}}
.stApp h1, .stApp h2, .stApp h3 {{ font-family: 'Spectral', Georgia, 'DejaVu Serif', serif !important; color: {INK};
  letter-spacing: -0.01em; }}
.stApp h1 {{ font-weight: 600; font-size: 2.15rem; line-height: 1.15; padding-bottom: 0.3rem; }}
.stApp h2 {{ font-weight: 500; font-size: 1.45rem; padding-top: 0.6rem; }}
.stApp h3 {{ font-weight: 500; font-size: 1.15rem; }}
.block-container {{ padding-top: 2.4rem; max-width: 1280px; }}
.stApp p, .stApp li {{ max-width: 78ch; }}
[data-testid="stSidebarNavSeparator"] {{ display: none; }}
.stMain [data-testid="stPageLink"] a {{ padding-left: 0; }}
.stMain [data-testid="stPageLink"] a p {{ color: {LAGOON}; font-weight: 500; text-decoration: underline;
  text-underline-offset: 3px; text-decoration-thickness: 1px; }}
.ox-log li {{ font-size: 0.86rem; color: {SILT}; margin: 0.1rem 0; }}
/* the core: one band per layer */
.ox-core {{ display: flex; flex-direction: column; border: 1px solid {RULE}; border-radius: 6px; overflow: hidden;
           margin: 0.2rem 0 1.4rem 0; }}
.ox-band {{ display: grid; grid-template-columns: 14rem 1fr auto; gap: 1rem; align-items: baseline;
           padding: 0.42rem 0.9rem; color: #fff; font-size: 0.86rem; }}
.ox-band.light {{ color: {INK}; }}
.ox-band b {{ font-weight: 600; }}
.ox-band .ox-meta {{ opacity: 0.85; }}
.ox-band .ox-n {{ font-variant-numeric: tabular-nums; opacity: 0.9; }}
.ox-band.active {{ box-shadow: inset 6px 0 0 {SULFUR}; }}
.ox-core.compact .ox-band {{ padding: 0.12rem 0.9rem; font-size: 0.78rem; }}
.ox-core.compact .ox-band.active {{ padding: 0.32rem 0.9rem; font-size: 0.86rem; }}
.ox-core-caption {{ color: {SILT}; font-size: 0.8rem; margin: -1rem 0 1.2rem 0; }}

/* result blocks */
.ox-summary {{ border-left: 3px solid {LAGOON}; padding: 0.2rem 0 0.2rem 0.9rem; margin: 0.4rem 0 0.8rem 0; }}
.ox-summary p {{ margin: 0.25rem 0; }}
.ox-caveats {{ border-left: 3px solid {SULFUR}; padding: 0.2rem 0 0.2rem 0.9rem; margin: 0.2rem 0 1rem 0;
              color: #5b4a17; font-size: 0.9rem; }}
.ox-caveats p {{ margin: 0.2rem 0; }}
.ox-skip {{ color: {SILT}; border: 1px dashed {RULE}; border-radius: 6px; padding: 0.7rem 0.9rem; }}
.ox-lede {{ color: {SILT}; font-size: 1.02rem; max-width: 70ch; margin-top: -0.4rem; }}
.ox-status-ok {{ color: {LAGOON}; font-weight: 500; }}
.ox-status-failed {{ color: #9b2f3f; font-weight: 600; }}
.ox-status-skipped {{ color: {SILT}; }}
[data-testid="stSidebar"] {{ background: {PANEL}; }}
/* home: one card per way in; the stripe is the stratum the data sit in */
.ox-path-stripe {{ height: 6px; border-radius: 3px; margin: 0.1rem 0 0.9rem 0; }}
.ox-path-need {{ color: {SILT}; font-size: 0.86rem; margin: 0.2rem 0 0.8rem 0; }}
.ox-open-now {{ border: 1px solid {RULE}; border-left: 4px solid {SULFUR}; border-radius: 6px; padding: 0.6rem 0.9rem;
               margin: 0 0 1.4rem 0; background: #fff; }}
.ox-settings-line {{ color: {SILT}; font-size: 0.82rem; margin: -0.3rem 0 0.4rem 0; }}
:focus-visible {{ outline: 2px solid {SULFUR} !important; outline-offset: 2px; }}
@media (max-width: 760px) {{ .ox-band {{ grid-template-columns: 1fr; gap: 0.1rem; }} }}
@media (prefers-reduced-motion: reduce) {{ * {{ transition: none !important; animation: none !important; }} }}
</style>
"""


def inject_css() -> None:
    st.markdown(CSS, unsafe_allow_html=True)


def _light(hex_colour: str) -> bool:
    r, g, b = (int(hex_colour[i:i + 2], 16) for i in (1, 3, 5))
    return 0.299 * r + 0.587 * g + 0.114 * b > 150


def _samples(mdata, lay: str) -> str:
    n, total = mdata.mod[lay].n_obs, mdata.n_obs
    return f"{n} samples" if n == total else f"{n} of {total} samples"


def core(mdata, active: str | None = None, compact: bool = False) -> None:
    """The project drawn as a sediment core: one band per layer, in the order of the project."""
    from omiweave.model import layer_info
    rows = []
    colours = strata_colours(len(mdata.mod))
    for i, lay in enumerate(mdata.mod):
        info = layer_info(mdata, lay)
        colour = colours[i]
        method = describe_layer(info)
        cls = "ox-band" + (" light" if _light(colour) else "") + (" active" if lay == active else "")
        rows.append(f'<div class="{cls}" style="background:{colour}"><span><b>{html.escape(lay)}</b></span>'
                    f'<span class="ox-meta">{html.escape(method)}</span>'
                    f'<span class="ox-n">{_samples(mdata, lay)} × {mdata.mod[lay].n_vars} features</span></div>')
    st.markdown(f'<div class="ox-core{" compact" if compact else ""}" role="list" aria-label="Layers of this project">'
                + "".join(rows) + "</div>",
                unsafe_allow_html=True)


def link(page: str, label: str) -> None:
    """Link to another page of the app (skipped when the page is not registered, e.g. in tests)."""
    target = st.session_state.get("_pages", {}).get(page)
    if target is not None:
        st.page_link(target, label=label)


_KEEP_PREFIXES = ("explore_", "ex_", "nw_", "in_", "res_", "pp_")
_NOT_SETTABLE = ("_b", "_go", "_btn", "__used", "__usef", "_add", "_load", "_write", "_auto", "_open_results",
                 "_remove", "_editor")


def keep_widget_state() -> None:
    """Keep the choices on the analysis pages when you go to another page and come back. Streamlit forgets the
    controls of a page that is not shown; writing their values back to the session keeps them, so the page returns
    as it was and shows the kept result instead of recomputing. Buttons, file pickers and editable tables cannot be
    restored this way and are skipped."""
    ss = st.session_state
    for k in list(ss.keys()):
        name = str(k)
        if name.startswith(_KEEP_PREFIXES) and not name.endswith(_NOT_SETTABLE) and "_up_" not in name:
            try:
                ss[k] = ss[k]
            except Exception:  # noqa: BLE001 - a widget type that refuses: leave it to Streamlit
                pass


def safely(run_page) -> None:
    """Run a page; anything unexpected becomes a short message with a way out, not a broken page (the app keeps
    working and nothing needs a browser refresh). Streamlit's own reruns and page switches pass through."""
    try:
        run_page()
    except Exception as exc:  # noqa: BLE001 - Streamlit's reruns/page switches are BaseException: not caught here
        import traceback
        st.error("**Something went wrong on this page.** Your project and your other pages are not affected.")
        st.markdown(f"What happened: `{type(exc).__name__}: {str(exc)[:300]}`")
        c1, c2 = st.columns(2)
        if c1.button("Start this page again", type="primary", key="safely_reset"):
            page_prefixes = ("ex_", "explore_", "nw_", "in_", "res_", "pp_", "wz_", "open_", "setup_")
            for k in [k for k in st.session_state if str(k).startswith(page_prefixes)]:
                st.session_state.pop(k, None)
            forget_results()
            st.rerun()
        with c2.expander("Details for a bug report"):
            st.code(traceback.format_exc()[-3000:], language=None)


def go(page: str) -> None:
    """Switch to another page of the app (no-op when pages are not registered, e.g. in tests)."""
    target = st.session_state.get("_pages", {}).get(page)
    if target is not None:
        st.switch_page(target)


KIND_WORDS = {"counts": "read counts", "estimated_counts": "estimated read counts", "relative": "relative abundance",
              "intensity": "intensities (MS)", "spectral_counts": "spectral counts", "coverage": "coverage",
              "presence": "presence/absence"}


ANALYSIS_NAMES = {"composition": "Composition", "alpha": "Alpha diversity", "beta": "Beta diversity",
                  "differential": "Differential abundance", "lefse": "Biomarkers (LEfSe-style)", "core": "Core members",
                  "environment": "Environment", "reference": "Distance to a reference", "network": "Network",
                  "concordance": "Do the layers agree (concordance)", "method_comparison": "Method comparison",
                  "taxon_evidence": "Taxon evidence across layers", "activity": "Activity (RNA/DNA/protein)",
                  "mfa": "Joint ordination (MFA)", "mofa": "Joint factors (MOFA)"}


def analysis_name(key: str) -> str:
    return ANALYSIS_NAMES.get(key, key.replace("_", " ").capitalize())


def describe_layer(info: dict) -> str:
    """A layer in plain words, e.g. '16S amplicons (ONT)', 'Metatranscriptome functions (Illumina)'."""
    assay, ft = info.get("assay", ""), info.get("feature_type", "")
    what = {
        "amplicon": f"{info.get('marker') or 'Marker gene'} amplicons",
        "metagenome": "Metagenome " + {"taxon": "taxa", "function": "functions", "gene": "genes"}.get(ft, ft or "profile"),
        "mag": "MAG " + ("functions" if ft == "function" else "abundance"),
        "metatranscriptome": "Metatranscriptome " + {"function": "functions", "gene": "genes"}.get(ft, ft or "profile"),
        "metaproteome": "Metaproteome " + {"function": "functions", "protein": "proteins"}.get(ft, ft or "profile"),
        "metabolome": "Metabolites",
    }.get(assay, (assay or info.get("omic", "layer")).capitalize())
    plat = info.get("platform")
    return what + (f" ({plat})" if plat and plat not in {"other", "none"} else "")


def title(text: str, lede: str | None = None) -> None:
    st.markdown(f"# {text}")
    if lede:
        st.markdown(f'<p class="ox-lede">{html.escape(lede)}</p>', unsafe_allow_html=True)


def _paragraphs(items: list[str]) -> str:
    return "".join(f"<p>{html.escape(str(x))}</p>" for x in items)


def show_text(summary: list[str], caveats: list[str]) -> None:
    if summary:
        st.markdown(f'<div class="ox-summary">{_paragraphs(summary)}</div>', unsafe_allow_html=True)
    if caveats:
        with st.expander(f"What this result does not show ({len(caveats)})", expanded=False):
            st.markdown(f'<div class="ox-caveats">{_paragraphs(caveats)}</div>', unsafe_allow_html=True)


def how_to_read(analysis: str) -> None:
    """The guide's note for this analysis (omiweave.guide.ANALYSIS_HELP), folded."""
    from omiweave.guide import ANALYSIS_HELP, analysis_help_md
    if analysis in ANALYSIS_HELP:
        with st.expander("How to read this"):
            st.markdown(analysis_help_md(analysis))


def style_figure(fig):
    fig.update_layout(paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
                      font=dict(family="IBM Plex Sans, Segoe UI, sans-serif", color=INK))
    return fig


_MAX_KEPT = 24          # results kept per session (oldest dropped first)


def forget_results() -> None:
    st.session_state.pop("_results", None)
    for k in [k for k in st.session_state if str(k).startswith("_last_")]:
        st.session_state.pop(k, None)


def show(make, key: str = "", params=None, run: bool = True) -> None:
    """Run an analysis (zero-argument callable) and display its Result: summary, figures, caveats (folded), tables
    with downloads. Analyses that do not apply say why.
    The result is kept for this session under (key, params): clicking a figure tab, a download or anything else
    shows it again without recomputing, and results behind a button stay on the page. `params` must hold every
    setting the result depends on. `run=False` (a button not pressed) shows a kept result only."""
    from omiweave.analysis import Skip
    store = st.session_state.setdefault("_results", {})
    ck = f"{key}|{params!r}"
    last = st.session_state.get(f"_last_{key}")
    if ck not in store:
        if not run:
            if last and last in store:
                st.caption("The settings changed since the last result: compute again to update it.")
            return
        try:
            with st.spinner("Computing…"):
                store[ck] = make()
        except Skip as why:
            store[ck] = Skip(str(why))
        except Exception as exc:  # noqa: BLE001 - errors are shown, not kept, so a retry recomputes
            st.error(f"This analysis stopped with an error: {type(exc).__name__}: {exc}")
            return
        while len(store) > _MAX_KEPT:
            store.pop(next(iter(store)))
    st.session_state[f"_last_{key}"] = ck
    res = store[ck]
    if isinstance(res, Skip):
        st.markdown(f'<div class="ox-skip">Not applicable here: {html.escape(str(res))}</div>', unsafe_allow_html=True)
        return
    show_text(res.summary, res.caveats)
    how_to_read(res.name)
    figures(res.figures, f"{key}{res.name}")
    downloads(res.tables, f"{key}{res.name}")


FIGURE_NAMES = {"network": "All edges", "network_attraction": "Attraction", "network_repulsion": "Repulsion",
                "zi_pi": "Node roles", "module_environment": "Modules and environment", "stacked_bar": "By sample",
                "group_heatmap": "By group", "envfit_pcoa": "Ordination with fitted variables", "dbrda": "db-RDA",
                "feature_env_heatmap": "Taxa and environment", "alpha_by_group": "By group",
                "alpha_env_heatmap": "Against environment", "score_by_group": "By group", "score_vs_env": "Against environment"}
FIRST = ["network_attraction", "network_repulsion", "network"]


def _fig_label(name: str) -> str:
    if name in FIGURE_NAMES:
        return FIGURE_NAMES[name]
    return name.replace("_", " ").replace("pcoa", "PCoA").replace("nmds", "NMDS").capitalize()


def figures(figs: dict, key: str) -> None:
    """One figure: shown directly. Several: one tab each (attraction/repulsion first for networks)."""
    names = sorted(figs, key=lambda n: (FIRST.index(n) if n in FIRST else len(FIRST), list(figs).index(n)))
    if not names:
        return
    if len(names) == 1:
        st.plotly_chart(style_figure(figs[names[0]]), width="stretch", key=f"{key}_{names[0]}")
        return
    for tab, n in zip(st.tabs([_fig_label(n) for n in names]), names):
        with tab:
            st.plotly_chart(style_figure(figs[n]), width="stretch", key=f"{key}_{n}")


def downloads(tables: dict, key: str) -> None:
    graph = {k: v for k, v in tables.items() if k.startswith("graphml")}
    data = {k: v for k, v in tables.items() if not k.startswith("graphml")}
    if graph:
        cols = st.columns(len(graph))
        for c, (k, v) in zip(cols, graph.items()):
            fname = "network" + k[len("graphml"):] + ".graphml"
            c.download_button(f"Download {fname}", v.iloc[0, 0], file_name=fname, key=f"g_{key}_{k}")
    if data:
        with st.expander(f"Tables ({len(data)})"):
            pick = st.selectbox("Table", list(data), key=f"t_{key}")
            t = data[pick]
            st.caption(f"{t.shape[0]} rows × {t.shape[1]} columns")
            st.dataframe(t, width="stretch", height=min(420, 38 + 35 * len(t)))
            st.download_button(f"Download {pick}.tsv", t.to_csv(sep="\t"), file_name=f"{pick}.tsv", key=f"d_{key}_{pick}")


def status_counts(index: list[dict]) -> dict:
    s = pd.Series([e.get("status") for e in index])
    return {k: int((s == k).sum()) for k in ["ok", "skipped", "failed"]}


# --------------------------------------------------------------------------- path picker
_UP = "⬆ Parent folder"
_MAX_ENTRIES = 500


def _start_dir(value: str | None) -> str:
    """The folder to open the browser in: the typed path (or its nearest existing parent), else home."""
    p = os.path.abspath(os.path.expanduser(value.strip())) if value and value.strip() else os.path.expanduser("~")
    while p and not os.path.isdir(p):
        parent = os.path.dirname(p)
        if parent == p:
            return os.path.expanduser("~")
        p = parent
    return p


def _listing(folder: str, exts: tuple) -> tuple[list[str], list[str], str]:
    try:
        names = sorted(os.listdir(folder), key=str.lower)
    except OSError as e:
        return [], [], f"Cannot open this folder: {e.strerror}"
    dirs = [n for n in names if not n.startswith(".") and os.path.isdir(os.path.join(folder, n))]
    files = [n for n in names if not n.startswith(".") and os.path.isfile(os.path.join(folder, n))
             and (not exts or n.lower().endswith(exts))]
    note = ""
    if len(dirs) > _MAX_ENTRIES or len(files) > _MAX_ENTRIES:
        note = f"Showing the first {_MAX_ENTRIES} entries; type the path to go further."
    return dirs[:_MAX_ENTRIES], files[:_MAX_ENTRIES], note


def _browse_go(key: str, cwd: str) -> None:
    pick = st.session_state.get(f"{key}__nav")
    if pick:
        st.session_state[f"{key}__cwd"] = os.path.dirname(cwd) if pick == _UP else os.path.join(cwd, pick.rstrip("/"))
    st.session_state[f"{key}__nav"] = None


def _browse_use(key: str, path: str) -> None:
    st.session_state[key] = path
    st.session_state[f"{key}__open"] = False


def _browse_toggle(key: str) -> None:
    opening = not st.session_state.get(f"{key}__open", False)
    st.session_state[f"{key}__open"] = opening
    if opening:
        st.session_state[f"{key}__cwd"] = _start_dir(st.session_state.get(key))


def path_input(label: str, key: str, kind: str = "dir", exts: tuple = (), default: str = "",
               placeholder: str = "", help: str | None = None) -> str:
    """A path on the computer running OmiWeave: typed, or chosen with Browse (a folder browser in the page;
    the browser cannot open a dialog on that computer). kind 'dir' picks a folder, 'file' a file with one of
    `exts`. Returns the text as typed or chosen (stripped)."""
    if key not in st.session_state:
        st.session_state[key] = default
    c1, c2 = st.columns([6, 1], vertical_alignment="bottom")
    value = c1.text_input(label, key=key, placeholder=placeholder, help=help)
    c2.button("Close" if st.session_state.get(f"{key}__open") else "Browse", key=f"{key}__btn",
              on_click=_browse_toggle, args=(key,), width="stretch")
    if st.session_state.get(f"{key}__open"):
        with st.container(border=True):
            cwd = st.session_state.get(f"{key}__cwd") or _start_dir(value)
            dirs, files, note = _listing(cwd, tuple(e.lower() for e in exts))
            st.caption(cwd)
            if note:
                st.caption(note)
            opts = ([_UP] if os.path.dirname(cwd) != cwd else []) + [d + "/" for d in dirs]
            st.selectbox("Open a folder", opts, index=None, placeholder=f"{len(dirs)} folders here — choose one to open",
                         key=f"{key}__nav", on_change=_browse_go, args=(key, cwd))
            if kind == "file":
                f = st.selectbox("File", files, index=None, key=f"{key}__file",
                                 placeholder=f"{len(files)} matching files here" if files else "No matching files here")
                st.button("Use this file", type="primary", disabled=not f, key=f"{key}__usef",
                          on_click=_browse_use, args=(key, os.path.join(cwd, f) if f else ""))
            else:
                st.button("Use this folder", type="primary", key=f"{key}__used", on_click=_browse_use, args=(key, cwd))
    return (value or "").strip()
