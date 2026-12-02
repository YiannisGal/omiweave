"""Pages of the OmiWeave web app. Each page reads the open project from st.session_state
and calls the same analysis functions as the pipeline (no analysis logic here)."""
from __future__ import annotations

import json
import os
import tempfile

import pandas as pd
import streamlit as st

from omiweave.analysis import composition as comp
from omiweave.analysis import diversity, environment, integration
from omiweave.analysis import network as netw
from omiweave.model import layer_info, load_project, sample_table, settings
from omiweave.taxonomy import RANKS

from . import ui

S = st.session_state


# ------------------------------------------------------------------ project state
def project():
    return S.get("mdata")


def open_project(mdata, label: str, results_dir: str | None = None) -> None:
    S["mdata"] = mdata
    S["label"] = label
    S["results_dir"] = results_dir
    for k in ["group", "env", "rank"]:
        S.pop(k, None)


@st.cache_resource(show_spinner="Building the demo project…")
def _demo(which: str = "sediment"):
    from omiweave.config import load_config
    from omiweave.demo import write_demo
    from omiweave.model import build_project
    d = tempfile.mkdtemp(prefix=f"omiweave_demo_{which}_")
    return build_project(load_config(write_demo(d, which)))


@st.cache_resource(show_spinner="Reading the project file…")
def _load(path: str, mtime: float):
    return load_project(path)


def _find_project(folder: str) -> tuple[str | None, str | None]:
    """A folder written by `omiweave run`: project.h5mu and results_index.json."""
    folder = os.path.expanduser(folder.strip())
    h5 = os.path.join(folder, "project.h5mu")
    idx = os.path.join(folder, "results_index.json")
    return (h5 if os.path.exists(h5) else None), (folder if os.path.exists(idx) else None)


def open_from_env() -> None:
    """`omiweave app <folder>` passes the folder in OMIWEAVE_OPEN; open it once per session."""
    path = os.environ.get("OMIWEAVE_OPEN")
    if not path or S.get("_env_opened") or project() is not None:
        return
    S["_env_opened"] = True
    if path.endswith(".h5mu") and os.path.exists(path):
        open_project(_load(path, os.path.getmtime(path)), os.path.basename(path), None)
        return
    h5, res = _find_project(path)
    if h5:
        open_project(_load(h5, os.path.getmtime(h5)), path, res)


# ------------------------------------------------------------------------ sidebar
def sidebar_settings() -> None:
    m = project()
    if m is None:
        return
    meta = sample_table(m)
    cfg = settings(m)
    cats = [c for c in meta.columns if not pd.api.types.is_numeric_dtype(meta[c])]
    nums = [c for c in meta.columns if pd.api.types.is_numeric_dtype(meta[c])]
    st.sidebar.markdown(f"**{cfg['project']}**")
    st.sidebar.caption("Settings for analyses you compute on the Explore, Networks and Integration pages. "
                       "The Results page shows what the project run computed, with the project's own settings.")
    first = cfg["groups"][0] if cfg["groups"] and cfg["groups"][0] in cats else None
    g = st.sidebar.selectbox("Compare groups by", ["no grouping"] + cats,
                             index=1 + cats.index(first) if first else 0, key="group_sel")
    S["group"] = None if g == "no grouping" else g
    S["env"] = st.sidebar.multiselect("Environmental variables", nums,
                                      default=[e for e in cfg["environment"] if e in nums] or nums[:8], key="env_sel")
    r = cfg["analysis"].get("rank", "genus")
    S["rank"] = st.sidebar.selectbox("Taxonomic rank", RANKS + ["feature"], index=(RANKS + ["feature"]).index(r)
                                     if r in RANKS else RANKS.index("genus"), key="rank_sel")
    p_opts = [99, 199, 499, 999, 1999]
    p_def = int(cfg["analysis"].get("permutations", 199))
    S["perm"] = st.sidebar.select_slider("Permutations", p_opts, value=p_def if p_def in p_opts else 199, key="perm_sel")
    none = "none (samples independent)"
    st_default = cfg["analysis"].get("strata")
    opts = [none] + cats
    pick = st.sidebar.selectbox("Repeated samples per", opts, index=opts.index(st_default) if st_default in opts else 0,
                                key="strata_sel", help="Column naming the subject, site, core or plot when several "
                                                       "samples come from one. Tests then use these units as replicates.")
    S["strata"] = None if pick == none else pick


def rank_for(layer: str) -> str | None:
    m = project()
    r = S.get("rank", "genus")
    return (None if r == "feature" else r) if layer_info(m, layer).get("feature_type") in {"taxon", "genome"} else None


def _need_project() -> bool:
    if project() is None:
        ui.title("No project open", "Open a project first: a folder written by omiweave run, a project file, a "
                                    "configuration, or the demo.")
        ui.link("open", "Open a project")
        return False
    return True


# ----------------------------------------------------------------------- open page
def page_open() -> None:
    ui.title("Open a project",
             "OmiWeave reads the outputs of your upstream pipelines (amplicons, read profiles, MAGs, isolates, "
             "metatranscriptomes, metaproteomes, environmental data) into one project. Open one that is already "
             "built, build one from a configuration file, or try the demo.")
    st.markdown("Starting with your own data? Use **New project**: it walks you through adding your files. "
                "First time here? Open a demo, or read the guide.")
    c1, c2, _ = st.columns([1, 1, 3])
    with c1:
        ui.link("new", "New project")
    with c2:
        ui.link("guide", "Guide")
    how = st.segmented_control("Source", ["Demo data", "Results folder", "Configuration file", "Upload a project file"],
                               default="Demo data", key="open_how")
    if how == "Results folder":
        st.markdown("The folder written by `omiweave run`. It contains `project.h5mu` and the precomputed results, "
                    "which the Results page shows without recomputing.")
        folder = ui.path_input("Folder on the computer running OmiWeave", "open_folder",
                               placeholder="e.g. ~/projects/my_core/results")
        if st.button("Open folder", type="primary"):
            h5, res = _find_project(folder) if folder.strip() else (None, None)
            if not folder.strip():
                st.error("Type the path of a results folder first.")
            elif not h5:
                st.error(f"No project.h5mu in {folder}. Point to the output folder of omiweave run "
                         f"(or use 'Configuration file' to build the project).")
            else:
                open_project(_load(h5, os.path.getmtime(h5)), os.path.basename(os.path.dirname(h5.rstrip("/"))) or h5, res)
                st.success(f"Opened {h5}" + ("" if res else " (no precomputed results in this folder)"))
    elif how == "Configuration file":
        st.markdown("A project YAML (see docs/configuration.md). The project is built here; run "
                    "`omiweave run <yaml>` on the command line to also precompute every analysis.")
        path = ui.path_input("Path to the configuration file", "open_config", "file", (".yaml", ".yml"),
                             placeholder="e.g. ~/projects/my_core/omiweave.yaml")
        if st.button("Build project", type="primary") and path.strip():
            from omiweave.config import load_config, validate_config
            from omiweave.model import build_project
            try:
                cfg = load_config(os.path.expanduser(path.strip()))
                errors, warnings = validate_config(cfg)
                if errors:
                    st.error("The configuration has errors:\n\n" + "\n".join(f"- {e}" for e in errors))
                else:
                    with st.spinner("Reading the layers…"):
                        m = build_project(cfg)
                    open_project(m, cfg.project)
                    st.success(f"Built {cfg.project}: {len(m.mod)} layers, {m.n_obs} samples.")
                    for w in warnings:
                        st.warning(w)
            except Exception as exc:  # noqa: BLE001
                st.error(f"Could not build the project: {type(exc).__name__}: {exc}")
    elif how == "Upload a project file":
        up = st.file_uploader("project.h5mu written by omiweave build or omiweave run", type=["h5mu"])
        if up:
            p = os.path.join(tempfile.mkdtemp(), "project.h5mu")
            with open(p, "wb") as fh:
                fh.write(up.getbuffer())
            open_project(load_project(p), up.name)
            st.success(f"Opened {up.name}.")
    else:
        from omiweave.demo import DEMOS
        st.markdown("Made-up data in the native formats of the upstream tools, with known effects built in, so you can "
                    "see what results look like before using your own.")
        which = st.radio("Demo", list(DEMOS), format_func=lambda k: DEMOS[k][0], key="demo_which")
        if st.button("Open the demo", type="primary"):
            open_project(_demo(which), f"Demo: {which}")
            st.success("Demo opened.")
    if project() is not None:
        st.divider()
        st.markdown(f"Open now: **{S.get('label')}**")
        ui.core(project())
        ui.link("overview", "Go to the overview")


# ------------------------------------------------------------------- overview page
def page_overview() -> None:
    if not _need_project():
        return
    m = project()
    cfg = settings(m)
    meta = sample_table(m)
    ui.title(cfg["project"], f"{m.n_obs} samples in {len(m.mod)} layers. Groups: {', '.join(cfg['groups']) or 'none'}. "
                             f"Environmental variables: {len(cfg['environment'])}.")
    ui.core(m)
    st.markdown('<p class="ox-core-caption">Each band is one layer: one table of one omic from one method.</p>',
                unsafe_allow_html=True)
    res_dir = S.get("results_dir")
    if res_dir:
        idx = json.load(open(os.path.join(res_dir, "results_index.json"), encoding="utf-8"))
        c = ui.status_counts(idx)
        failed = f", and **{c['failed']} failed**" if c["failed"] else ", none failed"
        st.markdown(f"The pipeline computed **{c['ok']} analyses** for this project; {c['skipped']} did not apply to its "
                    f"data{failed}.")
        ui.link("results", "Read the results")
    st.markdown("## Layers")
    keep = ["omic", "assay", "feature_type", "platform", "read_type", "kind", "marker", "target", "format", "source"]
    rows = [dict(layer=n, samples=m.mod[n].n_obs, features=m.mod[n].n_vars,
                 **{k: layer_info(m, n).get(k, "") for k in keep}) for n in m.mod]
    st.dataframe(pd.DataFrame(rows).set_index("layer"), width="stretch")
    left, right = st.columns(2)
    with left:
        with st.expander("Notes from reading each layer"):
            for n in m.mod:
                for note in list(layer_info(m, n).get("notes", [])):
                    st.markdown(f"- **{n}**: {note}")
    with right:
        st.markdown("### Build log")
        log = list(m.uns.get("omiweave", {}).get("build_log", []))
        import html as _h
        st.markdown('<ul class="ox-log">' + "".join(f"<li>{_h.escape(str(x))}</li>" for x in log[:60]) + "</ul>"
                    if log else "No messages.", unsafe_allow_html=True)
    st.markdown("## Samples")
    st.dataframe(meta, width="stretch", height=360)
    st.download_button("Download the sample table", meta.to_csv(sep="\t"), file_name="samples.tsv")


# -------------------------------------------------------------------- results page
def _entry_layer(e: dict) -> str:
    p = e.get("params", {})
    return p.get("layer") or (p.get("layers")[0] if e["section"] == "layers" and p.get("layers") else "integration")


def page_results() -> None:
    if not _need_project():
        return
    res_dir = S.get("results_dir")
    ui.title("Results", "Everything omiweave run computed for this project, as it was computed. Nothing is recalculated here.")
    if not res_dir:
        st.markdown('<div class="ox-skip">This project was opened without a results folder. Run '
                    '<code>omiweave run omiweave.yaml -o results</code> and open the results folder, or compute single '
                    'analyses on the Explore, Networks and Integration pages.</div>', unsafe_allow_html=True)
        return
    idx = json.load(open(os.path.join(res_dir, "results_index.json"), encoding="utf-8"))
    for e in idx:
        e["_layer"] = _entry_layer(e)
    where = ["integration"] + [x for x in project().mod if any(e["_layer"] == x for e in idx)]
    c1, c2 = st.columns([2, 3])
    lay = c1.selectbox("Layer", [w for w in where if w != "integration"] + ["integration"], key="res_layer")
    ui.core(project(), active=lay if lay != "integration" else None, compact=True)
    entries = [e for e in idx if e["_layer"] == lay and e["status"] != "skipped"]
    skipped = [e for e in idx if e["_layer"] == lay and e["status"] == "skipped"]
    if not entries:
        st.markdown('<div class="ox-skip">No analysis produced results for this layer.</div>', unsafe_allow_html=True)
    else:
        labels = [f"{e['analysis']}" + (f" · {e['tag'].replace(lay + '_', '')}" if e.get("tag") and e["tag"] != lay else "")
                  for e in entries]
        pick = c2.selectbox("Analysis", range(len(entries)), format_func=lambda i: labels[i]
                            + ("  (failed)" if entries[i]["status"] == "failed" else ""), key="res_pick")
        e = entries[pick]
        st.markdown(f"## {e.get('title', e['analysis'])}")
        if e["status"] == "failed":
            st.error(f"This analysis stopped with an error: {e.get('error')}")
        ui.show_text(e.get("summary", []), e.get("caveats", []))
        ui.how_to_read(e["analysis"])
        import plotly.io as pio
        figs = {}
        for fp in e.get("figures", []):
            try:
                figs[os.path.splitext(os.path.basename(fp))[0]] = pio.from_json(open(os.path.join(res_dir, fp), encoding="utf-8").read())
            except Exception as exc:  # noqa: BLE001
                st.caption(f"Figure {fp} could not be read: {exc}")
        ui.figures(figs, f"rf_{lay}_{pick}")
        tables = {}
        for tp in e.get("tables", []):
            full = os.path.join(res_dir, tp)
            name = os.path.splitext(os.path.basename(tp))[0]
            if tp.endswith(".graphml"):
                tables["graphml" + name[len("network"):]] = pd.DataFrame({"g": [open(full, encoding="utf-8").read()]})
            elif os.path.exists(full):
                tables[name] = pd.read_csv(full, sep="\t", index_col=0)
        ui.downloads(tables, f"res_{pick}_{lay}")
    if skipped:
        with st.expander(f"Not applicable to this layer ({len(skipped)})"):
            st.dataframe(pd.DataFrame([{"analysis": e["analysis"], "variant": e.get("tag", ""), "reason": e.get("error", "")}
                                       for e in skipped]), width="stretch", hide_index=True)


# -------------------------------------------------------------------- explore page
ANALYSES = ["Composition", "Alpha diversity", "Beta diversity", "Differential abundance", "Core", "Biomarkers",
            "Environment", "Distance to a reference"]


def page_explore() -> None:
    if not _need_project():
        return
    m = project()
    layers = list(m.mod)
    ui.title("Explore a layer", "Compute any single-layer analysis with your own settings. The settings in the sidebar "
                                "(groups, environment, rank, permutations) apply to every analysis.")
    lay = st.pills("Layer", layers, default=S.get("explore_layer", layers[0]), key="explore_layer_pill") or layers[0]
    S["explore_layer"] = lay
    ui.core(m, active=lay, compact=True)
    what = st.segmented_control("Analysis", ANALYSES, default="Composition", key="explore_what") or "Composition"
    group, env, perm, r = S.get("group"), S.get("env", []), S.get("perm", 199), rank_for(lay)
    k = f"ex_{lay}_{what}_"
    if what == "Composition":
        top = st.slider("Taxa or features shown", 5, 30, 15, key=k + "top")
        ui.show(lambda: comp.composition(m, lay, r, top, group), k)
    elif what == "Alpha diversity":
        ui.show(lambda: diversity.alpha(m, lay, group, env, strata=S.get("strata")), k)
    elif what == "Beta diversity":
        mets = st.multiselect("Distances", ["braycurtis", "jaccard", "aitchison", "weighted_unifrac", "unweighted_unifrac"],
                              default=["braycurtis", "aitchison"], key=k + "m")
        if st.button("Compute beta diversity", type="primary", key=k + "b"):
            ui.show(lambda: diversity.beta(m, lay, mets, group, perm, strata=S.get("strata")), k)
    elif what == "Differential abundance":
        if not group:
            st.markdown('<div class="ox-skip">Choose groups to compare in the sidebar.</div>', unsafe_allow_html=True)
            return
        c1, c2 = st.columns(2)
        method = c1.segmented_control("Test", ["clr", "kruskal", "ancombc"], default="clr", key=k + "me") or "clr"
        prev = c2.slider("Present in at least this share of samples", 0.0, 1.0, 0.1, key=k + "p")
        ui.show(lambda: comp.differential(m, lay, group, r, method, prev, strata=S.get("strata"), permutations=S["perm"]), k)
    elif what == "Core":
        c1, c2 = st.columns(2)
        pv = c1.slider("Present in at least this share of samples", 0.1, 1.0, 0.8, key=k + "pv")
        ab = c2.number_input("Minimum relative abundance", 0.0, 0.1, 0.001, format="%.4f", key=k + "ab")
        ui.show(lambda: comp.core(m, lay, group, r, pv, ab), k)
    elif what == "Biomarkers":
        if not group:
            st.markdown('<div class="ox-skip">Choose groups to compare in the sidebar.</div>', unsafe_allow_html=True)
            return
        lda = st.slider("Minimum LDA score", 1.0, 4.0, 2.0, 0.5, key=k + "l")
        ui.show(lambda: comp.lefse(m, lay, group, r, lda, strata=S.get("strata")), k)
    elif what == "Environment":
        unit = st.selectbox("Replicates of one environmental measurement", ["detect automatically", "every sample independent"]
                            + list(sample_table(m).columns), key=k + "u")
        unit = {"detect automatically": "auto", "every sample independent": "samples"}.get(unit, unit)
        if st.button("Compute", type="primary", key=k + "b"):
            ui.show(lambda: environment.environment(m, lay, env, r, permutations=perm, group=group, unit=unit), k)
    else:
        meta = sample_table(m)
        c1, c2, c3 = st.columns(3)
        col = c1.selectbox("Reference defined by", list(meta.columns), key=k + "c")
        vals = c2.multiselect("Reference value(s)", sorted(meta[col].dropna().astype(str).unique()), key=k + "v")
        subj = c3.selectbox("Subject or site (optional)", ["none"] + list(meta.columns), key=k + "sj")
        if vals and st.button("Score samples", type="primary", key=k + "b"):
            ref = {col: vals, "name": f"{col} = {', '.join(vals)}"}
            if subj != "none":
                ref["subject"] = subj
            ui.show(lambda: diversity.reference_distance(m, lay, ref, r, group=group, env=env), k)


# ----------------------------------------------------------------------- guide page
def page_guide() -> None:
    from omiweave.guide import render, sections
    ui.title("Guide", "Everything you need to go from your pipeline outputs to read results, without programming.")
    secs = sections(render())
    heads = [h for h, _ in secs]
    pick = st.pills("Sections", heads, default=heads[0], key="guide_sec", label_visibility="collapsed")
    pick = pick or heads[0]
    st.markdown(f"## {pick}")
    st.markdown(dict(secs)[pick])
    i = heads.index(pick)
    if i + 1 < len(heads):
        st.button(f"Next: {heads[i + 1]}", on_click=lambda: S.__setitem__("guide_sec", heads[i + 1]), key="guide_next")
    if pick.startswith("Step by step: your own"):
        ui.link("new", "Start a new project")
    if pick.startswith("Step by step: try"):
        ui.link("open", "Open a demo")


# ------------------------------------------------------------------- networks page
def page_networks() -> None:
    if not _need_project():
        return
    m = project()
    layers = list(m.mod)
    meta = sample_table(m)
    ui.title("Networks", "Co-occurrence (attraction) and co-exclusion (repulsion) networks within one layer, or between "
                         "layers. Conditioning removes the shared response to a gradient, so the remaining edges are not "
                         "just two taxa following depth, site or time.")
    sel = st.multiselect("Layers (one: within-layer network; several: edges between layers only)", layers,
                         default=layers[:1], key="nw_layers")
    ui.core(m, active=sel[0] if len(sel) == 1 else None, compact=True)
    c1, c2, c3 = st.columns([2, 1, 1])
    method = c1.segmented_control("Method", list(netw.METHODS), default="spearman", key="nw_m",
                                  help="spearman / pearson: correlation of CLR values. proportionality: rho_p. "
                                       "glasso: direct associations (graphical lasso with stability selection).") or "spearman"
    topf = c2.slider("Most abundant features per layer", 10, 200, 50, key="nw_top")
    thr = c3.slider("Minimum |r|", 0.3, 0.95, 0.6, key="nw_r")
    c4, c5 = st.columns(2)
    cond = c4.multiselect("Condition on", list(meta.columns), default=[], key="nw_cond",
                          help="Numeric variables: their linear trend is removed. Categories (zone, site, treatment): "
                               "group means are removed.")
    rob = c5.multiselect("Check robustness against (stricter conditioning)", list(meta.columns), default=[], key="nw_rob",
                         help="For example the replicate unit (site, plot, subject). Edges found again are marked robust.")
    if st.button("Build network", type="primary", disabled=not sel, key="nw_go"):
        S["nw_last"] = dict(layers=sel, method=method, condition_on=cond, robustness_on=rob or None, top_features=topf,
                            min_abs_r=thr)
    if S.get("nw_last"):
        kw = S["nw_last"]
        r = S.get("rank", "genus")
        ui.show(lambda: netw.network(m, kw["layers"], method=kw["method"], condition_on=kw["condition_on"],
                                     robustness_on=kw["robustness_on"], top_features=kw["top_features"],
                                     min_abs_r=kw["min_abs_r"], rank=None if r == "feature" else r,
                                     env=S.get("env", []), seed=42), "nw_")


# ---------------------------------------------------------------- integration page
def page_integration() -> None:
    if not _need_project():
        return
    m = project()
    layers = list(m.mod)
    r = S.get("rank", "genus")
    r_tax = r if r != "feature" else "genus"
    ui.title("Integration", "How the layers relate: whether they order the samples alike, how two methods see the same "
                            "community, which taxa every layer supports, and joint factors across layers.")
    ui.core(m, compact=True)
    what = st.segmented_control("Analysis", ["Concordance", "Method comparison", "Taxon evidence",
                                             "Activity (RNA/DNA/protein)", "MFA", "MOFA"],
                                default="Concordance", key="in_what") or "Concordance"
    perm = S.get("perm", 199)
    if what == "Concordance":
        sel = st.multiselect("Layers", layers, default=layers, key="in_c")
        if st.button("Compare layers", type="primary"):
            ui.show(lambda: integration.concordance(m, sel, perm), "in_c")
    elif what == "Method comparison":
        c1, c2 = st.columns(2)
        a = c1.selectbox("First layer", layers, key="in_a")
        b = c2.selectbox("Second layer", layers, index=min(1, len(layers) - 1), key="in_b")
        ui.show(lambda: integration.method_comparison(m, a, b, r_tax), "in_m")
    elif what == "Taxon evidence":
        ui.show(lambda: integration.taxon_evidence(m, r_tax), "in_t")
    elif what.startswith("Activity"):
        ui.show(lambda: integration.activity(m), "in_act")
    elif what == "MFA":
        sel = st.multiselect("Layers", layers, default=layers, key="in_mfa")
        if st.button("Compute MFA", type="primary"):
            ui.show(lambda: integration.mfa(m, sel, 5, None if r == "feature" else r, S.get("group")), "in_mfa")
    else:
        sel = st.multiselect("Layers", layers, default=layers, key="in_mofa")
        k = st.slider("Factors", 2, 15, 5, key="in_k")
        if st.button("Compute MOFA", type="primary"):
            ui.show(lambda: integration.mofa(m, sel, k, None if r == "feature" else r), "in_mofa")
