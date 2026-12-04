"""New-project wizard: plug your own files into OmiWeave from the browser, step by step.

The logic (format detection, layer checks, configuration, run) lives in omiweave.wizard and
omiweave.catalog; this page only collects the user's choices.
"""
from __future__ import annotations

import glob
import os
import re

import pandas as pd
import streamlit as st

from omiweave import wizard as wz
from omiweave.catalog import DATA_TYPES, detect, suggest_name

from . import ui

S = st.session_state
STEPS = ["1 Project", "2 Samples", "3 Layers", "4 Settings", "5 Run"]
UPLOAD_LIMIT_NOTE = ("Uploads are copied into the project folder. For large files (over a few hundred MB) type the "
                     "path on the computer running OmiWeave instead.")


def _w() -> dict:
    if "wz" not in S:
        S["wz"] = {"step": 0, "name": "", "folder": "", "samples": None, "id_col": None, "groups": [],
                   "env": [], "strata": None, "layers": {}, "analysis": {}}
    return S["wz"]


def _slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text.strip()).strip("_") or "my_project"


def _go(step: int) -> None:
    _w()["step"] = step


def _nav(back: bool = True, next_ok: bool = True, next_label: str = "Next") -> None:
    w = _w()
    left, right, _ = st.columns([1, 1, 4])
    if back and w["step"] > 0:
        left.button("Back", on_click=_go, args=(w["step"] - 1,), key=f"wz_back_{w['step']}")
    if w["step"] < len(STEPS) - 1:
        right.button(next_label, type="primary", disabled=not next_ok, on_click=_go, args=(w["step"] + 1,),
                     key=f"wz_next_{w['step']}")


def _save_uploads(files, sub: str) -> list[str]:
    w = _w()
    d = os.path.join(w["folder"], "inputs", sub)
    os.makedirs(d, exist_ok=True)
    out = []
    for f in files:
        p = os.path.join(d, os.path.basename(f.name))
        with open(p, "wb") as fh:
            fh.write(f.getbuffer())
        out.append(p)
    return out


def file_input(label: str, key: str, help: str = "", multiple: bool = False, sub: str = "files",
               required: bool = False) -> str | list[str] | None:
    """A file by upload or by path on the computer running OmiWeave. Returns path(s) or None."""
    how = st.radio(label + ("" if required else " (optional)"), ["Upload", "Path on this computer"], horizontal=True,
                   key=f"{key}_how", help=help or None)
    if how == "Upload":
        up = st.file_uploader("Choose file" + ("s" if multiple else ""), accept_multiple_files=multiple,
                              key=f"{key}_up_{S.get(f'{key}_v', 0)}", label_visibility="collapsed")
        if not up:
            return None
        paths = _save_uploads(up if multiple else [up], sub)
        return paths if multiple and len(paths) > 1 else paths[0]
    txt = ui.path_input("Path" + (" or pattern such as /data/bracken/*.tsv" if multiple else ""), f"{key}_path",
                        "file", placeholder="/path/to/file.tsv")
    if not txt.strip():
        return None
    p = os.path.expanduser(txt.strip())
    if any(ch in p for ch in "*?["):
        hits = sorted(glob.glob(p))
        if not hits:
            st.error(f"No file matches {p}")
            return None
        st.caption(f"{len(hits)} files match")
        return hits if multiple else hits[0]
    if not os.path.exists(p):
        st.error(f"Not found: {p}")
        return None
    return p


def _remove_file(key: str) -> None:
    S[f"{key}_v"] = S.get(f"{key}_v", 0) + 1          # a new uploader: the wrong file is gone
    S[f"{key}_path"] = ""


def reject(key: str, problem: str, needed: str, example: str | None = None) -> None:
    """A file that cannot be used: say why, what is needed, and offer to remove it. Nothing else on the page breaks."""
    st.error(f"**This file cannot be used.** {problem}")
    st.markdown(f"**What is needed:** {needed}")
    if example:
        with st.expander("What a correct file looks like", expanded=True):
            st.code(example, language=None)
    st.button("Remove this file", key=f"{key}_remove", on_click=_remove_file, args=(key,), type="primary")


# --------------------------------------------------------------------------- steps
def _step_project() -> None:
    w = _w()
    st.markdown("## Name the project")
    st.markdown("OmiWeave keeps everything for this project in one folder: your uploaded files, the configuration "
                "(`omiweave.yaml`) and the results. You can re-run it later from the command line.")
    name = st.text_input("Project name", value=w["name"], placeholder="e.g. river_sediments_2025", key="wz_name")
    default = os.path.join(os.path.expanduser("~"), "omiweave_projects", _slug(name)) if name else ""
    folder = ui.path_input("Project folder (on the computer running OmiWeave; created if missing)",
                           f"wz_folder_{_slug(name)}", default=w["folder"] or default)
    w["name"], w["folder"] = name.strip(), os.path.expanduser(folder.strip())
    ok = bool(w["name"] and w["folder"])
    if ok:
        try:
            os.makedirs(w["folder"], exist_ok=True)
            if not os.access(w["folder"], os.W_OK):
                raise PermissionError("no permission to write here")
        except OSError as exc:
            st.error(f"OmiWeave cannot create or write to this folder ({getattr(exc, 'strerror', None) or exc}). "
                     "Choose a folder in your home folder.")
            ok = False
    if ok and os.path.exists(os.path.join(w["folder"], "omiweave.yaml")):
        st.info("This folder already holds a project; finishing the wizard overwrites its omiweave.yaml.")
    _nav(next_ok=ok)


def _step_samples() -> None:
    w = _w()
    os.makedirs(w["folder"], exist_ok=True)
    st.markdown("## The sample table")
    st.markdown("One row per sample. One column holds the sample IDs **exactly as they appear in your data files**; "
                "the other columns describe the samples: groups to compare (treatment, site, diagnosis, …) and measured "
                "variables (pH, temperature, depth, age, …). Tab-separated or CSV.")
    with st.expander("Example"):
        st.code("sample_id\tsite\ttreatment\tpH\ttemperature_C\nS01\tA\tcontrol\t7.1\t14.2\nS02\tA\twarmed\t6.9\t17.8",
                language=None)
    p = file_input("Sample table", "wz_samples", sub="samples", required=True)
    if p:
        w["samples"] = p
    if not w["samples"]:
        _nav(next_ok=False)
        return
    df, problem = wz.check_sample_table(w["samples"])
    if problem:
        reject("wz_samples", problem, wz.SAMPLE_TABLE_NEEDED,
               "sample_id\tsite\ttreatment\tpH\nS01\tA\tcontrol\t7.1\nS02\tA\twarmed\t6.9\nS03\tB\tcontrol\t7.4")
        w["samples"] = None
        _nav(next_ok=False)
        return
    st.caption(f"{os.path.basename(w['samples'])}: {len(df)} rows × {len(df.columns)} columns")
    st.dataframe(df.head(8), width="stretch", hide_index=True)
    cols = list(df.columns)
    guess = w["id_col"] if w["id_col"] in cols else wz.guess_id_column(df)
    w["id_col"] = st.selectbox("Which column holds the sample IDs?", cols, index=cols.index(guess), key="wz_id")
    if not df[w["id_col"]].astype(str).is_unique:
        st.warning(f"'{w['id_col']}' has repeated values; only the first row of each ID is kept.")
    roles = wz.column_roles(df, w["id_col"])
    groups_default = [c for c in w["groups"] if c in roles["categorical"]] or roles["groups"][:2]
    w["groups"] = st.multiselect("Groups to compare (categories)", roles["categorical"], default=groups_default,
                                 key="wz_groups", help="Each group column gets its own alpha, beta and differential analyses.")
    st.caption("Check the preselection. A group has a few categories (treatment, site, diagnosis); a column with one "
               "value per subject, per barcode or per sample is not a group.")
    env_default = [c for c in w["env"] if c in roles["numeric"]] or roles["numeric"]
    w["env"] = st.multiselect("Measured variables (numbers)", roles["numeric"], default=env_default, key="wz_env",
                              help="Used for correlations, Mantel tests, ordination fits and conditioning of networks.")
    blocks = ["no, every sample is independent"] + [c for c in roles["blocks"] if c not in w["groups"]]
    cur = w["strata"] if w["strata"] in blocks else blocks[0]
    pick = st.selectbox("Do several samples come from the same subject, site, core or plot?", blocks,
                        index=blocks.index(cur), key="wz_strata",
                        help="If yes, pick the column that names that unit. Statistical tests then treat the units, "
                             "not the samples, as replicates (repeated measures).")
    w["strata"] = None if pick == blocks[0] else pick
    _nav(next_ok=bool(w["id_col"]))


def _layer_table() -> None:
    w = _w()
    if not w["layers"]:
        st.markdown('<div class="ox-skip">No layers yet. Add the first one below.</div>', unsafe_allow_html=True)
        return
    rows = [{"layer": n, "data type": DATA_TYPES[v["dtype"]].label, "samples matched": v["check"]["n_samples"],
             "features": v["check"]["n_features"], "file": os.path.basename(str(v["spec"]["table"] if not
                                                                               isinstance(v["spec"]["table"], list) else v["spec"]["table"][0]))}
            for n, v in w["layers"].items()]
    st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)
    rm = st.selectbox("Remove a layer", ["–"] + list(w["layers"]), key="wz_rm")
    if rm != "–" and st.button(f"Remove {rm}", key="wz_rm_btn"):
        w["layers"].pop(rm, None)
        st.rerun()


def _from_pipeline_folder() -> None:
    """Find layers in the results folder of nf-core/ampliseq, taxprofiler, mag, Emu or HUMAnN (D-033)."""
    from omiweave.upstream import scan
    w = _w()
    with st.expander("Add layers from a pipeline results folder (nf-core/ampliseq, taxprofiler, mag, Emu, HUMAnN …)"):
        st.caption("Type the path of the folder your pipeline wrote (on the computer running OmiWeave). OmiWeave "
                   "looks for the pipelines' documented output files and recognises other tables by their content.")
        folder = ui.path_input("Results folder", "wz_scan_dir", placeholder="/path/to/pipeline/results")
        if not folder.strip():
            return
        try:
            found, notes = scan(folder.strip())
            from omiweave.upstream import platform_hints
            notes = notes + platform_hints(folder.strip(), found)
        except FileNotFoundError:
            st.error(f"Not a folder: {folder}")
            return
        for n in notes:
            st.caption(n)
        found = [f for f in found if f.name not in w["layers"]]
        if not found:
            st.info("No new layers found in this folder.")
            return
        table = pd.DataFrame({"add": True, "layer": [f.name for f in found], "data type": [f.label for f in found],
                              "from": [f.pipeline for f in found],
                              "file": [os.path.relpath(f.files["table"] if isinstance(f.files["table"], str)
                                                       else f.files["table"][0], folder.strip()) for f in found],
                              "note": [f.note for f in found]})
        edited = st.data_editor(table, hide_index=True, width="stretch", key="wz_scan_table",
                                disabled=["data type", "from", "file", "note"])
        if st.button("Check and add the ticked layers", type="primary", key="wz_scan_add"):
            msgs = []
            for f, row in zip(found, edited.itertuples()):
                if not row.add:
                    continue
                name = _slug(str(row.layer))
                if name in w["layers"]:
                    msgs.append(("error", f"{name}: a layer with this name exists"))
                    continue
                spec = wz.layer_entry(f.dtype, f.files, options=f.options)
                with st.spinner(f"Reading {name}…"):
                    res = wz.check_layer(name, spec, w["samples"], w["id_col"], w["folder"])
                if res.get("error") or not res.get("n_samples"):
                    msgs.append(("error", f"{name}: " + (res.get("error") or "no sample matched the sample table")))
                    continue
                w["layers"][name] = {"dtype": f.dtype, "spec": spec, "check": res}
                msgs.append(("success", f"{name}: {res['n_features']} features, {res['n_samples']} samples matched"))
            S["wz_scan_msgs"] = msgs
            st.rerun()
        for kind, m in S.get("wz_scan_msgs", []):
            getattr(st, kind)(m)
        st.caption("Check marker and target of amplicon layers in omiweave.yaml (16S/Prokaryotes is assumed).")


def _step_layers() -> None:
    w = _w()
    st.markdown("## Layers")
    st.markdown("A layer is **one table of one omic from one method**: e.g. a 16S ASV table, a MetaPhlAn profile, "
                "MAG abundances, a proteome. Add as many as you have; they do not need to cover the same samples.")
    _layer_table()
    _from_pipeline_folder()
    st.markdown("### Add a layer")
    n = len(w["layers"])
    main = file_input("Main table", f"wz_l{n}_table", sub=f"layer{n + 1}", multiple=True, required=True,
                      help="The output of your upstream tool. Several files allowed for per-sample outputs "
                           "(Bracken, CoverM).")
    first = main[0] if isinstance(main, list) else main
    bad = wz.file_problem(first) if first else None
    if bad:
        reject(f"wz_l{n}_table", bad, "The table your upstream tool wrote: text, tab- or comma-separated, features in "
               "rows and samples in columns (or the tool's own format). The data types below show an example of each.")
        _nav(next_ok=bool(w["layers"]))
        return
    guess, why = detect(first) if first else (None, "")
    keys = list(DATA_TYPES)
    if first:
        st.caption(f"Recognised: {DATA_TYPES[guess].label} ({why})" if guess else f"Not recognised: {why}")
    dkey = st.selectbox("Data type", keys, index=keys.index(guess) if guess else 0,
                        format_func=lambda k: DATA_TYPES[k].label, key=f"wz_l{n}_type_{guess}")
    dt = DATA_TYPES[dkey]
    st.markdown(f"{dt.what}  \n*Written by:* {dt.tools}")
    if dt.example:
        with st.expander("What the file looks like"):
            st.code(dt.example, language=None)
    name = st.text_input("Layer name (short, no spaces)", value=suggest_name(dkey, list(w["layers"])),
                         key=f"wz_l{n}_name_{dkey}")
    choices = {}
    if dt.choices:
        cols = st.columns(len(dt.choices))
        for c, (k, opts) in zip(cols, dt.choices.items()):
            default = dt.defaults.get(k, opts[0])
            choices[k] = c.selectbox(k.replace("_", " "), opts, index=opts.index(default) if default in opts else 0,
                                     key=f"wz_l{n}_{dkey}_{k}")
    files = {"table": main}
    for slot in dt.files:
        if slot.key == "table":
            continue
        files[slot.key] = file_input(slot.label, f"wz_l{n}_{dkey}_{slot.key}", help=slot.help, multiple=slot.multiple,
                                     sub=f"layer{n + 1}")
    options = {}
    if dt.defaults.get("assay") == "amplicon":
        marker = choices.get("marker", dt.defaults.get("marker"))
        if st.checkbox("Remove chloroplast and mitochondria", value=marker == "16S", key=f"wz_l{n}_{dkey}_orgf",
                       help="Organelle sequences are plant or eukaryote DNA, not bacteria. The removed share per sample "
                            "is reported."):
            options["exclude_taxa"] = ["Chloroplast", "Mitochondria"]
    if files.get("feature_annotation"):
        try:
            ann_cols = list(wz.read_table_preview(files["feature_annotation"], nrows=3).columns[1:])
        except Exception:  # noqa: BLE001
            ann_cols = []
        if ann_cols:
            options["aggregate_by"] = st.selectbox("Sum features by", ann_cols, key=f"wz_l{n}_agg")
    last = S.get("wz_last_added")
    if last and last[0] in w["layers"]:
        lname, res = last
        msg = f"Added {lname}: {res['n_features']} features, {res['n_samples']} samples matched."
        if res.get("empty"):
            msg += (f" {len(res['empty'])} sample(s) of your sample table have no values in this file and are treated "
                    f"as not measured: {', '.join(res['empty'][:6])}{'…' if len(res['empty']) > 6 else ''}.")
        if len(res["layers"]) > 1:
            msg += f" Also derived: {', '.join(x for x in res['layers'] if x != lname)}."
        st.success(msg)
        if res["unmatched"]:
            st.info(f"{len(res['unmatched'])} column(s) of the file are not in your sample table and are ignored "
                    f"(normal when your project uses part of a larger table; otherwise check the names or add a "
                    f"sample name map): {', '.join(res['unmatched'][:6])}{'…' if len(res['unmatched']) > 6 else ''}.")
    if not main:
        _nav(next_ok=bool(w["layers"]))
        return
    name = _slug(name)
    if name in w["layers"]:
        st.error(f"A layer called {name} exists already; choose another name.")
        _nav()
        return
    err = S.get("wz_layer_error")
    if err and err[:3] == (n, dkey, str(main)):
        reject(f"wz_l{n}_table", f"It could not be read as {dt.label}: {err[3]}",
               f"{dt.what} Written by: {dt.tools}. If the file is right, choose its data type above.", dt.example)
    if st.button("Check and add this layer", type="primary", key=f"wz_l{n}_add"):
        S.pop("wz_layer_error", None)
        spec = wz.layer_entry(dkey, files, choices, options)
        with st.spinner("Reading the file as the project build will…"):
            res = wz.check_layer(name, spec, w["samples"], w["id_col"], w["folder"])
        if res.get("error"):
            S["wz_layer_error"] = (n, dkey, str(main), res["error"])
            st.rerun()
        elif res["n_samples"] == 0:
            st.error(f"None of the {res['n_columns']} sample columns match the IDs in '{w['id_col']}' of the sample "
                     f"table (file: {', '.join(res['unmatched'][:5])}…). Add a sample name map above (two columns: "
                     f"name in this file → sample ID), or rename the samples.")
        else:
            w["layers"][name] = {"dtype": dkey, "spec": spec, "check": res}
            st.session_state["wz_last_added"] = (name, res)
            st.rerun()
    _nav(next_ok=bool(w["layers"]))


def _step_settings() -> None:
    w = _w()
    a = w["analysis"]
    st.markdown("## Settings")
    st.markdown("The defaults suit most projects. Every value is written to `omiweave.yaml`, where "
                "docs/configuration.md explains all options.")
    quick = st.toggle("Quick first look (recommended on a laptop)", value=w.get("quick", True), key="wz_quick",
                      help="199 permutations, Spearman networks only, no MOFA. A few minutes for most projects; "
                           "the slower methods (glasso networks, MOFA, more permutations) can be run later, one at a "
                           "time, from the Networks and Integration pages.")
    w["quick"] = quick
    c1, c2 = st.columns(2)
    ranks = ["genus", "family", "order", "class", "phylum", "species"]
    a["rank"] = c1.selectbox("Taxonomic rank for taxon layers", ranks, index=ranks.index(a.get("rank", "genus")),
                             key="wz_rank", help="Taxon layers (amplicons, read profiles, MAGs) are summed to this rank "
                                                 "for analysis; MetaPhlAn species are summed to genera with 'genus'.")
    if quick:
        a["permutations"] = 199
        a["mofa"] = False
        c2.markdown("Permutations: 199 (quick)")
    else:
        a.pop("mofa", None)
        a["permutations"] = c2.select_slider("Permutations for tests", [199, 499, 999, 1999],
                                             value=max(a.get("permutations", 999), 199), key="wz_perm",
                                             help="More permutations give more precise p-values and take longer.")
    st.markdown("### Networks")
    net = st.toggle("Compute co-occurrence networks", value=a.get("network", True), key="wz_net")
    a["network"] = net
    if net:
        if quick:
            a["network_method"] = ["spearman"]
            st.caption("Method: Spearman (quick). Turn off the quick look to add proportionality or glasso.")
        else:
            methods = st.multiselect("Methods", ["spearman", "proportionality", "glasso", "pearson"],
                                     default=a.get("network_method", ["spearman"]), key="wz_netm",
                                     help="spearman: fast correlations of CLR values. glasso: direct associations "
                                          "(as SPIEC-EASI), slower.")
            a["network_method"] = methods or ["spearman"]
        cond = st.multiselect("Remove the shared response to these variables first", w["env"] + w["groups"],
                              default=[c for c in a.get("network_condition_on", []) if c in w["env"] + w["groups"]],
                              key="wz_cond", help="Otherwise taxa that only respond to the same gradient or "
                                                  "treatment are linked. Recommended along gradients.")
        a["network_condition_on"] = cond
        rob_opts = [c for c in roles_all(w) if c not in cond]
        rob = st.multiselect("Check every edge again within these units (optional)", rob_opts,
                             default=[c for c in a.get("network_robustness_on", []) if c in rob_opts], key="wz_rob",
                             help="For example the site, plot or core: edges found again when all differences between "
                                  "these units are removed are marked 'robust'.")
        a["network_robustness_on"] = rob
    st.markdown("### Reference samples (optional)")
    st.markdown("Score every sample by how far it is from a reference state: controls, unimpacted sites, time zero.")
    try:
        df = wz.read_table_preview(w["samples"])
    except Exception:  # noqa: BLE001
        df = pd.DataFrame()
    roles = wz.column_roles(df, w["id_col"]) if len(df) else {"categorical": []}
    cats = [c for c in w["groups"] if c in df.columns] + [c for c in roles["categorical"] if c not in w["groups"]]
    col = st.selectbox("Reference defined by", ["no reference"] + cats, key="wz_refcol")
    if col != "no reference":
        val = st.selectbox("Reference value", sorted(df[col].dropna().astype(str).unique()), key="wz_refval")
        ref = {"name": f"{col}_{val}", col: val}
        if w["strata"]:
            ref["subject"] = w["strata"]
        a["reference"] = [ref]
    else:
        a.pop("reference", None)
    if w["strata"]:
        a["strata"] = w["strata"]
    _nav()


def roles_all(w: dict) -> list[str]:
    try:
        df = wz.read_table_preview(w["samples"])
    except Exception:  # noqa: BLE001
        return []
    return wz.column_roles(df, w["id_col"])["categorical"]


def _config() -> dict:
    w = _w()
    return wz.make_config(_slug(w["name"]), w["samples"], w["id_col"], w["groups"], w["env"],
                          {n: v["spec"] for n, v in w["layers"].items()}, w["analysis"], base=w["folder"])


def _step_run() -> None:
    from .pages import _find_project, _load, open_project
    w = _w()
    st.markdown("## Check and run")
    cfg = _config()
    errors, warnings = wz.check(cfg, w["folder"])
    for e in errors:
        st.error(e)
    for x in warnings:
        st.warning(x)
    st.markdown(f"**{w['name']}**: {len(w['layers'])} layer(s), groups {', '.join(w['groups']) or 'none'}, "
                f"{len(w['env'])} measured variable(s)" + (f", repeated samples per {w['strata']}" if w["strata"] else "")
                + f". Results go to `{os.path.join(w['folder'], 'results')}`.")
    n_vals = sum(v["check"]["n_samples"] * v["check"]["n_features"] for v in w["layers"].values())
    big = n_vals > 5_000_000
    st.caption(f"Data size: {n_vals:,} values in {len(w['layers'])} layer(s)."
               + (" This is large for a laptop: consider the quick first look, fewer layers, or running on a "
                  "bigger computer and opening the results here." if big else " Fine for a laptop."))
    with st.expander("The configuration (omiweave.yaml)"):
        st.code(wz.to_yaml(cfg), language="yaml")
    st.download_button("Download omiweave.yaml", wz.to_yaml(cfg), file_name="omiweave.yaml", key="wz_dl")
    st.caption("Running every analysis takes from under a minute (small projects) to an hour (many layers, glasso "
               "networks). Keep this tab open while it runs; the command line equivalent is "
               f"`omiweave run {os.path.join(w['folder'], 'omiweave.yaml')} -o {os.path.join(w['folder'], 'results')}`.")
    if st.button("Build the project and run all analyses", type="primary", disabled=bool(errors), key="wz_run"):
        path = wz.save_config(cfg, w["folder"])
        out = os.path.join(w["folder"], "results")
        bar = st.progress(0.0, text="Starting…")

        def progress(i, n, label):
            bar.progress(min(i / max(n, 1), 1.0), text=f"{i + 1} of {n}: {label}" if n > 1 else label)
        try:
            idx = wz.run_project(path, out, progress=progress)
        except Exception as exc:  # noqa: BLE001
            st.error(f"The run stopped: {type(exc).__name__}: {exc}")
            return
        bar.progress(1.0, text="Done")
        c = ui.status_counts(idx)
        st.success(f"{c['ok']} analyses done, {c['skipped']} not applicable, {c['failed']} failed. "
                   f"Configuration: {path}. Results and HTML report: {out}.")
        h5, res = _find_project(out)
        if h5:
            open_project(_load(h5, os.path.getmtime(h5)), w["name"], res)
            ui.link("results", "Read the results")
    _nav()


def page_new() -> None:
    w = _w()
    ui.title("New project", "Plug your own files into OmiWeave: a sample table and one or more layers from your "
                            "upstream tools. OmiWeave recognises the common formats, checks that the samples match, "
                            "writes the configuration and runs every analysis.")
    ui.link("guide", "New to OmiWeave? Read the guide first")
    step = st.segmented_control("Step", STEPS, default=STEPS[w["step"]], key=f"wz_steps_{w['step']}",
                                label_visibility="collapsed")
    if step and STEPS.index(step) != w["step"]:
        target = STEPS.index(step)
        allowed = target == 0 or (target == 1 and w["folder"]) or (target >= 2 and w["samples"] and w["id_col"]) \
            and (target < 4 or w["layers"])
        if allowed:
            w["step"] = target
            st.rerun()
    [_step_project, _step_samples, _step_layers, _step_settings, _step_run][w["step"]]()
