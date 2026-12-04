"""Run the pipelines: from read files to nf-core runs that end in an OmiWeave project (D-038).

The logic is in omiweave.launch; this page collects the read files and options and writes the run folders.
Nothing is run from the app: the run scripts are meant for a server or a large workstation.
"""
from __future__ import annotations

import os

import pandas as pd
import streamlit as st

from omiweave import auto as launch_auto
from omiweave import launch, tools

from . import ui

S = st.session_state
COLS = ["sample", "data", "platform", "fastq_1", "fastq_2", "run", "group"]
PLATFORMS = ["illumina", "ont", "ont_hq", "pacbio_hifi", "pacbio_clr", "iontorrent", "dnbseq", "element"]


def _reads() -> pd.DataFrame:
    if "pp_reads" not in S:
        S["pp_reads"] = pd.DataFrame(columns=COLS)
    return S["pp_reads"]


def _add_folder() -> None:
    with st.expander("Add the reads in a folder", expanded=_reads().empty):
        st.caption("Every .fastq.gz / .fq.gz in the folder. Illumina names (S1_R1_001.fastq.gz, S1_1.fq.gz) are "
                   "paired; long-read files are one sample each, named after the file. Check the sample names below.")
        folder = ui.path_input("Folder with reads", "pp_folder", placeholder="/data/run1/fastq")
        c2, c3, _ = st.columns([1, 1, 2])
        data = c2.selectbox("Data", ["amplicon", "metagenome"], key="pp_data")
        plat = c3.selectbox("Platform", PLATFORMS, key="pp_platform")
        if st.button("Add these reads", key="pp_add", disabled=not folder.strip()):
            f = os.path.expanduser(folder.strip())
            if not os.path.isdir(f):
                st.error(f"Not a folder: {f}")
                return
            try:
                new = launch.reads_from_folder(f, data, plat)
            except OSError as exc:
                st.error(f"This folder cannot be read: {exc.strerror or exc}.")
                return
            if new.empty:
                st.warning("No .fastq.gz or .fq.gz files in this folder.")
                return
            S["pp_reads"] = pd.concat([_reads(), new], ignore_index=True)
            st.rerun()
    with st.expander("…or load a reads table you already have"):
        p = ui.path_input("Reads table (TSV or CSV)", "pp_table", "file", (".tsv", ".csv", ".txt"), placeholder="/path/to/reads.tsv")
        if st.button("Load", key="pp_load", disabled=not p.strip()):
            try:
                t = pd.read_csv(p.strip(), sep="," if p.strip().lower().endswith(".csv") else "\t", dtype=str,
                                keep_default_na=False, encoding="utf-8")
            except Exception as e:  # noqa: BLE001 - show the reason to the user
                st.error(f"Could not read {p}: {e}")
                return
            t.columns = [c.strip().lower() for c in t.columns]
            S["pp_reads"] = t.reindex(columns=COLS, fill_value="")
            st.rerun()


def page_prepare() -> None:
    ui.title("Run the pipelines", "Start from raw reads: OmiWeave writes ready-to-run nf-core runs (ampliseq for "
             "amplicons; taxprofiler and mag for metagenomes). Each run ends by writing an OmiWeave project.")
    st.caption("The pipelines need Nextflow and Docker, Singularity or Conda, and usually a server or a large "
               "workstation. Paths are paths on the computer that will run them.")
    from .setup_page import rows as setup_rows
    from .setup_page import status_line
    r0 = setup_rows()
    if tools.ready(r0):
        st.success(status_line(r0))
    else:
        st.warning(status_line(r0) + " You can still prepare the runs here and run them elsewhere.")
        ui.link("setup", "Set up this computer: checklist with Install buttons")
    st.markdown("### 1 Read files")
    _add_folder()
    edited = st.data_editor(_reads(), num_rows="dynamic", hide_index=True, width="stretch", key="pp_editor",
                            column_config={"data": st.column_config.SelectboxColumn(options=["amplicon", "metagenome"]),
                                           "platform": st.column_config.SelectboxColumn(options=PLATFORMS)})
    st.caption("One row per file or pair. The same sample sequenced on short and long reads gets two rows with the "
               "same sample name; nf-core/mag assembles them together (hybrid).")

    st.markdown("### 2 Samples and options")
    out = ui.path_input("Folder for the runs (created if missing)", "pp_out", placeholder="/data/my_study/runs")
    samples = ui.path_input("Sample table (optional; first column = sample ID)", "pp_samples", "file",
                            (".tsv", ".csv", ".txt"), placeholder="/data/my_study/samples.tsv")
    data = set(edited["data"]) if len(edited) else set()
    opts: dict = {}
    if "amplicon" in data:
        st.markdown("**Amplicons (nf-core/ampliseq)**")
        skip = st.checkbox("Reads have no PCR primers", key="pp_skipcut")
        if not skip:
            c1, c2 = st.columns(2)
            opts["primer_fwd"] = c1.text_input("Forward primer", key="pp_pf", placeholder="GTGYCAGCMGCCGCGGTAA") or None
            opts["primer_rev"] = c2.text_input("Reverse primer", key="pp_pr", placeholder="GGACTACNVGGGTWTCTAAT") or None
        opts["skip_cutadapt"] = skip
        db = st.selectbox("Reference taxonomy", ["pipeline default (GTDB)", "silva", "gtdb", "rdp", "greengenes2",
                                                 "pr2", "unite-fungi"], key="pp_ampdb")
        opts["amplicon_db"] = None if db.startswith("pipeline") else db
    if "metagenome" in data:
        st.markdown("**Metagenomes (nf-core/taxprofiler and nf-core/mag)**")
        opts["databases"] = ui.path_input("taxprofiler databases sheet (tool,db_name,db_params,db_path); "
                                          "leave empty to skip taxprofiler", "pp_db", "file", (".csv",),
                                          default=tools.databases_sheet() or "") or None
        if not opts["databases"]:
            st.caption("No database yet? *Set up this computer* downloads a ready one (Kraken2/Bracken Standard-8).")
        opts["taxonomy_dir"] = ui.path_input("NCBI taxonomy folder (taxdump), for taxon names in the taxpasta "
                                             "tables (optional)", "pp_tax", default=tools.taxdump_dir() or "") or None
        opts["sylph_taxonomy"] = st.text_input("sylph taxonomy metadata (only if the databases sheet has sylph)",
                                               key="pp_sylph") or None
        pick = st.multiselect("Pipelines", ["taxprofiler", "mag"], default=["taxprofiler", "mag"], key="pp_pipes")
        opts["pipelines"] = (["ampliseq"] if "amplicon" in data else []) + pick

    st.markdown("### 3 Run")
    ready = bool(out.strip()) and len(edited) > 0
    o = os.path.expanduser(out.strip()) if out.strip() else ""
    from .setup_page import rows as setup_rows
    from .setup_page import status_line
    r = setup_rows()
    can_run = tools.ready(r)
    ok = {x["key"]: x["ok"] for x in r}
    engines = [e for e, k in [("docker", "docker"), ("apptainer" if tools.which("apptainer") else "singularity",
                                                     "singularity"), ("conda", "conda")] if ok.get(k)]
    with st.container(border=True):
        st.markdown("**Run everything on this computer.** The pipelines run one after the other, their results are "
                    "merged into one project, every analysis is run and the report is written. It keeps running if "
                    "you close this page; come back to follow it.")
        (st.success if can_run else st.warning)(status_line(r))
        if not can_run:
            ui.link("setup", "Set up this computer (checklist with Install buttons)")
        c1, c2 = st.columns(2)
        profile = c1.selectbox("Software from", engines or ["docker"], key="pp_profile",
                               help="How the pipelines get their tools: containers (Docker, Singularity) or Conda.")
        with c2:
            nfc = ui.path_input("Limits for CPUs and memory (optional Nextflow config)", "pp_nfconfig", "file",
                                (".config",))
        if st.button("Run everything", type="primary", disabled=not (ready and can_run), key="pp_auto"):
            reads_path, samples_path = _write_inputs(edited, o, samples)
            args = [reads_path, "-s", samples_path, "--profile", profile]
            args += _flags(opts) + (["--nf-config", os.path.expanduser(nfc)] if nfc else [])
            try:
                launch.read_reads(reads_path)            # stop typing mistakes here, not in the background
                launch_auto.start_background(args, o)
                S["pp_auto_dir"] = o
            except launch.ReadsError as e:
                st.error(str(e))
    with st.expander("…or only write the run folders (to run them on another computer)"):
        if st.button("Write the run folders", disabled=not ready, key="pp_write"):
            reads_path, samples_path = _write_inputs(edited, o, samples)
            try:
                S["pp_notes"] = launch.prepare(reads_path, os.path.join(o, "runs"), samples_path,
                                               **{k: v for k, v in opts.items()})
                S["pp_error"] = None
            except (launch.ReadsError, FileNotFoundError) as e:
                S["pp_notes"], S["pp_error"] = [], str(e)
        if S.get("pp_error"):
            st.error(S["pp_error"])
        notes = S.get("pp_notes") or []
        runs = [n for n in notes if "->" in n]
        for n in notes:
            if "->" not in n:
                st.info(n)
        if runs:
            st.success(f"{len(runs)} run folder(s) written.")
            st.code("\n".join(n.split("-> ")[1] for n in runs), language="bash")
            st.caption("PROFILE=singularity or PROFILE=conda before 'bash' if Docker is not available; '-c "
                       "limits.config' after run.sh to limit CPUs and memory. Or all in one go, unattended: "
                       f"omiweave auto {os.path.join(o, 'reads.tsv')} -s {os.path.join(o, 'samples.tsv')} -o {o} "
                       "[same options]. omiweave watch does the same whenever new reads arrive in a folder.")
    with st.expander("Follow a run started earlier"):
        f = ui.path_input("Output folder of the run", "pp_follow")
        if st.button("Follow", key="pp_follow_btn", disabled=not f):
            S["pp_auto_dir"] = os.path.expanduser(f)
    if S.get("pp_auto_dir"):
        _monitor()
    _protein_db_section(o)


def _protein_db_section(o: str) -> None:
    """Metaproteome search databases (D-047): one per sample from its own assembly or MAGs, plus a pooled one."""
    from omiweave import protdb
    st.markdown("### Metaproteome: build the search database")
    st.markdown("Spectra are identified against protein sequences. For a community the usual choice is the proteins "
                "predicted from the **same samples' metagenome**; ready-made proteomes (UniProt) or your own FASTA can "
                "be added or used alone. Lab contaminants (cRAP) are added; the search engine adds decoys.")
    src = st.radio("Proteins from", ["My samples' metagenome (nf-core/mag results)", "Ready-made proteomes or my own "
                                     "FASTA only"], key="pd_src")
    mag = source = None
    if src.startswith("My samples"):
        guess = os.path.join(S["pp_auto_dir"], "runs", "mag", "results") if S.get("pp_auto_dir") else ""
        mag = ui.path_input("nf-core/mag results folder", "pd_mag", default=guess if os.path.isdir(guess) else "")
        source = st.radio("Which proteins", ["assembly", "bins"], horizontal=True, key="pd_source",
                          format_func=lambda x: {"assembly": "All contigs of each sample's assembly (recommended: most "
                                                             "proteins are found)",
                                                 "bins": "MAGs only (fewer proteins; each one linked to its MAG and "
                                                         "its taxonomy)"}[x])
    c1, c2 = st.columns(2)
    up = c1.text_input("UniProt proteomes to add (IDs such as UP000000625, comma-separated; optional)", key="pd_uniprot",
                       help="For example the host (human UP000005640) or known community members.")
    with c2:
        own = ui.path_input("Your own protein FASTA to add (optional)", "pd_fasta", "file",
                            (".fasta", ".fa", ".faa", ".fasta.gz", ".faa.gz"))
    cont = st.checkbox("Add common laboratory contaminants (cRAP)", value=True, key="pd_crap")
    out = ui.path_input("Folder for the databases", "pd_out",
                        default=os.path.join(o, "protein_db") if o else "")
    if st.button("Build the databases", type="primary", key="pd_build", disabled=not out):
        try:
            with st.spinner("Building…"):
                summ = protdb.build(os.path.expanduser(out), mag_results=os.path.expanduser(mag) if mag else None,
                                    mag_source=source or "assembly", shared=[os.path.expanduser(own)] if own else [],
                                    uniprot=[u.strip() for u in up.split(",") if u.strip()], contaminants=cont)
            S["pd_result"] = (out, summ, protdb.warnings_for(summ), None)
        except (ValueError, RuntimeError, OSError) as exc:
            S["pd_result"] = (out, None, [], str(exc))
    res = S.get("pd_result")
    if res:
        folder, summ, warns, err = res
        if err:
            st.error(f"**The databases could not be built.** {err}")
        else:
            st.success(f"Databases written to {folder}: one per sample, all_samples.fasta (pooled) and "
                       "protein_map.tsv (which sample and MAG each protein comes from).")
            st.dataframe(summ, hide_index=True, width="stretch")
            for w_ in warns:
                st.warning(w_)
            st.caption("quantms searches one database per run: use all_samples.fasta for one run of all samples, or "
                       "<sample>.fasta for one run per sample (smaller, more sensitive).")


def _write_inputs(edited: pd.DataFrame, o: str, samples: str) -> tuple[str, str]:
    """reads.tsv and samples.tsv in the output folder (the sample table is copied, or made from the reads)."""
    os.makedirs(o, exist_ok=True)
    reads_path = os.path.join(o, "reads.tsv")
    edited.fillna("").to_csv(reads_path, sep="\t", index=False)
    samples_path = os.path.join(o, "samples.tsv")
    if samples.strip():
        src = os.path.expanduser(samples.strip())
        t = pd.read_csv(src, sep="," if src.lower().endswith(".csv") else "\t", dtype=str, keep_default_na=False)
    else:
        t = pd.DataFrame({"sample_id": sorted(set(edited["sample"].dropna()) - {""})})
    t.to_csv(samples_path, sep="\t", index=False)
    return reads_path, samples_path


def _flags(opts: dict) -> list[str]:
    out = []
    for k, flag in [("databases", "--databases"), ("taxonomy_dir", "--taxonomy-dir"), ("primer_fwd", "--primer-fwd"),
                    ("primer_rev", "--primer-rev"), ("amplicon_db", "--amplicon-db"), ("sylph_taxonomy", "--sylph-taxonomy")]:
        if opts.get(k):
            out += [flag, str(opts[k])]
    if opts.get("skip_cutadapt"):
        out.append("--skip-cutadapt")
    if opts.get("pipelines"):
        out += ["--pipelines", ",".join(opts["pipelines"])]
    return out


@st.fragment(run_every=5)
def _monitor() -> None:
    """Progress of the unattended run in S['pp_auto_dir'], refreshed every 5 s."""
    o = S["pp_auto_dir"]
    p = launch_auto.progress(o)
    st.markdown("### Progress")
    st.caption(o)
    if p is None:
        log = os.path.join(o, "auto.log")
        tail = open(log, encoding="utf-8", errors="replace").read()[-1500:] if os.path.exists(log) else ""
        if "Error" in tail or "Usage:" in tail:
            st.error("The run did not start:")
            st.code(tail)
        else:
            st.info("Starting…")
        return
    phase = {"pipelines": "Running the pipelines", "analyses": "Running the analyses", "finished": "Finished"}
    st.progress(min(p["overall"], 1.0), text=f"{phase.get(p['phase'], p['phase'])}: {p['overall']:.0%}")
    for r in p["runs"]:
        icon = {"done": "✓", "failed": "✗", "running": "…", "waiting": "·"}.get(r["state"], "")
        text = f"{icon} {r['name']}: " + {
            "waiting": "waiting", "done": f"done ({r['done']} tasks)", "failed": "failed",
            "running": f"{r['done']} of {r['started']} tasks started so far" + (f" · {r['current'][:70]}" if r["current"] else "")}[r["state"]]
        st.progress(min(r["fraction"], 1.0), text=text)
        if r["state"] == "failed" and r.get("log"):
            st.caption(f"Log: {r['log']}")
    a = p["analyses"]
    if a["counts"]:
        st.progress(1.0, text=f"✓ analyses: {a['counts']['ok']} done, {a['counts']['skipped']} not applicable, "
                              f"{a['counts']['failed']} failed")
    else:
        st.progress(min(a["fraction"], 1.0), text="analyses: " + (a["step"] or "after the pipelines"))
    if p["finished"]:
        (st.success if p["ok"] else st.warning)("Finished" + ("." if p["ok"] else " with problems: see the steps "
                                                "above and SUMMARY.md in the output folder."))
        for n in p["notes"][-8:]:
            st.caption(n)
        if p.get("results") and st.button("Open the results", type="primary", key="pp_open_results"):
            from .pages import _find_project, _load, open_project
            h5, res = _find_project(p["results"])
            if h5:
                open_project(_load(h5, os.path.getmtime(h5)), os.path.basename(o), res)
                ui.go("overview")
