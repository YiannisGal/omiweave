"""Run the pipelines: from read files to nf-core runs that end in an OmiWeave project (D-038).

The logic is in omiweave.launch; this page collects the read files and options and writes the run folders.
Nothing is run from the app: the run scripts are meant for a server or a large workstation.
"""
from __future__ import annotations

import os

import pandas as pd
import streamlit as st

from omiweave import launch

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
            new = launch.reads_from_folder(f, data, plat)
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
                                          "leave empty to skip taxprofiler", "pp_db", "file", (".csv",)) or None
        opts["taxonomy_dir"] = ui.path_input("NCBI taxonomy folder (taxdump), for taxon names in the taxpasta "
                                             "tables (optional)", "pp_tax") or None
        opts["sylph_taxonomy"] = st.text_input("sylph taxonomy metadata (only if the databases sheet has sylph)",
                                               key="pp_sylph") or None
        pick = st.multiselect("Pipelines", ["taxprofiler", "mag"], default=["taxprofiler", "mag"], key="pp_pipes")
        opts["pipelines"] = (["ampliseq"] if "amplicon" in data else []) + pick

    st.markdown("### 3 Write the runs")
    ready = bool(out.strip()) and len(edited) > 0
    if st.button("Write the runs", type="primary", disabled=not ready, key="pp_write"):
        o = os.path.expanduser(out.strip())
        os.makedirs(o, exist_ok=True)
        reads_path = os.path.join(o, "reads.tsv")
        edited.fillna("").to_csv(reads_path, sep="\t", index=False)
        try:
            S["pp_notes"] = launch.prepare(reads_path, o, os.path.expanduser(samples.strip()) if samples.strip() else None,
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
        o_shown = os.path.expanduser(out.strip())
        st.success(f"{len(runs)} run folder(s) written.")
        st.markdown("Run them on the computer with the reads, one after the other or in parallel:")
        st.code("\n".join(n.split("-> ")[1] for n in runs), language="bash")
        st.caption("Use PROFILE=singularity or PROFILE=conda before 'bash' if Docker is not available; add "
                   "'-c resources.config' after run.sh to limit CPUs and memory. When a run finishes, its "
                   "project is in <run folder>/project/omiweave.yaml: run it with 'omiweave run' or open its "
                   "results here.")
        ui.link("open", "Open a project")
        st.markdown("**Or let it run on its own.** One command runs every pipeline one after the other, merges the "
                    "results into one project, runs every analysis and writes the report; `status.json` and "
                    "`SUMMARY.md` say how far it got. `omiweave watch` does the same whenever new reads arrive in a "
                    "folder.")
        st.code(f"omiweave auto {os.path.join(o_shown, 'reads.tsv')} -s <sample table> -o <output folder> "
                "[same options as here]\nomiweave watch <inbox folder> -s <sample table> -o <output folder>",
                language="bash")
