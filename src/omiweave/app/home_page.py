"""Home: where to begin. Three ways in, one card each, plus the project that is open now."""
from __future__ import annotations

import html

import streamlit as st

from . import ui

S = st.session_state

# surface -> depth: a demo is ready to look at, result tables are one step down, raw reads are the deepest
PATHS = [
    ("See what OmiWeave does", "Open a made-up project with known effects built in, and look at every result.",
     "Nothing: the demo data are built in.", "demo"),
    ("I have pipeline results", "Bring in the tables your tools wrote (ampliseq, taxprofiler, Bracken, MetaPhlAn, "
     "mag, HUMAnN, MaxQuant, …) and a sample table. OmiWeave checks that the samples match.",
     "Result tables or a pipeline results folder, and a sample table.", "new"),
    ("I have raw reads", "Write ready-to-run nf-core pipelines from your FASTQ files. Each run ends as an OmiWeave "
     "project.", "FASTQ files, and a server or workstation with Nextflow.", "prepare"),
]


def _demo_button(key: str, label: str = "Open the demo") -> None:
    from omiweave.demo import DEMOS
    which = st.radio("Demo", list(DEMOS), format_func=lambda k: DEMOS[k][0].split(":")[0], key=f"{key}_which",
                     horizontal=True, label_visibility="collapsed")
    if st.button(label, type="primary", key=f"{key}_btn"):
        from .pages import _demo, open_project
        open_project(_demo(which), f"Demo: {which}")
        ui.go("overview")


def page_home() -> None:
    from .pages import project
    ui.title("OmiWeave", "One project for all the omics layers of your microbial community: amplicons, read profiles, "
                         "MAGs, metatranscriptomes, metaproteomes and the environment around them.")
    m = project()
    if m is not None:
        st.markdown(f'<div class="ox-open-now">Open now: <b>{html.escape(str(S.get("label")))}</b> · '
                    f'{m.n_obs} samples in {len(m.mod)} layers</div>', unsafe_allow_html=True)
        ui.link("overview", "Continue with this project")
    st.markdown("## Where are your data?")
    colours = ui.strata_colours(len(PATHS) + 2)[1:]
    cols = st.columns(len(PATHS), gap="medium")
    for col, colour, (head, text, need, target) in zip(cols, colours, PATHS):
        with col, st.container(border=True, height="stretch"):
            st.markdown(f'<div class="ox-path-stripe" style="background:{colour}"></div>', unsafe_allow_html=True)
            st.markdown(f"### {head}")
            st.markdown(text)
            st.markdown(f'<p class="ox-path-need">You need: {html.escape(need)}</p>', unsafe_allow_html=True)
            if target == "demo":
                _demo_button("home_demo")
            elif st.button({"new": "Start a new project", "prepare": "Prepare the pipelines"}[target],
                           type="primary", key=f"home_{target}"):
                ui.go(target)
    st.markdown("")
    c1, c2 = st.columns(2)
    with c1:
        st.markdown("**Already have a project?** A results folder from `omiweave run`, a configuration file or a "
                    "project file.")
        ui.link("open", "Open a project")
    with c2:
        st.markdown("**New to multi-omics analysis?** The guide explains each step and each result in plain words.")
        ui.link("guide", "Read the guide")
