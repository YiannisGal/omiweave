"""Set up this computer: a checklist of what running the pipelines needs, with Install buttons (D-045).
The logic is in omiweave.tools; nothing here needs administrator rights."""
from __future__ import annotations

import html

import streamlit as st

from omiweave import tools

from . import ui

S = st.session_state


@st.cache_data(ttl=15, show_spinner="Checking this computer…")
def _rows(nonce: int) -> list[dict]:
    return tools.check_all()


def rows() -> list[dict]:
    return _rows(S.get("setup_nonce", 0))


def _refresh() -> None:
    S["setup_nonce"] = S.get("setup_nonce", 0) + 1


def status_line(r: list[dict]) -> str:
    """One line for other pages: ready, or what is missing."""
    if tools.ready(r):
        return f"This computer is ready to run the pipelines (software from {tools.default_profile(r)})."
    missing = [x["label"] for x in r if x["required"] and not x["group"] and not x["ok"]]
    if not any(x["ok"] for x in r if x["group"] == "engine"):
        missing.append("Docker, Singularity or Conda")
    return "Not ready to run the pipelines here: missing " + ", ".join(missing) + "."


@st.fragment(run_every=3)
def _checklist() -> None:
    r = rows()
    busy = any(x["installing"] for x in r)
    if busy:
        _refresh()                     # re-check while something installs
        r = rows()
    (st.success if tools.ready(r) else st.info)(status_line(r))
    todo = tools.needed(r)
    if todo and not busy and st.button("Install everything needed", type="primary", key="setup_all"):
        tools.install_many(todo)
        _refresh()
        st.rerun()
    engine_ok = any(x["ok"] for x in r if x["group"] == "engine")
    for x in r:
        if x["key"] == "docker":
            st.markdown("**Software for the pipeline steps** — one of these three is enough")
        if x["key"] == "kraken2":
            st.markdown("**Databases** — optional; you can also give your own")
        with st.container(border=True):
            c1, c2, c3 = st.columns([0.35, 5, 1.6], vertical_alignment="center")
            icon = "⏳" if x["installing"] else "✓" if x["ok"] else ("–" if x["group"] == "engine" and engine_ok
                                                                   or not x["required"] else "✗")
            c1.markdown(f"### {icon}")
            c2.markdown(f"**{html.escape(x['label'])}** — {html.escape(x['why'])}")
            c2.caption(x["detail"] + (f" · {x['size']}" if x["size"] and not x["ok"] else ""))
            if x["installing"]:
                tail = tools.log_tail(x["key"]) or tools.log_tail("all")
                c2.caption("Installing… " + (tail.strip().splitlines()[-1][:120] if tail.strip() else ""))
            elif not x["ok"] and x["can_install"]:
                if c3.button("Install", key=f"setup_{x['key']}", width="stretch"):
                    tools.install(x["key"])
                    _refresh()
                    st.rerun()
            elif not x["ok"] and x["manual"]:
                c2.caption(x["manual"])
            if not x["ok"] and not x["installing"] and "FAILED" in (tools.log_tail(x["key"]) + tools.log_tail("all")):
                c2.caption("The last install did not finish: see " + tools._log(x["key"]))


def page_setup() -> None:
    ui.title("Set up this computer", "What running the nf-core pipelines needs here, checked one by one. Install "
             "puts the missing pieces in your own folder (" + tools.home() + "): no administrator rights needed. "
             "Analysing results that already exist needs none of this.")
    if st.button("Check again", key="setup_check"):
        _refresh()
    _checklist()
    st.caption("Downloads come from the official sources: get.nextflow.io (Nextflow with its own Java), conda-forge "
               "(Miniforge), the nf-core repositories, the Kraken2 index collection (genome-idx.s3.amazonaws.com) and "
               "NCBI. The pipelines download their own step software on the first run.")
    ui.link("prepare", "Next: run the pipelines")
