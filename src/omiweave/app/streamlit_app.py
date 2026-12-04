"""OmiWeave web app (Streamlit). Start with:  omiweave app
The pages call the same analysis functions as the CLI and the pipeline; nothing is computed
differently here. Layout and look: app/ui.py; pages: app/pages.py."""
from __future__ import annotations

import os
import sys
import warnings

import streamlit as st

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from omiweave.app import home_page, pages, prepare_page, setup_page, ui, wizard_page  # noqa: E402

st.set_page_config(page_title="OmiWeave", page_icon=ui.BRAND_MARK, layout="wide", initial_sidebar_state="expanded")
st.logo(ui.BRAND_LOGO, icon_image=ui.BRAND_MARK, size="large")
ui.inject_css()

P = {
    "home": st.Page(home_page.page_home, title="Home", url_path="home", default=True),
    "open": st.Page(pages.page_open, title="Open a project", url_path="open"),
    "new": st.Page(wizard_page.page_new, title="New project", url_path="new"),
    "prepare": st.Page(prepare_page.page_prepare, title="Run the pipelines", url_path="pipelines"),
    "setup": st.Page(setup_page.page_setup, title="Set up this computer", url_path="setup"),
    "guide": st.Page(pages.page_guide, title="Guide", url_path="guide"),
    "overview": st.Page(pages.page_overview, title="Overview", url_path="overview"),
    "results": st.Page(pages.page_results, title="Results", url_path="results"),
    "explore": st.Page(pages.page_explore, title="Explore a layer", url_path="explore"),
    "networks": st.Page(pages.page_networks, title="Networks", url_path="networks"),
    "integration": st.Page(pages.page_integration, title="Integration", url_path="integration"),
}
st.session_state["_pages"] = P
pages.open_from_env()
ui.keep_widget_state()
nav = st.navigation({"Start": [P["home"], P["open"], P["new"], P["prepare"], P["setup"], P["guide"]],
                     "Project": [P["overview"], P["results"]],
                     "Analyse": [P["explore"], P["networks"], P["integration"]]})
pages.sidebar_settings()
ui.safely(nav.run)
