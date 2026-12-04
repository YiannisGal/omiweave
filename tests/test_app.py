"""The web app: every page renders without exceptions on the demo project (Streamlit AppTest)."""
import sys
import warnings

import pytest

warnings.filterwarnings("ignore")
st_testing = pytest.importorskip("streamlit.testing.v1")


def _page(name: str, results_dir: str | None = None):
    import tempfile
    import streamlit as st
    from omiweave.app import pages, ui
    from omiweave.config import load_config
    from omiweave.demo import make_demo
    from omiweave.model import build_project
    if "mdata" not in st.session_state:
        st.session_state["mdata"] = build_project(load_config(make_demo(tempfile.mkdtemp())))
        st.session_state["results_dir"] = results_dir
    st.session_state["_pages"] = {}
    ui.inject_css()
    pages.sidebar_settings()
    getattr(pages, name)()


@pytest.fixture(scope="module")
def results_dir(tmp_path_factory):
    from omiweave.config import load_config
    from omiweave.demo import make_demo
    from omiweave.model import build_project, save_project
    from omiweave.pipeline import run_all
    d = tmp_path_factory.mktemp("appres")
    m = build_project(load_config(make_demo(str(d / "demo"))))
    out = d / "res"
    run_all(m, str(out), only=["composition", "beta", "network"])
    save_project(m, str(out / "project.h5mu"))
    return str(out)


@pytest.mark.parametrize("name", ["page_overview", "page_explore", "page_networks", "page_integration"])
def test_pages_render(name):
    at = st_testing.AppTest.from_function(_page, args=(name,), default_timeout=180)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    assert at.markdown, "page rendered nothing"


def test_results_page_reads_folder(results_dir):
    at = st_testing.AppTest.from_function(_page, args=("page_results", results_dir), default_timeout=180)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    assert any("Composition" in m.value for m in at.markdown)


def test_network_page_builds(results_dir):
    at = st_testing.AppTest.from_function(_page, args=("page_networks",), default_timeout=180)
    at.run()
    [b for b in at.button if b.label == "Build network"][0].click().run()
    assert not at.exception, [e.value for e in at.exception]
    assert any("attraction" in m.value for m in at.markdown)


def test_open_folder_finds_project(results_dir):
    from omiweave.app.pages import _find_project
    h5, res = _find_project(results_dir)
    assert h5.endswith("project.h5mu") and res == results_dir


def _plain(name: str):
    import streamlit as st
    from omiweave.app import pages, ui, wizard_page  # noqa: F401
    st.session_state["_pages"] = {}
    ui.inject_css()
    fn = getattr(wizard_page, name) if name == "page_new" else getattr(pages, name)
    fn()


def test_open_and_guide_pages_without_project():
    for name in ["page_open", "page_guide"]:
        at = st_testing.AppTest.from_function(_plain, args=(name,), default_timeout=120)
        at.run()
        assert not at.exception, [e.value for e in at.exception]
    assert any("Words you will meet" in str(p.options) for p in at.get("button_group")) or at.markdown


def test_guide_docs_copy_is_current():
    import os
    from omiweave.guide import render
    docs = os.path.join(os.path.dirname(__file__), "..", "docs", "guide.md")
    assert open(docs, encoding="utf-8").read() == render(), "docs/guide.md is stale: python -m omiweave.guide > docs/guide.md"


def test_wizard_end_to_end(tmp_path):
    """New project from the gut demo files given as paths: samples, two layers, settings, run."""
    from omiweave.demo import write_demo
    src = tmp_path / "files"
    write_demo(str(src), "gut")
    folder = tmp_path / "proj"
    at = st_testing.AppTest.from_function(_plain, args=("page_new",), default_timeout=300)
    at.run()
    at.text_input(key="wz_name").input("cohort test").run()
    at.text_input(key="wz_folder_cohort_test").set_value(str(folder)).run()
    [b for b in at.button if b.label == "Next"][0].click().run()
    # step 2: sample table by path
    at.radio(key="wz_samples_how").set_value("Path on this computer").run()
    at.text_input(key="wz_samples_path").input(str(src / "samples.tsv")).run()
    assert not at.exception, [e.value for e in at.exception]
    assert at.selectbox(key="wz_id").value == "sample_id"
    at.multiselect(key="wz_groups").set_value(["diagnosis"]).run()
    at.selectbox(key="wz_strata").set_value("subject").run()
    [b for b in at.button if b.label == "Next"][0].click().run()
    # step 3: two layers, format detected from the file
    for i, (fname, extra) in enumerate([("asv_table.tsv", "asv_taxonomy.tsv"), ("metaphlan_merged.tsv", None)]):
        at.radio(key=f"wz_l{i}_table_how").set_value("Path on this computer").run()
        at.text_input(key=f"wz_l{i}_table_path").input(str(src / fname)).run()
        if extra:
            at.radio(key=f"wz_l{i}_amplicon_table_taxonomy_how").set_value("Path on this computer").run()
            at.text_input(key=f"wz_l{i}_amplicon_table_taxonomy_path").input(str(src / extra)).run()
        [b for b in at.button if b.label == "Check and add this layer"][0].click().run()
        assert not at.exception, [e.value for e in at.exception]
        assert not at.error, [e.value for e in at.error]
        assert any("samples matched" in s.value for s in at.success), "check message not shown (ST-014 G3)"
    assert set(at.session_state["wz"]["layers"]) == {"amplicon", "mg_taxa"}
    assert at.session_state["wz"]["layers"]["amplicon"]["check"]["n_samples"] == 48
    [b for b in at.button if b.label == "Next"][0].click().run()
    at.toggle(key="wz_net").set_value(False).run()
    [b for b in at.button if b.label == "Next"][0].click().run()
    assert not at.error, [e.value for e in at.error]
    [b for b in at.button if b.label.startswith("Build the project")][0].click().run()
    assert not at.exception, [e.value for e in at.exception]
    assert not at.error, [e.value for e in at.error]
    assert (folder / "omiweave.yaml").exists() and (folder / "results" / "omiweave_report.html").exists()
    assert any("analyses done" in s.value for s in at.success)
    from omiweave.config import load_config
    cfg = load_config(str(folder / "omiweave.yaml"))
    assert cfg.analysis["strata"] == "subject" and cfg.groups == ["diagnosis"]
    assert cfg.analysis["permutations"] == 199 and cfg.analysis["mofa"] is False   # quick first look (default)


def test_wizard_adds_layers_from_pipeline_folder(tmp_path):
    """D-033: step 3 finds the layers of a pipeline results folder and adds the ticked ones."""
    import shutil
    from omiweave.demo import write_demo
    src = tmp_path / "files"
    write_demo(str(src), "gut")
    res = tmp_path / "results"
    (res / "qiime2/abundance_tables").mkdir(parents=True)
    (res / "qiime2/taxonomy").mkdir(parents=True)
    (res / "metaphlan").mkdir()
    shutil.copy(src / "asv_table.tsv", res / "qiime2/abundance_tables/feature-table.tsv")
    shutil.copy(src / "asv_taxonomy.tsv", res / "qiime2/taxonomy/taxonomy.tsv")
    shutil.copy(src / "metaphlan_merged.tsv", res / "metaphlan/metaphlan_mpa_combined_reports.txt")
    at = st_testing.AppTest.from_function(_plain, args=("page_new",), default_timeout=300)
    at.run()
    at.text_input(key="wz_name").input("scan test").run()
    at.text_input(key="wz_folder_scan_test").set_value(str(tmp_path / "proj")).run()
    [b for b in at.button if b.label == "Next"][0].click().run()
    at.radio(key="wz_samples_how").set_value("Path on this computer").run()
    at.text_input(key="wz_samples_path").input(str(src / "samples.tsv")).run()
    [b for b in at.button if b.label == "Next"][0].click().run()
    at.text_input(key="wz_scan_dir").input(str(res)).run()
    assert not at.exception, [e.value for e in at.exception]
    [b for b in at.button if b.label == "Check and add the ticked layers"][0].click().run()
    assert not at.exception, [e.value for e in at.exception]
    layers = at.session_state["wz"]["layers"]
    assert {"amplicon", "metaphlan_mpa"} <= set(layers), list(layers)
    assert layers["amplicon"]["check"]["n_samples"] == 48


def _prepare_page():
    import streamlit as st
    from omiweave.app import prepare_page, ui
    st.session_state["_pages"] = {}
    ui.inject_css()
    prepare_page.page_prepare()


def test_prepare_page_writes_runs(tmp_path):
    """D-038: the page adds a folder of reads, takes the primers and writes the ampliseq run folder."""
    import os
    reads = tmp_path / "fastq"
    reads.mkdir()
    for s in ("A1", "B2"):
        for r in ("R1", "R2"):
            (reads / f"{s}_{r}_001.fastq.gz").write_bytes(b"")
    at = st_testing.AppTest.from_function(_prepare_page, default_timeout=120)
    at.run()
    at.text_input(key="pp_folder").input(str(reads)).run()
    [b for b in at.button if b.label == "Add these reads"][0].click().run()
    assert not at.exception, [e.value for e in at.exception]
    assert list(at.session_state["pp_reads"]["sample"]) == ["A1", "B2"]
    at.text_input(key="pp_out").input(str(tmp_path / "runs")).run()
    at.text_input(key="pp_pf").input("GTGYCAGCMGCCGCGGTAA").run()
    at.text_input(key="pp_pr").input("GGACTACNVGGGTWTCTAAT").run()
    [b for b in at.button if b.label == "Write the run folders"][0].click().run()
    assert not at.exception, [e.value for e in at.exception]
    assert os.path.exists(tmp_path / "runs/runs/ampliseq/run.sh"), at.session_state["pp_error"]
    assert os.path.exists(tmp_path / "runs/samples.tsv")             # made from the reads: no sample table given
    assert any("run folder" in s.value for s in at.success)


def test_browse_picks_folder_and_file(tmp_path):
    """Browse: open a subfolder, go up, use a folder; pick a file filtered by extension."""
    (tmp_path / "runs" / "deep").mkdir(parents=True)
    (tmp_path / "samples.tsv").write_text("x\n")
    (tmp_path / "notes.md").write_text("x\n")
    at = st_testing.AppTest.from_function(_prepare_page, default_timeout=120)
    at.run()
    at.text_input(key="pp_out").input(str(tmp_path / "missing" / "new")).run()   # nearest existing parent
    at.button(key="pp_out__btn").click().run()
    assert at.session_state["pp_out__cwd"] == str(tmp_path)
    at.selectbox(key="pp_out__nav").select("runs/").run()
    at.selectbox(key="pp_out__nav").select("deep/").run()
    at.selectbox(key="pp_out__nav").select("⬆ Parent folder").run()
    at.button(key="pp_out__used").click().run()
    assert at.text_input(key="pp_out").value == str(tmp_path / "runs")
    at.text_input(key="pp_samples").input(str(tmp_path)).run()
    at.button(key="pp_samples__btn").click().run()
    assert at.selectbox(key="pp_samples__file").options == ["samples.tsv"]
    at.selectbox(key="pp_samples__file").select("samples.tsv").run()
    at.button(key="pp_samples__usef").click().run()
    assert at.text_input(key="pp_samples").value == str(tmp_path / "samples.tsv")
    assert not at.exception, [e.value for e in at.exception]


def _home_then_results():
    import streamlit as st
    from omiweave.app import home_page, pages, ui
    st.session_state["_pages"] = {}
    ui.inject_css()
    if st.session_state.get("mdata") is None:
        home_page.page_home()
    else:
        pages.page_results()


def test_home_opens_demo_and_results_run_in_app():
    """Home: the demo card opens a project; Results without a results folder offers 'Run every analysis',
    which computes every analysis in the app and then shows them."""
    import os
    at = st_testing.AppTest.from_function(_home_then_results, default_timeout=300)
    at.run()
    assert [h.value for h in at.markdown if "Where are your data" in h.value]
    at.radio(key="home_demo_which").set_value("gut").run()
    [b for b in at.button if b.label == "Open the demo"][0].click().run()
    assert not at.exception, [e.value for e in at.exception]
    assert at.session_state["mdata"] is not None and at.session_state["results_dir"] is None
    at.run()                                  # the app switches to another page here; the test shows Results
    [b for b in at.button if b.label == "Run every analysis"][0].click().run()
    assert not at.exception, [e.value for e in at.exception]
    res = at.session_state["results_dir"]
    assert res and os.path.exists(os.path.join(res, "results_index.json"))
    assert [s for s in at.selectbox if s.label == "Analysis"]


def test_layer_descriptions_in_plain_words():
    from omiweave.app.ui import analysis_name, describe_layer
    assert describe_layer({"assay": "amplicon", "marker": "16S", "platform": "ONT"}) == "16S amplicons (ONT)"
    assert describe_layer({"assay": "metatranscriptome", "feature_type": "function", "platform": "Illumina"}) == \
        "Metatranscriptome functions (Illumina)"
    assert describe_layer({"assay": "metaproteome", "feature_type": "protein", "platform": "MS"}) == "Metaproteome proteins (MS)"
    assert analysis_name("alpha") == "Alpha diversity" and analysis_name("new_thing") == "New thing"


def test_progress_panel_reads_status_log_and_trace(tmp_path):
    """D-045: progress of an unattended run from status.json, the pipeline's plain log (tasks started) and its
    trace file (tasks finished); the page shows one bar per pipeline and one for the analyses."""
    import json
    from omiweave.auto import progress
    out = tmp_path / "auto"
    (out / "runs/mag").mkdir(parents=True)
    (out / "runs/ampliseq").mkdir(parents=True)
    json.dump({"started": "2026-12-04T12:00:00", "phase": "pipelines",
               "runs": {"ampliseq": {"state": "done", "log": str(out / "runs/ampliseq/pipeline.log")},
                        "mag": {"state": "running", "log": str(out / "runs/mag/pipeline.log")}},
               "analysis_progress": None, "analyses": None, "finished": None, "notes": []},
              open(out / "status.json", "w"))
    (out / "runs/mag/pipeline.log").write_text(
        "".join(f"[ab/{i:06d}] Submitted process > NFCORE_MAG:MAG:STEP_{i} (S1)\n" for i in range(6))
        + "".join(f"[PROCESS ab/{i:06d}] NFCORE_MAG:MAG:STEP_{i} (S1)\n" for i in range(6, 8))   # newer log format
        + "[PROCESS ab/000007] NFCORE_MAG:MAG:STEP_7 (S1)\n")                                   # same task twice
    (out / "runs/mag/trace_20261204_120000.txt").write_text(
        "task_id\thash\tstatus\n" + "".join(f"{i}\tab/{i}\t{'COMPLETED' if i < 5 else 'FAILED'}\n" for i in range(6)))
    p = progress(str(out))
    mag = [r for r in p["runs"] if r["name"] == "mag"][0]
    # done = every finished trace row (completed, cached or failed), started = unique task hashes (ST-029 G2)
    assert (mag["done"], mag["started"]) == (6, 8) and mag["current"].startswith("NFCORE_MAG:MAG:STEP_7")
    assert abs(p["overall"] - (1 + 6 / 8 + 0) / 3) < 1e-9

    at = st_testing.AppTest.from_function(_prepare_page, default_timeout=60)
    at.session_state["pp_auto_dir"] = str(out)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    texts = [x.proto.text for x in at.get("progress")]
    assert any("mag: 6 of 8 tasks" in t for t in texts) and any("ampliseq: done" in t for t in texts), texts


@pytest.mark.skipif(sys.platform == "win32", reason="the pipelines and their installers need Linux or macOS (WSL)")
def test_setup_checklist_and_installs(tmp_path, monkeypatch):
    """D-045: tools are found in ~/.omiweave/bin, the downloaded database is offered as the taxprofiler sheet,
    'needed' lists what to install in a working order, installs run in the background (dry run here) and the
    Setup page shows the checklist and starts 'Install everything needed'."""
    import os
    import time
    from omiweave import tools
    monkeypatch.setenv("OMIWEAVE_HOME", str(tmp_path / "ow"))
    monkeypatch.setenv("OMIWEAVE_INSTALL_DRYRUN", "1")
    monkeypatch.setenv("NXF_HOME", str(tmp_path / "nxf"))         # not the machine's own pipelines (ST-032 N2)
    monkeypatch.setenv("PATH", "/usr/bin:/bin")                    # no nextflow or conda from the system
    for f in ("_docker", "_singularity", "_conda"):                # a computer without any engine (CI has Docker)
        monkeypatch.setattr(tools, f, lambda: (False, "not installed"))
    rows = {r["key"]: r for r in tools.check_all()}
    assert not rows["nextflow"]["ok"] and not tools.ready(list(rows.values()))
    assert tools.needed(list(rows.values()))[:2] == ["nextflow", "conda"]
    # a Nextflow in OmiWeave's own bin folder is found and used
    os.makedirs(tools.bin_dir())
    nf = os.path.join(tools.bin_dir(), "nextflow")
    open(nf, "w").write("#!/bin/sh\necho '      version 26.10.5 build 1234'\n")
    os.chmod(nf, 0o755)
    ok, detail = tools.items()[2].check()
    assert ok and "26.10.5" in detail
    assert tools.env()["PATH"].split(os.pathsep)[0] == tools.bin_dir()
    # the database counts only when the archive and the sheet are there
    os.makedirs(tools.db_dir())
    open(os.path.join(tools.db_dir(), f"{tools.K2_NAME}.tar.gz"), "w").write("x")
    assert tools.databases_sheet() is None
    open(os.path.join(tools.db_dir(), "taxprofiler_databases.csv"), "w").write("tool,db_name,db_params,db_path\n")
    assert tools.databases_sheet().endswith("taxprofiler_databases.csv")
    by_key = {i.key: i for i in tools.items()}
    k2 = [i for k, i in by_key.items() if "kraken" in k][0].script
    assert "bracken,k2std8" in k2 and "\\nkraken2," not in k2        # one Bracken row: no duplicate layer (ST-029 G3)
    assert f"NXF_VER={tools.NXF_VER}" in by_key["nextflow"].script     # the tested Nextflow (G6)
    # a dry-run install writes its script to the log and finishes
    tools.install("taxdump")
    for _ in range(50):
        if not tools.installing("taxdump"):
            break
        time.sleep(0.1)
    assert TAXDUMP_URL_IN(tools.log_tail("taxdump", 2000))
    at = st_testing.AppTest.from_function(_setup_page, default_timeout=60)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    labels = [b.label for b in at.button]
    assert "Install everything needed" in labels and labels.count("Install") >= 2
    [b for b in at.button if b.label == "Install everything needed"][0].click().run()
    assert not at.exception, [e.value for e in at.exception]
    time.sleep(0.5)
    assert "nf-core/ampliseq" in tools.log_tail("all", 5000)        # conda and pipelines were scheduled


def TAXDUMP_URL_IN(text: str) -> bool:
    from omiweave.tools import TAXDUMP_URL
    return TAXDUMP_URL in text


def _setup_page():
    import streamlit as st
    from omiweave.app import setup_page, ui
    st.session_state["_pages"] = {}
    ui.inject_css()
    setup_page.page_setup()


def test_results_are_kept_between_clicks():
    """GUI optimisation: a computed result is kept for the session. A rerun with the same settings does not
    recompute it, a result behind a button stays after the next interaction, and changing a setting asks to
    compute again instead of showing an outdated result."""
    import time
    at = st_testing.AppTest.from_function(_page, args=("page_explore",), default_timeout=120)
    at.run()
    at.segmented_control(key="explore_what").set_value("Beta diversity").run()
    assert not [m for m in at.markdown if "Bray" in m.value or "PERMANOVA" in m.value]
    [b for b in at.button if b.label == "Compute beta diversity"][0].click().run()
    assert not at.exception, [e.value for e in at.exception]
    n_kept = len(at.session_state["_results"])
    t = time.time()
    at.run()                                         # any other interaction: the result is still there, not recomputed
    assert time.time() - t < 5
    assert len(at.session_state["_results"]) == n_kept
    assert [e for e in at.expander if e.label.startswith("Tables")]   # the result's tables are still shown
    [w for w in at.multiselect if w.label == "Distances"][0].set_value(["jaccard"]).run()
    assert [c for c in at.caption if "settings changed" in c.value]


def test_integration_concordance_stays():
    at = st_testing.AppTest.from_function(_page, args=("page_integration",), default_timeout=120)
    at.run()
    [b for b in at.button if b.label == "Compare layers"][0].click().run()
    assert not at.exception, [e.value for e in at.exception]
    at.run()
    assert [e for e in at.expander if e.label.startswith("Tables")]


def _switching(name: str):
    """Like the app: widget values kept across pages, then the page chosen in session state."""
    import tempfile
    import streamlit as st
    from omiweave.app import pages, ui
    from omiweave.config import load_config
    from omiweave.demo import make_demo
    from omiweave.model import build_project
    if "mdata" not in st.session_state:
        st.session_state["mdata"] = build_project(load_config(make_demo(tempfile.mkdtemp())))
        st.session_state["results_dir"] = None
    st.session_state["_pages"] = {}
    ui.keep_widget_state()
    ui.inject_css()
    pages.sidebar_settings()
    getattr(pages, st.session_state.get("_which", name))()


def test_going_back_keeps_choices_and_does_not_recompute():
    """Ioannis: going to another page and back must not run the analysis again. The choices (analysis, test,
    sliders) are kept and the kept result is shown."""
    import time
    at = st_testing.AppTest.from_function(_switching, args=("page_explore",), default_timeout=120)
    at.run()
    at.segmented_control(key="explore_what").set_value("Differential abundance").run()
    me = [k for k in at.session_state["_results"]]
    method_key = [w.key for w in at.segmented_control if w.label == "Test"][0]
    at.segmented_control(key=method_key).set_value("kruskal").run()
    assert not at.exception, [e.value for e in at.exception]
    kept = dict(at.session_state["_results"])
    at.session_state["_which"] = "page_overview"
    at.run()                                         # another page: Explore's controls are not shown
    at.session_state["_which"] = "page_explore"
    t = time.time()
    at.run()                                         # back
    assert time.time() - t < 3
    assert at.segmented_control(key="explore_what").value == "Differential abundance"
    assert at.segmented_control(key=method_key).value == "kruskal"
    assert set(at.session_state["_results"]) == set(kept)          # nothing new computed
    assert me                                                        # (composition was computed on the first view)


def test_wrong_files_are_explained_and_removable(tmp_path):
    """Ioannis: a wrong file must not break the page; say what is wrong, what is needed, and let it be removed."""
    png = tmp_path / "photo.png"
    png.write_bytes(b"\x89PNG\r\n\x1a\n" + b"\x00" * 64)
    fasta = tmp_path / "reads.fasta"
    fasta.write_text(">s1\nACGT\n")
    at = st_testing.AppTest.from_function(_plain, args=("page_new",), default_timeout=120)
    at.run()
    at.text_input(key="wz_name").input("bad files").run()
    at.text_input(key="wz_folder_bad_files").set_value(str(tmp_path / "proj")).run()
    [b for b in at.button if b.label == "Next"][0].click().run()
    at.radio(key="wz_samples_how").set_value("Path on this computer").run()
    at.text_input(key="wz_samples_path").input(str(png)).run()
    assert not at.exception, [e.value for e in at.exception]
    assert any("image or a PDF" in e.value for e in at.error)
    assert any("What is needed" in m.value for m in at.markdown)
    [b for b in at.button if b.label == "Remove this file"][0].click().run()
    assert at.text_input(key="wz_samples_path").value == ""
    assert not at.error
    at.text_input(key="wz_samples_path").input(str(fasta)).run()
    assert any("sequence file (FASTA)" in e.value for e in at.error)
    assert not at.exception


def test_page_error_is_contained():
    """Anything unexpected on a page becomes a message with 'Start this page again', not a broken app."""
    at = st_testing.AppTest.from_function(_broken_page, default_timeout=30)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    assert any("Something went wrong on this page" in e.value for e in at.error)
    assert [b for b in at.button if b.label == "Start this page again"]


def _broken_page():
    from omiweave.app import ui

    def page():
        raise KeyError("a column that is not there")
    ui.safely(page)
