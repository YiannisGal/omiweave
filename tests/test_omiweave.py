"""Fast tests on the synthetic demo dataset (runs in ~1 min)."""
import json
import os
import warnings

import numpy as np
import pandas as pd
import pytest

warnings.filterwarnings("ignore")

from omiweave.config import load_config, validate_config  # noqa: E402
from omiweave.demo import make_demo  # noqa: E402
from omiweave.model import build_project, layer_frame, load_project, save_project  # noqa: E402
from omiweave.taxonomy import label_at_rank, parse_taxonomy_string, taxonomy_table  # noqa: E402


@pytest.fixture(scope="session")
def demo(tmp_path_factory):
    d = tmp_path_factory.mktemp("demo")
    cfg = make_demo(str(d))
    return cfg, build_project(load_config(cfg))


def test_taxonomy_parsing():
    t = parse_taxonomy_string("d__Bacteria; p__Desulfobacterota; c__; o__X;f__;g__Desulfatiglans;s__")
    assert t["domain"] == "Bacteria" and t["class"] is None and t["genus"] == "Desulfatiglans"
    m = parse_taxonomy_string("k__Archaea|p__Halobacteriota|c__Methanosarcinia")
    assert m["phylum"] == "Halobacteriota"
    tab = taxonomy_table(pd.Series(["d__Bacteria;p__Chloroflexota;c__Anaerolineae", "Unassigned"], index=["a", "b"]))
    lab = label_at_rank(tab, "genus")
    assert lab["a"] == "Anaerolineae (class) unclassified" and lab["b"] == "Unassigned"


def test_config_valid(demo):
    cfg, _ = demo
    errors, _ = validate_config(load_config(cfg))
    assert errors == []


def test_config_errors(tmp_path):
    p = tmp_path / "bad.yaml"
    p.write_text("samples: nope.tsv\nlayers:\n  x:\n    format: unknown\n    table: missing.tsv\n    omic: DNA\n")
    errors, _ = validate_config(load_config(str(p)))
    assert any("unknown format" in e for e in errors) and any("not found" in e for e in errors)


def test_build_all_formats(demo):
    _, m = demo
    assert set(m.mod) == {"amp16s_ont", "amp16s_illumina", "mg_taxa", "mags", "mags_ko", "mg_ko", "mt_ko", "mp_ko"}
    assert m.mod["mt_ko"].n_obs == 12 and m.mod["mp_ko"].n_obs == 8
    assert "tree_newick" in m.mod["amp16s_illumina"].uns
    assert m.mod["mags"].var["Completeness"].notna().all()
    assert m.mod["mags"].var["genus"].notna().all()
    assert not any(v.startswith("REV") for v in m.mod["mp_ko"].var_names)   # MaxQuant reverse hits removed
    assert m.mod["mt_ko"].var_names.str.startswith("K").all()               # genes aggregated to KO
    assert m.mod["amp16s_ont"].uns["omiweave"]["platform"] == "ONT"


def test_roundtrip(demo, tmp_path):
    _, m = demo
    p = str(tmp_path / "p.h5mu")
    save_project(m, p)
    m2 = load_project(p)
    a, b = layer_frame(m, "amp16s_illumina"), layer_frame(m2, "amp16s_illumina")
    assert np.allclose(a.to_numpy(), b.loc[a.index, a.columns].to_numpy())


def test_individual_analyses(demo):
    from omiweave.analysis import composition as comp, diversity, environment, integration
    _, m = demo
    r = diversity.alpha(m, "amp16s_illumina", "zone", ["depth_cm"])
    assert {"shannon", "chao1", "faith_pd"} <= set(r.tables["alpha_diversity"].columns)
    r = diversity.beta(m, "amp16s_illumina", ["braycurtis", "aitchison"], "zone", permutations=99)
    perm = r.tables["permanova"]
    assert (perm[perm["comparison"] == "all groups"]["p_permanova"] < 0.05).all()   # zones are simulated to differ
    r = comp.differential(m, "mg_taxa", "zone", method="ancombc")
    assert "ancombc" in r.tables
    r = environment.environment(m, "amp16s_ont", ["depth_cm", "sulfate_mM"], permutations=99)
    assert r.tables["mantel"].set_index("variable").loc["depth_cm", "mantel_r"] > 0.8
    r = integration.method_comparison(m, "amp16s_ont", "amp16s_illumina")
    pt = r.tables["per_taxon"]
    from omiweave.taxonomy import harmonise_name
    arch = [harmonise_name(a) for a in ["Methanosarcina", "Methanococcoides", "Lokiarchaeia_g"]]   # names harmonised across layers
    assert (pt.loc[arch, "log2_ratio_b_over_a"] < 0).all()     # simulated primer bias against archaea is recovered
    r = integration.activity(m)
    s = r.tables["RNA_over_DNA_summary_mt_ko_vs_mg_ko"]
    assert s.loc["K00394", "median_log2_ratio"] > s.loc["K01895", "median_log2_ratio"]   # simulated up-regulation of aprA


def test_full_run_and_report(demo, tmp_path):
    from omiweave.pipeline import run_all
    from omiweave.report import build_report
    _, m = demo
    out = str(tmp_path / "res")
    idx = run_all(m, out)
    failed = [(e["analysis"], e["tag"], e.get("error")) for e in idx if e["status"] == "failed"]
    assert failed == []
    html = build_report(m, out)
    assert os.path.getsize(html) > 50_000
    assert json.load(open(os.path.join(out, "results_index.json"), encoding="utf-8"))
