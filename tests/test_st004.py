"""Regression tests for the problems found on real data in ST-001, ST-002 and ST-003
(decisions D-012 to D-016). Each test builds a small synthetic input that reproduces the
shape of the real file and asserts the fixed behaviour."""
import gzip
import os
import time
import warnings

import numpy as np
import pandas as pd
import pytest

warnings.filterwarnings("ignore")

from omiweave.analysis import Skip  # noqa: E402
from omiweave.config import load_config, validate_config  # noqa: E402
from omiweave.io import readers  # noqa: E402
from omiweave.model import build_project, layer_frame, load_project, sample_table, save_project  # noqa: E402
from omiweave.taxonomy import label_at_rank, strip_gtdb_suffix, taxonomy_table  # noqa: E402


def _tsv(df, path, index=True):
    df.to_csv(path, sep="\t", index=index)
    return str(path)


# ----------------------------------------------------------------------- taxonomy (D-013)
def test_placeholders_take_deepest_assigned_rank():
    lineages = pd.Series({
        "otu_bathy": "d__Archaea;p__Thermoproteota;c__Bathyarchaeia;o__Incertae_Sedis;f__Incertae_Sedis;g__Incertae_Sedis",
        "otu_uncult": "d__Bacteria;p__Chloroflexi;c__Anaerolineae;o__Anaerolineales;f__Anaerolineaceae;g__uncultured",
        "its_unite": "k__Fungi;p__Ascomycota;c__Ascomycota_cls_Incertae_sedis;o__Ascomycota_ord_Incertae_sedis;"
                     "f__Ascomycota_fam_Incertae_sedis;g__Ascomycota_gen_Incertae_sedis",
        "real": "d__Bacteria;p__Desulfobacterota;c__Desulfobacteria;o__Desulfobacterales;f__Desulfosarcinaceae;g__Desulfosarcina",
        "domain_only": "d__Bacteria;p__;c__",
    })
    lab = label_at_rank(taxonomy_table(lineages), "genus")
    assert lab["otu_bathy"] == "Bathyarchaeia (class) unclassified"
    assert lab["otu_uncult"] == "Anaerolineaceae (family) unclassified"
    assert lab["its_unite"] == "Ascomycota (phylum) unclassified"
    assert lab["real"] == "Desulfosarcina"
    assert lab["domain_only"] == "Unassigned"
    assert strip_gtdb_suffix("Clostridium_J") == "Clostridium"
    assert strip_gtdb_suffix("Bacillus_A paranthracis") == "Bacillus paranthracis"
    assert strip_gtdb_suffix("Candidatus_Bathyarchaeia") == "Candidatus_Bathyarchaeia"


# ----------------------------------------------------------------------------- readers
def test_emu_empty_genus_estimated_counts_and_h5mu(tmp_path):
    """ST-003 A1 + C3: rows with an empty genus, a fully empty row, EM fractional counts."""
    emu = pd.DataFrame({
        "genus": ["Desulfosarcina", None, None, None],
        "family": ["Desulfosarcinaceae", "Anaerolineaceae", None, None],
        "order": ["Desulfobacterales", "Anaerolineales", "Bradymonadales", None],
        "class": [None, "Anaerolineae", "Deltaproteobacteria", None],
        "phylum": ["Desulfobacterota", "Chloroflexi", "Proteobacteria", None],
        "superkingdom": ["Bacteria"] * 3 + [None],
        "barcode01": [120.4, 30.2, 0.0003, 50.0],
        "barcode02": [80.0, 1e-39, 1.9, 10.0],
    })
    p = _tsv(emu, tmp_path / "emu-combined-genus-counts.tsv", index=False)
    imp = readers.read_emu(p)
    assert imp.kind == "estimated_counts"
    assert set(imp.values.index) == {"Desulfosarcina", "Anaerolineaceae (family) unclassified",
                                     "Bradymonadales (order) unclassified", "Unassigned"}
    assert imp.values.loc["Anaerolineaceae (family) unclassified", "barcode02"] == 0       # 1e-39 < 1 read
    assert imp.values.loc["Bradymonadales (order) unclassified", "barcode02"] == 1.9
    assert imp.var.index.name is None
    # the whole project must write and read back (the build blocker in ST-003)
    _tsv(pd.DataFrame({"sample_id": ["barcode01", "barcode02"], "x": [1.0, 2.0]}), tmp_path / "s.tsv", index=False)
    (tmp_path / "p.yaml").write_text("samples: s.tsv\nlayers:\n  ont:\n    format: emu\n    table: emu-combined-genus-counts.tsv\n"
                                     "    omic: DNA\n    assay: amplicon\n    platform: ONT\n    read_type: long\n")
    m = build_project(load_config(str(tmp_path / "p.yaml")))
    save_project(m, str(tmp_path / "p.h5mu"))
    assert load_project(str(tmp_path / "p.h5mu")).mod["ont"].n_vars == 4


def test_coverm_per_sample_files_lists_and_mapped_fraction(tmp_path):
    """ST-001 A2/A3, ST-003 C4: one CoverM file per sample, GTDB-Tk bac120 + ar53, a MAG missing in CheckM2."""
    for name, rel, unm in [("sed_reads.fastq.gz", [2.0, 1.0, 1.1], 95.9), ("liq_reads.fastq.gz", [20.0, 18.0, 10.1], 51.9)]:
        _tsv(pd.DataFrame({"Genome": ["unmapped", "bin_1", "bin_2", "bin_3"],
                           f"{name} Relative Abundance (%)": [unm] + rel,
                           f"{name} Mean": [np.nan, 1.0, 2.0, 3.0]}), tmp_path / f"{name[:3]}_vs_all.tsv", index=False)
    _tsv(pd.DataFrame({"user_genome": ["bin_1", "bin_2"], "classification": [
        "d__Bacteria;p__Bacillota;c__Clostridia;o__Clostridiales;f__Clostridiaceae;g__Clostridium_J;s__",
        "d__Bacteria;p__Desulfobacterota;c__Desulfobacteria;o__Desulfobacterales;f__Desulfosarcinaceae;g__Desulfosarcina;s__"]}),
        tmp_path / "gtdbtk.bac120.summary.tsv", index=False)
    _tsv(pd.DataFrame({"user_genome": ["bin_3"], "classification": [
        "d__Archaea;p__Thermoproteota;c__Bathyarchaeia;o__B26-1;f__;g__;s__"]}), tmp_path / "gtdbtk.ar53.summary.tsv", index=False)
    _tsv(pd.DataFrame({"Name": ["bin_1", "bin_3"], "Completeness": [95.0, 80.0], "Contamination": [1.0, 2.0]}),
         tmp_path / "quality_report.tsv", index=False)
    imp = readers.read_coverm([str(tmp_path / "sed_vs_all.tsv"), str(tmp_path / "liq_vs_all.tsv")],
                              checkm2=str(tmp_path / "quality_report.tsv"),
                              gtdbtk=[str(tmp_path / "gtdbtk.bac120.summary.tsv"), str(tmp_path / "gtdbtk.ar53.summary.tsv")])
    assert list(imp.values.columns) == ["sed_reads.fastq.gz", "liq_reads.fastq.gz"]
    assert "unmapped" not in imp.values.index
    assert imp.sample_info["mapped_fraction"].round(3).tolist() == [0.041, 0.481]
    assert imp.var.loc["bin_3", "class"] == "Bathyarchaeia" and imp.var.loc["bin_1", "genus"] == "Clostridium_J"
    assert any("without CheckM2" in n for n in imp.notes)


def test_metaphlan2_gz_with_sampleid_header(tmp_path):
    """ST-002 A1/A2: IBDMDB merged MetaPhlAn2 table, gzipped, '#SampleID' header, fractions."""
    p = tmp_path / "taxonomic_profiles.tsv.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("#SampleID\tS1\tS2\n"
                 "k__Bacteria\t1.0\t1.0\n"
                 "k__Bacteria|p__Firmicutes|c__Clostridia|o__Clostridiales|f__Ruminococcaceae|g__Faecalibacterium|s__Faecalibacterium_prausnitzii\t0.6\t0.1\n"
                 "k__Bacteria|p__Proteobacteria|c__Gammaproteobacteria|o__Enterobacterales|f__Enterobacteriaceae|g__Escherichia|s__Escherichia_coli\t0.4\t0.9\n")
    imp = readers.read_metaphlan(str(p))
    assert set(imp.values.index) == {"Faecalibacterium_prausnitzii", "Escherichia_coli"}
    assert imp.values.loc["Escherichia_coli", "S2"] == 0.9


def test_bracken_per_sample_files(tmp_path):
    """ST-001: workspace_2 has one Bracken file per sample (new_est_reads)."""
    for s, n in [("SED", [100, 50]), ("LIQ", [10, 500])]:
        _tsv(pd.DataFrame({"name": ["Desulfosarcina", "Clostridium"], "taxonomy_id": [1, 2], "taxonomy_lvl": ["G", "G"],
                           "kraken_assigned_reads": n, "added_reads": [0, 0], "new_est_reads": n,
                           "fraction_total_reads": [0.5, 0.5]}), tmp_path / f"{s}_bracken_G.tsv", index=False)
    imp = readers.read_bracken(str(tmp_path / "*_bracken_G.tsv"))
    assert sorted(imp.values.columns) == ["LIQ", "SED"]
    assert imp.values.loc["Clostridium", "LIQ"] == 500
    assert imp.var.loc["Clostridium", "genus"] == "Clostridium"


def test_genome_functions_from_ko_matrix_and_crosswalk(tmp_path):
    """ST-001/ST-003 A4: KOfam KO x MAG matrix instead of DRAM; working names -> curated IDs."""
    _tsv(pd.DataFrame({"KO": ["K00001", "K00002", "K00003"], "definition": ["a", "b", "c"],
                       "bin_1": [1, 0, 2], "bin_2": [0, 1, 1]}), tmp_path / "ko_matrix_counts.tsv", index=False)
    ko = readers.read_dram_genomes(str(tmp_path / "ko_matrix_counts.tsv"))
    assert list(ko.index) == ["bin_1", "bin_2"] and ko.loc["bin_1", "K00003"] == 2
    _tsv(pd.DataFrame({"Genome": ["bin_1", "bin_2"], "S1 Relative Abundance (%)": [60.0, 40.0],
                       "S2 Relative Abundance (%)": [10.0, 90.0]}), tmp_path / "coverm.tsv", index=False)
    _tsv(pd.DataFrame({"working": ["bin_1", "bin_2"], "curated": ["ETO_MAG_001", "ETO_MAG_002"]}), tmp_path / "xw.tsv", index=False)
    _tsv(pd.DataFrame({"sample_id": ["S1", "S2"]}), tmp_path / "s.tsv", index=False)
    (tmp_path / "p.yaml").write_text("samples: s.tsv\nlayers:\n  mags:\n    format: coverm\n    table: coverm.tsv\n"
                                     "    assay: mag\n    feature_type: genome\n    genome_functions: ko_matrix_counts.tsv\n"
                                     "    feature_map: xw.tsv\n")
    m = build_project(load_config(str(tmp_path / "p.yaml")))
    assert list(m.mod["mags"].var_names) == ["ETO_MAG_001", "ETO_MAG_002"]
    ko_layer = layer_frame(m, "mags_ko")
    assert ko_layer.loc["S1", "K00001"] == pytest.approx(0.6) and ko_layer.loc["S2", "K00003"] == pytest.approx(1.0)


def test_feature_table_split_drop_and_spectral_kind(tmp_path):
    """ST-002 A3: IBDMDB metaproteome 'ID: description' rows and an UNGROUPED row."""
    _tsv(pd.DataFrame({"Gene": ["UNGROUPED", "1.1.1.1: Alcohol dehydrogenase", "2.7.7.7: DNA polymerase"],
                       "S1": [1769, 4, 0], "S2": [1128, 0, 7], "S3": [900, 3, 3]}), tmp_path / "mpx.tsv", index=False)
    _tsv(pd.DataFrame({"sample_id": ["S1", "S2", "S3"]}), tmp_path / "s.tsv", index=False)
    (tmp_path / "p.yaml").write_text("samples: s.tsv\nlayers:\n  mpx:\n    format: feature_table\n    table: mpx.tsv\n"
                                     "    omic: protein\n    assay: metaproteome\n    feature_type: function\n    platform: MS\n"
                                     "    kind: spectral_counts\n    split_feature_id: ': '\n    drop_features: [UNGROUPED]\n")
    cfg = load_config(str(tmp_path / "p.yaml"))
    assert validate_config(cfg)[0] == []
    m = build_project(cfg)
    assert list(m.mod["mpx"].var_names) == ["1.1.1.1", "2.7.7.7"]
    assert m.mod["mpx"].uns["omiweave"]["kind"] == "spectral_counts"
    from omiweave.analysis import diversity
    r = diversity.alpha(m, "mpx")
    assert "chao1" not in r.tables["alpha_diversity"].columns


def test_samples_where_and_join(tmp_path):
    """ST-002 A4 (one metadata row per data type) and ST-003 A5 (geochemistry per slice)."""
    _tsv(pd.DataFrame({"External ID": ["A", "A", "B", "B"], "data_type": ["metagenomics", "proteomics"] * 2,
                       "slice": ["0-5", "0-5", "5-10", "5-10"]}), tmp_path / "meta.tsv", index=False)
    _tsv(pd.DataFrame({"slice": ["0\u20135", "5\u201310"], "sulfate_mM": [20.0, 12.0]}), tmp_path / "geo.tsv", index=False)  # en-dash
    _tsv(pd.DataFrame({"f": ["x", "y"], "A": [1, 2], "B": [3, 4]}), tmp_path / "t.tsv", index=False)
    (tmp_path / "p.yaml").write_text(
        "samples:\n  table: meta.tsv\n  id: External ID\n  where: {data_type: metagenomics}\n"
        "  join:\n    - {table: geo.tsv, on: slice}\nlayers:\n  t:\n    format: feature_table\n    table: t.tsv\n")
    cfg = load_config(str(tmp_path / "p.yaml"))
    assert validate_config(cfg)[0] == []
    st = sample_table(build_project(cfg))
    assert st.loc["B", "sulfate_mM"] == 12.0 and len(st) == 2


# ------------------------------------------------- a sediment-core-shaped project (ST-003)
SLICES = ["0-5", "5-10", "10-15", "15-20", "20-25", "25-30"]


@pytest.fixture(scope="module")
def core_project(tmp_path_factory):
    """6 slices x 5 replicate amplicon samples with geochemistry per slice; a MAG layer on
    two other samples (pooled sediment + enrichment culture); an all-zero sample in one
    layer; 16S and ITS layers; an isolate with a GTDB-suffixed genus."""
    d = tmp_path_factory.mktemp("core")
    rng = np.random.default_rng(3)
    samples = [f"YG{i + 1:02d}" for i in range(30)]
    sl = np.repeat(SLICES, 5)
    depth = np.repeat([2.5, 7.5, 12.5, 17.5, 22.5, 27.5], 5)
    st = pd.DataFrame({"sample_id": samples + ["SED", "LIQ"],
                       "slice": list(sl) + [np.nan, np.nan],
                       "depth_mid_cm": list(depth) + [np.nan, np.nan],
                       "sample_type": ["core_slice"] * 30 + ["pooled_sediment", "enrichment_culture"]})
    _tsv(st, d / "samples.tsv", index=False)
    _tsv(pd.DataFrame({"slice": SLICES, "sulfate_mM": [25, 20, 14, 9, 5, 2], "methane_uM": [1, 2, 10, 60, 200, 500]}),
         d / "geo.tsv", index=False)
    genera = [f"Genus{i}" for i in range(40)]
    lineage = {g: f"d__Bacteria;p__P{i % 4};c__C{i % 6};o__O{i % 8};f__F{i % 12};g__{g}" for i, g in enumerate(genera)}
    lineage["Genus0"] = "d__Archaea;p__Thermoproteota;c__Bathyarchaeia;o__Incertae_Sedis;f__Incertae_Sedis;g__Incertae_Sedis"
    lineage["Genus1"] = "d__Bacteria;p__Bacillota;c__Clostridia;o__Clostridiales;f__Clostridiaceae;g__Clostridium"
    slope = rng.normal(0, 0.12, len(genera))
    counts = np.array([[rng.poisson(np.exp(3 + slope[j] * dz + rng.normal(0, 0.3))) for j in range(len(genera))]
                       for dz in depth])
    otu = pd.DataFrame(counts.T, index=[f"Otu{j}" for j in range(len(genera))], columns=[f"{s}BA" for s in samples])
    otu.iloc[:, 7] = 0                                    # YG08: all-zero sample (not measured, ST-002 B1)
    otu.index.name = "#OTU ID"
    _tsv(otu, d / "otutab.tsv")
    _tsv(pd.DataFrame({"otu": otu.index, "taxonomy": [lineage[g] for g in genera]}), d / "taxonomy.tsv", index=False)
    _tsv(pd.DataFrame({"from": [f"{s}BA" for s in samples], "to": samples}), d / "map_bac.tsv", index=False)
    its = pd.DataFrame(rng.poisson(20, (10, 30)), index=[f"ITS{j}" for j in range(10)], columns=samples)
    its.index.name = "#OTU ID"
    _tsv(its, d / "its.tsv")
    _tsv(pd.DataFrame({"otu": its.index, "taxonomy": [f"k__Fungi;p__Ascomycota;g__F{j}" for j in range(10)]}),
         d / "its_tax.tsv", index=False)
    _tsv(pd.DataFrame({"Genome": ["unmapped", "m1", "m2", "m3"], "SED Relative Abundance (%)": [95.0, 3.0, 1.5, 0.5],
                       "LIQ Relative Abundance (%)": [50.0, 30.0, 15.0, 5.0]}), d / "coverm.tsv", index=False)
    _tsv(pd.DataFrame({"user_genome": ["m1", "m2", "m3"], "classification": [
        "d__Bacteria;p__Bacillota;c__Clostridia;o__Clostridiales;f__Clostridiaceae;g__Clostridium_J;s__",
        "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__Genus1x;s__",
        "d__Archaea;p__Thermoproteota;c__Bathyarchaeia;o__B26-1;f__;g__;s__"]}), d / "gtdbtk.tsv", index=False)
    _tsv(pd.DataFrame({"isolate_id": ["YGCA01"], "taxonomy": [
        "d__Bacteria;p__Bacillota;c__Clostridia;o__Clostridiales;f__Clostridiaceae;g__Clostridium_J;s__"]}),
        d / "isolates.tsv", index=False)
    (d / "omiweave.yaml").write_text(f"""
project: core_test
samples:
  table: samples.tsv
  join:
    - {{table: geo.tsv, on: slice}}
groups: [slice]
environment: [depth_mid_cm, sulfate_mM, methane_uM]
isolates: isolates.tsv
analysis:
  permutations: 199
  rank: genus
  reference: [{{name: surface, slice: "0-5"}}]
layers:
  amp16s:
    format: otu_table
    table: otutab.tsv
    taxonomy: taxonomy.tsv
    sample_map: map_bac.tsv
    assay: amplicon
    platform: Illumina
    read_type: short
    marker: 16S
    target: Prokaryotes
  amp_its:
    format: otu_table
    table: its.tsv
    taxonomy: its_tax.tsv
    assay: amplicon
    platform: Illumina
    read_type: short
    marker: ITS
    target: Fungi
  mags:
    format: coverm
    table: coverm.tsv
    gtdbtk: gtdbtk.tsv
    assay: mag
    feature_type: genome
""")
    cfg = str(d / "omiweave.yaml")
    m = build_project(load_config(cfg))
    p = str(d / "project.h5mu")
    save_project(m, p)
    return load_project(p), d          # analyses run on the re-read project, as the CLI does (ST-003 B1)


def test_core_build(core_project):
    m, _ = core_project
    assert m.mod["amp16s"].n_obs == 29                         # YG08 all-zero -> not measured
    assert m.mod["mags"].n_obs == 2
    assert m.mod["mags"].obs["mapped_fraction"].round(2).tolist() == [0.05, 0.5]
    assert "Bathyarchaeia (class) unclassified" in set(label_at_rank(m.mod["amp16s"].var, "genus"))
    assert sample_table(m)["sulfate_mM"].dtype == "float64"


def test_core_run_no_failures_and_skips(core_project, tmp_path):
    from omiweave.pipeline import run_all
    from omiweave.report import build_report
    m, _ = core_project
    idx = run_all(m, str(tmp_path / "res"))
    status = {(e["analysis"], e["tag"]): e["status"] for e in idx}
    reasons = {(e["analysis"], e["tag"]): e.get("error", "") for e in idx}
    assert [k for k, v in status.items() if v == "failed"] == []
    assert status[("beta", "mags")] == "skipped"                          # 2 samples (ST-003 B2)
    assert status[("differential", "mags_kruskal")] == "skipped"
    assert status[("environment", "amp16s")] == "ok"                       # NaN env rows + h5mu (ST-003 B1)
    assert status[("environment", "mags")] == "skipped"
    assert status[("method_comparison", "amp16s_amp_its")] == "skipped"    # 16S vs ITS (D-016)
    assert "markers" in reasons[("method_comparison", "amp16s_amp_its")]
    assert "0 samples" in reasons[("environment", "mags")]
    assert status[("method_comparison", "amp16s_mags")] == "skipped"       # no shared samples
    assert status[("activity", "")] == "skipped"
    mofa = next(e for e in idx if e["analysis"] == "mofa")
    if mofa["status"] == "ok":                                             # mags shares no sample: excluded (C9)
        assert any(c.startswith("Layers not included: mags") for c in mofa["caveats"])
    html = open(build_report(m, str(tmp_path / "res")), encoding="utf-8").read()
    assert "Analyses not applicable to this project" in html


def test_environment_detects_replicate_unit(core_project):
    """D-015: 29 samples but 6 measurements (one per slice) -> tests on 6 unit means; the
    simulated depth gradient is still recovered."""
    from omiweave.analysis import environment
    m, _ = core_project
    r = environment.environment(m, "amp16s", ["depth_mid_cm", "sulfate_mM"], permutations=199, group="slice")
    assert r.params["n"] == 6 and "'slice' detected" in r.params["unit"]
    assert any("29 samples are replicates of 6 environmental observations" in c for c in r.caveats)
    assert r.tables["mantel"].set_index("variable").loc["depth_mid_cm", "mantel_r"] > 0.5
    r2 = environment.environment(m, "amp16s", ["depth_mid_cm", "sulfate_mM"], permutations=199, unit="samples")
    assert r2.params["n"] == 29


def _units_case(site_env, n_rep=3, extra=None):
    """Sites with replicate samples; site_env = {site: (pH, temp)}."""
    rows = []
    for site, (ph, t) in site_env.items():
        for k in range(n_rep):
            rows.append({"sample_id": f"{site}_{k}", "site": site, "pH": ph, "temp": t, **(extra or {})})
    meta = pd.DataFrame(rows).set_index("sample_id")
    return meta, meta[["pH", "temp"]].astype(float)


def test_replicate_units_generic_designs():
    from omiweave.preprocess import replicate_units
    # replicate cores per site, two sites with identical values: must stay separate units
    meta, E = _units_case({"A": (7.0, 10), "B": (7.0, 10), "C": (6.5, 12), "D": (8.1, 9), "E": (7.4, 15)})
    u, how = replicate_units(meta, E)
    assert u is not None and u.nunique() == 5 and "'site'" in how
    # values repeat by chance, no column describes replicates: not merged
    meta2 = pd.DataFrame({"pH": [7.0, 7.0, 6.5, 8.0, 7.2, 6.9], "temp": [10, 10, 12, 9, 11, 13]},
                         index=[f"s{i}" for i in range(6)]).astype(float)
    u, how = replicate_units(meta2, meta2)
    assert u is None and "treated as independent" in how
    # every sample measured individually
    meta3 = meta2.assign(pH=[7.0, 7.1, 6.5, 8.0, 7.2, 6.9])
    assert replicate_units(meta3, meta3)[0] is None
    # explicit unit; temperature varies within a plot -> averaged
    meta4 = pd.DataFrame({"plot": list("aabbccddee"), "pH": [7, 7, 6, 6, 5, 5, 8, 8, 6.5, 6.5],
                          "temp": [10, 11, 12, 12, 9, 9, 15, 14, 8, 8]}, index=[f"s{i}" for i in range(10)])
    u, how = replicate_units(meta4, meta4[["pH", "temp"]].astype(float), unit="plot")
    assert u.nunique() == 5 and "temp vary within a unit and are averaged" in how
    assert replicate_units(meta4, meta4[["pH", "temp"]].astype(float), unit="samples")[0] is None


def test_groups_in_natural_order(core_project):
    from omiweave.analysis import composition
    m, _ = core_project
    r = composition.composition(m, "amp16s", "genus", group="slice")
    assert list(r.tables["group_mean"].columns) == SLICES
    assert "resolved_fraction" in r.tables


def test_taxon_evidence_matches_gtdb_suffix(core_project):
    """ST-003 C8: isolate g__Clostridium_J must match amplicon 'Clostridium'."""
    from omiweave.analysis import integration
    m, _ = core_project
    ev = integration.taxon_evidence(m, "genus").tables["taxon_evidence"]
    assert ev.loc["Clostridium", "isolates"] == 1
    assert ev.loc["Clostridium", "amp16s:prevalence"] > 0 and ev.loc["Clostridium", "mags:prevalence"] > 0


def test_mag_caveat_mapped_fraction(core_project):
    from omiweave.analysis import composition
    m, _ = core_project
    r = composition.composition(m, "mags", "genus")
    assert any("5.0%" in c and "of the reads" in c for c in r.caveats)


def test_permanova_independent_of_sample_order(core_project):
    """ST-003 D5: same data, same seed, different sample order -> same p-values."""
    from omiweave.analysis import diversity
    m, _ = core_project
    a = diversity.beta(m, "amp16s", ["braycurtis"], "slice", permutations=199).tables["permanova"]
    m2 = m[m.obs_names[::-1]].copy()
    b = diversity.beta(m2, "amp16s", ["braycurtis"], "slice", permutations=199).tables["permanova"]
    assert np.allclose(a["p_permanova"].to_numpy(), b.set_index("comparison").loc[a["comparison"], "p_permanova"].to_numpy())


def test_differential_fast_with_many_groups(tmp_path):
    """ST-003 D3: 1250 features x 70 samples x 14 groups took 7 min; must take seconds."""
    rng = np.random.default_rng(0)
    n, f = 70, 1250
    X = rng.poisson(rng.gamma(0.5, 20, f), (n, f)).astype(float)
    ids = [f"S{i}" for i in range(n)]
    t = pd.DataFrame(X.T, index=[f"F{j}" for j in range(f)], columns=ids)
    t.index.name = "#OTU ID"
    _tsv(t, tmp_path / "t.tsv")
    _tsv(pd.DataFrame({"sample_id": ids, "g": np.repeat([f"G{k}" for k in range(14)], 5)}), tmp_path / "s.tsv", index=False)
    (tmp_path / "p.yaml").write_text("samples: s.tsv\ngroups: [g]\nlayers:\n  t:\n    format: feature_table\n    table: t.tsv\n"
                                     "    feature_type: function\n")
    m = build_project(load_config(str(tmp_path / "p.yaml")))
    from omiweave.analysis import composition
    t0 = time.time()
    r = composition.differential(m, "t", "g", rank=None, method="clr", min_prevalence=0.0)
    assert time.time() - t0 < 30
    assert "kruskal" in r.tables and any("14 groups" in c for c in r.caveats)


def test_skip_is_raised_not_empty_ok(core_project):
    from omiweave.analysis import composition, diversity
    m, _ = core_project
    with pytest.raises(Skip):
        diversity.beta(m, "mags")
    with pytest.raises(Skip):
        composition.lefse(m, "mags", "slice")


def test_marker_target_compatibility():
    from omiweave.analysis.integration import comparable
    assert comparable({"marker": "16S", "target": "Prokaryotes"}, {"marker": "ITS", "target": "Fungi"})
    assert comparable({"marker": "16S", "target": "Bacteria"}, {"marker": "16S", "target": "Archaea"})
    assert comparable({"marker": "16S", "target": "Prokaryotes"}, {"marker": "shotgun", "target": ""}) is None
    assert comparable({"marker": "16S", "target": "Prokaryotes"}, {"marker": "16S", "target": "Archaea"}) is None
    assert comparable({}, {}) is None


# ------------------------------------------------------------- ST-005 gaps (ST-006 fixes)
def test_permanova_deterministic_ties_and_threads():
    """ST-005 N1: 5 vs 5 groups produce exact ties; the p-value must not depend on threads
    and must equal scikit-bio's single-threaded value."""
    from threadpoolctl import threadpool_limits
    from scipy.spatial.distance import pdist, squareform
    from skbio import DistanceMatrix
    from skbio.stats.distance import permanova
    from omiweave.analysis.diversity import permanova_test
    rng = np.random.default_rng(1)
    X = rng.random((10, 4))
    X[5:] += 2
    dm = DistanceMatrix(squareform(pdist(X)), [f"s{i}" for i in range(10)])
    g = np.array([0] * 5 + [1] * 5)
    ps = set()
    for nt in [1, 4, 16]:
        with threadpool_limits(limits=nt):
            ps |= {permanova_test(dm, g, 999, 42)["p"] for _ in range(3)}
    assert len(ps) == 1
    with threadpool_limits(limits=1):
        ref = permanova(dm, g, permutations=999, seed=42)
    r = permanova_test(dm, g, 999, 42)
    assert r["p"] == ref["p-value"] and np.isclose(r["F"], ref["test statistic"])
    assert r["distinct_splits"] == 126


def test_small_group_caveat(core_project):
    from omiweave.analysis import diversity
    m, _ = core_project
    r = diversity.beta(m, "amp16s", ["braycurtis"], "slice", permutations=199)
    assert "distinct_splits" in r.tables["permanova"].columns
    assert any("distinct ways to split" in c for c in r.caveats)


def test_metaphlan_unclassified_species_kept(tmp_path):
    """ST-005 N2: MetaPhlAn2 's__<Genus>_unclassified' must not be dropped; column sums unchanged."""
    p = tmp_path / "mpa.tsv"
    p.write_text("#SampleID\tS1\tS2\n"
                 "k__Bacteria|p__Bacteroidetes|c__Bacteroidia|o__Bacteroidales|f__Rikenellaceae|g__Alistipes|s__Alistipes_putredinis\t0.6\t0.9\n"
                 "k__Bacteria|p__Bacteroidetes|c__Bacteroidia|o__Bacteroidales|f__Rikenellaceae|g__Alistipes|s__Alistipes_unclassified\t0.4\t0.1\n")
    imp = readers.read_metaphlan(str(p))
    assert set(imp.values.index) == {"Alistipes_putredinis", "Alistipes (genus) unclassified"}
    assert np.allclose(imp.values.sum().to_numpy(), [1.0, 1.0])


def test_slash_in_column_names_and_exclude_taxa(tmp_path):
    """ST-005 N3 ('/' in geochemistry headers broke h5mu) and N9 (exclude Chloroplast)."""
    _tsv(pd.DataFrame({"sample_id": [f"S{i}" for i in range(6)], "slice": ["0-5", "0-5", "5-10", "5-10", "10-15", "10-15"]}),
         tmp_path / "s.tsv", index=False)
    _tsv(pd.DataFrame({"slice": ["0-5", "5-10", "10-15"], "TOC (% w/w dw)": [2.0, 1.5, 1.0]}), tmp_path / "geo.tsv", index=False)
    t = pd.DataFrame({f"S{i}": [10 + i, 5, 3] for i in range(6)}, index=["Otu1", "Otu2", "Otu3"])
    t.index.name = "#OTU ID"
    _tsv(t, tmp_path / "t.tsv")
    _tsv(pd.DataFrame({"otu": ["Otu1", "Otu2", "Otu3"], "taxonomy": [
        "d__Bacteria;p__Cyanobacteria;c__Cyanobacteriia;o__Chloroplast;f__;g__",
        "d__Bacteria;p__Desulfobacterota;c__Desulfobacteria;o__Desulfobacterales;f__Desulfosarcinaceae;g__Desulfosarcina",
        "d__Archaea;p__Thermoproteota;c__Bathyarchaeia;o__;f__;g__"]}), tmp_path / "tax.tsv", index=False)
    (tmp_path / "p.yaml").write_text("samples:\n  table: s.tsv\n  join: [{table: geo.tsv, by: slice}]\n"
                                     "environment: ['TOC (% w/w dw)']\nlayers:\n  bac:\n    format: otu_table\n    table: t.tsv\n"
                                     "    taxonomy: tax.tsv\n    exclude_taxa: [Chloroplast, Mitochondria]\n")
    m = build_project(load_config(str(tmp_path / "p.yaml")))
    assert "Otu1" not in m.mod["bac"].var_names
    log = " ".join(m.uns["omiweave"]["build_log"])
    assert "excluded 1 features assigned to Chloroplast" in log and "replaced by" in log
    save_project(m, str(tmp_path / "p.h5mu"))
    m2 = load_project(str(tmp_path / "p.h5mu"))
    from omiweave.model import settings
    env = settings(m2)["environment"][0]
    assert sample_table(m2)[env].tolist() == [2.0, 2.0, 1.5, 1.5, 1.0, 1.0]


def test_mapped_fraction_note_uses_sample_ids(tmp_path):
    """ST-005 N4."""
    _tsv(pd.DataFrame({"Genome": ["unmapped", "bin_1"], "reads_sed.fq.gz Relative Abundance (%)": [95.9, 4.1]}),
         tmp_path / "c.tsv", index=False)
    _tsv(pd.DataFrame({"f": ["reads_sed.fq.gz"], "t": ["SED"]}), tmp_path / "map.tsv", index=False)
    _tsv(pd.DataFrame({"sample_id": ["SED"]}), tmp_path / "s.tsv", index=False)
    (tmp_path / "p.yaml").write_text("samples: s.tsv\nlayers:\n  mags:\n    format: coverm\n    table: c.tsv\n"
                                     "    sample_map: map.tsv\n    assay: mag\n    feature_type: genome\n")
    m = build_project(load_config(str(tmp_path / "p.yaml")))
    notes = " ".join(m.mod["mags"].uns["omiweave"]["notes"])
    assert "SED 4.1%" in notes and "reads_sed" not in notes


def test_dbrda_summary_overfit(core_project):
    """ST-005 N5: 3 variables on 6 units -> summary points to single-variable models."""
    from omiweave.analysis import environment
    m, _ = core_project
    r = environment.environment(m, "amp16s", ["depth_mid_cm", "sulfate_mM", "methane_uM"], permutations=99, group="slice")
    assert any("over-fit" in s for s in r.summary)


def test_method_comparison_needs_shared_taxa(core_project):
    """ST-005 N6."""
    from omiweave.analysis import integration
    m, _ = core_project
    with pytest.raises(Skip, match="detected in both layers"):
        integration.method_comparison(m, "amp16s", "amp16s", min_shared_taxa=10_000)


# ------------------------------------------------------------------ reference distance
def test_reference_distance_recovers_gradient(core_project):
    """Distance to the surface slice grows with depth (simulated gradient); flagged samples are deep."""
    from omiweave.analysis import diversity
    m, _ = core_project
    r = diversity.reference_distance(m, "amp16s", {"name": "surface", "slice": "0-5"}, group="slice",
                                     env=["depth_mid_cm"])
    t = r.tables["reference_distance"]
    assert t["is_reference"].sum() == 5
    cor = r.tables["score_env_correlation"].set_index("variable")
    assert cor.loc["depth_mid_cm", "spearman_rho"] > 0.8 and cor.loc["depth_mid_cm", "n"] == 6   # per-slice means
    by = r.tables["by_group"]
    assert by.loc["25-30", "mean_score"] > by.loc["5-10", "mean_score"]
    assert by.loc["25-30", "fraction_outside"] == 1.0


def test_reference_distance_subject_and_skip(core_project):
    from omiweave.analysis import diversity
    m, _ = core_project
    with pytest.raises(Skip):
        diversity.reference_distance(m, "amp16s", {"slice": "does-not-exist"})
    # subject = slice: a reference sample is never compared with its own slice -> every reference sample has no partner
    r = diversity.reference_distance(m, "amp16s", {"slice": ["0-5", "5-10"], "subject": "slice"})
    t = r.tables["reference_distance"]
    assert t.loc[t["is_reference"], "score"].notna().all()


def test_reference_distance_in_pipeline(core_project, tmp_path):
    from omiweave.pipeline import plan
    m, _ = core_project
    steps = [s for s in plan(m) if s[1] == "reference_distance"]
    assert {s[2]["layer"] for s in steps} == {"amp16s", "amp_its", "mags"}


# ----------------------------------------------------------------------------- networks
@pytest.fixture(scope="module")
def gradient_project(tmp_path_factory):
    """60 samples along depth: 8 taxa co-vary through a latent factor independent of depth (28 true
    edges), 30 taxa only follow depth, 2 are noise."""
    d = tmp_path_factory.mktemp("net")
    rng = np.random.default_rng(7)
    n = 60
    depth = np.linspace(0, 60, n)
    latent = rng.normal(0, 1, n)
    logab = np.zeros((n, 40))
    for j in range(8):
        logab[:, j] = 4 + latent + rng.normal(0, 0.35, n)
    for j in range(8, 38):
        logab[:, j] = 4 + (0.04 if j % 2 else -0.04) * depth + rng.normal(0, 0.35, n)
    for j in range(38, 40):
        logab[:, j] = 4 + rng.normal(0, 0.5, n)
    ids = [f"S{i}" for i in range(n)]
    t = pd.DataFrame(rng.poisson(np.exp(logab)).T, index=[f"T{j}" for j in range(40)], columns=ids)
    t.index.name = "#OTU ID"
    _tsv(t, d / "t.tsv")
    _tsv(pd.DataFrame({"sample_id": ids, "depth": depth}), d / "s.tsv", index=False)
    (d / "p.yaml").write_text("samples: s.tsv\nenvironment: [depth]\nanalysis: {network_method: [spearman, glasso], "
                              "network_condition_on: [depth]}\nlayers:\n  t:\n    format: feature_table\n    table: t.tsv\n"
                              "    feature_type: function\n")
    return build_project(load_config(str(d / "p.yaml")))


MODULE = {f"t|T{j}" for j in range(8)}


def _split(e):
    within = e[e.source.isin(MODULE) & e.target.isin(MODULE)]
    return len(within), len(e) - len(within)


def test_network_conditioning_removes_gradient_edges(gradient_project):
    from omiweave.analysis.network import network
    m = gradient_project
    plain = network(m, ["t"], method="spearman", rank=None, min_abs_r=0.5)
    cond = network(m, ["t"], method="spearman", condition_on=["depth"], rank=None, min_abs_r=0.5, env=["depth"])
    tp0, fp0 = _split(plain.tables["edges"])
    tp1, fp1 = _split(cond.tables["edges"])
    assert tp0 == 28 and tp1 == 28                 # the true module is found either way
    assert fp0 > 300 and fp1 < 0.15 * fp0          # shared-depth edges removed by conditioning
    assert any("not conditioned" in c.lower() for c in plain.caveats)
    assert any("effect of depth was removed" in c for c in cond.caveats)
    nodes = cond.tables["nodes"]
    assert {"Zi", "Pi", "role", "module", "betweenness_attraction", "degree_repulsion"} <= set(nodes.columns)
    props = cond.tables["network_properties"]
    assert {"modularity", "clustering", "small_world_sigma"} <= set(props["property"])
    assert set(props["network"]) == {"all", "attraction", "repulsion"}


def test_network_proportionality_and_glasso(gradient_project):
    from omiweave.analysis.network import network
    m = gradient_project
    pr = network(m, ["t"], method="proportionality", condition_on=["depth"], rank=None, min_abs_r=0.6)
    assert _split(pr.tables["edges"]) == (28, 0)
    gl = network(m, ["t"], method="glasso", condition_on=["depth"], rank=None)
    tp, fp = _split(gl.tables["edges"])
    assert tp >= 26 and fp <= 30
    assert "stability" in gl.tables["edges"].columns and len(gl.tables["stars_path"]) >= 2


def test_network_module_environment(gradient_project):
    """Without conditioning, modules of depth responders are found and correlate with depth."""
    from omiweave.analysis.network import network
    r = network(gradient_project, ["t"], method="spearman", rank=None, min_abs_r=0.5, env=["depth"])
    me = r.tables["module_environment"]
    assert (me["spearman_rho"].abs() > 0.9).any()


def test_network_in_pipeline(gradient_project, tmp_path):
    from omiweave.pipeline import run_all
    idx = run_all(gradient_project, str(tmp_path / "res"))
    nets = {e["tag"]: e["status"] for e in idx if e["analysis"] == "network"}
    assert nets == {"t_spearman": "ok", "t_glasso": "ok"}
    assert os.path.exists(tmp_path / "res" / "layers" / "network" / "t_spearman" / "network.graphml")



@pytest.fixture(scope="module")
def guild_project(tmp_path_factory):
    """Two guilds that exclude each other: guild A (T0-T5) rises when guild B (T6-T11) falls (latent
    factor), independent of a step change between a 'surface' and a 'deep' zone that moves T12-T29."""
    d = tmp_path_factory.mktemp("guilds")
    rng = np.random.default_rng(11)
    n = 60
    zone = np.array(["surface"] * 15 + ["deep"] * 45)
    step = (zone == "deep").astype(float)
    latent = rng.normal(0, 1, n)
    logab = np.zeros((n, 30))
    for j in range(6):
        logab[:, j] = 4 + latent + rng.normal(0, 0.3, n)
    for j in range(6, 12):
        logab[:, j] = 4 - latent + rng.normal(0, 0.3, n)
    for j in range(12, 30):
        logab[:, j] = 4 + (1.5 if j % 2 else -1.5) * step + rng.normal(0, 0.3, n)
    ids = [f"S{i}" for i in range(n)]
    t = pd.DataFrame(rng.poisson(np.exp(logab)).T, index=[f"T{j}" for j in range(30)], columns=ids)
    t.index.name = "#OTU ID"
    _tsv(t, d / "t.tsv")
    _tsv(pd.DataFrame({"sample_id": ids, "zone": zone, "depth": np.linspace(0, 60, n)}), d / "s.tsv", index=False)
    (d / "p.yaml").write_text("samples: s.tsv\nlayers:\n  t:\n    format: feature_table\n    table: t.tsv\n"
                              "    feature_type: function\n")
    return build_project(load_config(str(d / "p.yaml")))


GA, GB = {f"t|T{j}" for j in range(6)}, {f"t|T{j}" for j in range(6, 12)}


def test_attraction_and_repulsion_networks(guild_project):
    """Positive edges inside each guild, negative edges between the guilds; modules = guilds;
    modularity within [-0.5, 1] for every network (ST-008 G1)."""
    from omiweave.analysis.network import network
    r = network(guild_project, ["t"], method="spearman", condition_on=["zone"], rank=None, min_abs_r=0.5)
    e = r.tables["edges"]
    att, rep = e[e["sign"] == "attraction"], e[e["sign"] == "repulsion"]
    guild = lambda n: "A" if n in GA else "B" if n in GB else "other"
    assert ((att["source"].map(guild) == att["target"].map(guild)) | (att["source"].map(guild) == "other")).mean() > 0.9
    inter = rep[(rep["source"].map(guild) != "other") & (rep["target"].map(guild) != "other")]
    assert len(inter) >= 30 and (inter["source"].map(guild) != inter["target"].map(guild)).all()
    nodes = r.tables["nodes"]
    assert nodes.loc[list(GA), "module"].nunique() == 1 and nodes.loc[list(GB), "module"].nunique() == 1
    assert nodes.loc[list(GA), "module"].iat[0] != nodes.loc[list(GB), "module"].iat[0]
    assert (nodes.loc[list(GA | GB), "degree_repulsion"] >= 5).all()
    props = r.tables["network_properties"].set_index(["network", "property"])["observed"]
    for net in ["all", "attraction", "repulsion"]:
        assert -0.5 <= props[(net, "modularity")] <= 1.0
    assert "network_attraction" in r.figures and "network_repulsion" in r.figures
    rb = r.tables["repulsion_between_modules"]
    assert rb["repulsion_edges"].max() >= 30
    assert any("join different attraction modules" in s for s in r.summary)


def test_categorical_conditioning_removes_step(guild_project):
    """ST-008 G5: a step gradient (surface vs deep) is removed by conditioning on the zone, not by a linear depth term."""
    from omiweave.analysis.network import network
    m = guild_project
    other = lambda e: int((~e["source"].isin(GA | GB) & ~e["target"].isin(GA | GB)).sum())
    lin = network(m, ["t"], method="spearman", condition_on=["depth"], rank=None, min_abs_r=0.5).tables["edges"]
    cat = network(m, ["t"], method="spearman", condition_on=["zone"], rank=None, min_abs_r=0.5).tables["edges"]
    assert other(lin) > 50 and other(cat) <= 5


def test_cross_layer_same_feature_and_kpartite(tmp_path):
    """ST-008 G6/G7: the same taxon in two layers is not an association; random graphs keep the layer partition."""
    rng = np.random.default_rng(5)
    n, ids = 40, [f"S{i}" for i in range(40)]
    lat = rng.normal(0, 1, (n, 6))
    base = np.exp(4 + lat @ rng.normal(0, 1, (6, 20)) * 0.4)
    for name, noise in [("a", 0.1), ("b", 0.1)]:
        t = pd.DataFrame(rng.poisson(base * np.exp(rng.normal(0, noise, base.shape))).T,
                         index=[f"G{j}" for j in range(20)], columns=ids)
        t.index.name = "#OTU ID"
        _tsv(t, tmp_path / f"{name}.tsv")
    _tsv(pd.DataFrame({"sample_id": ids}), tmp_path / "s.tsv", index=False)
    (tmp_path / "p.yaml").write_text("samples: s.tsv\nlayers:\n  a: {format: feature_table, table: a.tsv, feature_type: function}\n"
                                     "  b: {format: feature_table, table: b.tsv, feature_type: function}\n")
    m = build_project(load_config(str(tmp_path / "p.yaml")))
    from omiweave.analysis.network import network
    r = network(m, ["a", "b"], method="spearman", rank=None, min_abs_r=0.5)
    e = r.tables["edges"]
    assert not e["same_feature"].any()
    assert any("same feature name in two layers" in c for c in r.caveats)
    kept = network(m, ["a", "b"], method="spearman", rank=None, min_abs_r=0.5, exclude_same_feature=False).tables["edges"]
    assert kept["same_feature"].sum() >= 15
    props = r.tables["network_properties"].set_index(["network", "property"])
    assert props.loc[("all", "clustering"), "random_mean"] == 0          # bipartite random graphs have no triangles


def test_network_partition_params_and_common_factor(tmp_path, guild_project):
    """ST-009 N1 (params in results_index.json), N3 (modules = partition behind Q), N2 (per-layer common factor)."""
    import json
    from networkx.algorithms.community import modularity
    import networkx as nx
    from omiweave.analysis.network import network
    from omiweave.pipeline import run_all
    r = network(guild_project, ["t"], method="spearman", condition_on=["zone"], rank=None, min_abs_r=0.5)
    e, nodes = r.tables["edges"], r.tables["nodes"]
    Gp = nx.Graph()
    Gp.add_edges_from(zip(e.loc[e["weight"] > 0, "source"], e.loc[e["weight"] > 0, "target"]))
    comm = [set(g.index) & set(Gp.nodes) for _, g in nodes[nodes["module"] > 0].groupby("module")]
    props = r.tables["network_properties"].set_index(["network", "property"])["observed"]
    assert np.isclose(props[("attraction", "modularity")], modularity(Gp, comm, weight=None))
    assert any("modular" in s and "random networks" in s for s in r.summary)
    assert r.params["modularity_verdict"] in {"modular", "weakly modular", "not more modular than random"}
    idx = run_all(guild_project, str(tmp_path / "res"))
    saved = json.load(open(tmp_path / "res" / "results_index.json", encoding="utf-8"))
    net = [x for x in saved if x["analysis"] == "network" and x["status"] == "ok"]
    assert net and "pc1_share" in net[0]["result_params"]
    # two layers made from the same reads, each dominated by one factor -> per-layer caveat
    rng = np.random.default_rng(2)
    n, ids = 30, [f"S{i}" for i in range(30)]
    f = rng.normal(0, 1, n)
    for name in ["ec", "pw"]:
        t = pd.DataFrame(np.exp(4 + np.outer(f, np.linspace(-1.5, 1.5, 15)) + rng.normal(0, 0.15, (n, 15))).T.round(),
                         index=[f"{name}{j}" for j in range(15)], columns=ids)
        t.index.name = "#OTU ID"
        _tsv(t, tmp_path / f"{name}.tsv")
    _tsv(pd.DataFrame({"sample_id": ids}), tmp_path / "s.tsv", index=False)
    (tmp_path / "p.yaml").write_text("samples: s.tsv\nlayers:\n"
                                     "  ec: {format: feature_table, table: ec.tsv, feature_type: function, assay: metagenome}\n"
                                     "  pw: {format: feature_table, table: pw.tsv, feature_type: function, assay: metagenome}\n")
    m = build_project(load_config(str(tmp_path / "p.yaml")))
    r2 = network(m, ["ec", "pw"], method="spearman", rank=None, min_abs_r=0.5)
    assert any("ec (" in c and "pw (" in c and "common factor" in c for c in r2.caveats)
    assert any("same reads: ec × pw" in c for c in r2.caveats)
    r3 = network(m, ["ec", "pw"], method="spearman", rank=None, min_abs_r=0.5, exclude_same_source=True)
    assert len(r3.tables["edges"]) == 0


def test_network_robustness_check(guild_project):
    """Conditioned on depth only, the surface/deep step still links T12-T29; a robustness check with
    the zone keeps the guild edges and marks the step-driven ones as not robust."""
    from omiweave.analysis.network import network
    r = network(guild_project, ["t"], method="spearman", condition_on=["depth"], robustness_on=["zone"], rank=None,
                min_abs_r=0.5)
    e = r.tables["edges"]
    guild = e["source"].isin(GA | GB) & e["target"].isin(GA | GB)
    step = ~e["source"].isin(GA | GB) & ~e["target"].isin(GA | GB)
    assert e.loc[guild, "robust"].mean() > 0.9
    assert step.sum() > 50 and e.loc[step, "robust"].mean() < 0.1
    assert any(s.startswith("Robustness") for s in r.summary)
    nodes = r.tables["nodes"]
    assert (nodes.loc[[n for n in nodes.index if n in GA | GB], "robust_share"] > 0.8).all()


def test_permanova_strata_repeated_measures():
    """10 subjects x 6 samples, strong subject effect, no group effect: free permutation inflates false
    positives; whole-block permutation (group constant within subject) controls them. Within-subject time
    effects are tested by permuting within blocks."""
    from scipy.spatial.distance import pdist, squareform
    from skbio import DistanceMatrix
    from omiweave.analysis.diversity import permanova_test
    fp_free = fp_strata = 0
    for rep in range(20):
        rng = np.random.default_rng(100 + rep)
        subj = np.repeat(np.arange(10), 6)
        X = rng.normal(0, 3, (10, 5))[subj] + rng.normal(0, 1, (60, 5))
        group = np.where(subj < 5, "case", "control")
        dm = DistanceMatrix(squareform(pdist(X)), [f"s{i}" for i in range(60)])
        fp_free += permanova_test(dm, group, 199, rep)["p"] < 0.05
        r = permanova_test(dm, group, 199, rep, strata=subj)
        assert r["permutation"] == "whole strata" and r["n_blocks"] == 10 and r["distinct_splits"] == 126
        fp_strata += r["p"] < 0.05
    assert fp_free >= 8 and fp_strata <= 3
    rng = np.random.default_rng(1)
    subj = np.repeat(np.arange(10), 6)
    time = np.tile(["t1", "t2"], 30)
    X = rng.normal(0, 3, (10, 5))[subj] + rng.normal(0, 1, (60, 5)) + (time == "t2")[:, None] * 1.5
    dm = DistanceMatrix(squareform(pdist(X)), [f"s{i}" for i in range(60)])
    r = permanova_test(dm, time, 199, 1, strata=subj)
    assert r["permutation"] == "within strata" and r["p"] < 0.05 and r["informative_blocks"] == 10
    # PERMDISP with blocks: deterministic and same scheme
    from omiweave.analysis.diversity import permdisp_test
    a = permdisp_test(dm, time, 199, 1, strata=subj)
    assert a == permdisp_test(dm, time, 199, 1, strata=subj) and a["permutation"] == "within strata"


def test_harmonise_names_across_databases(tmp_path):
    """SILVA (Illumina) vs NCBI (Emu) spellings of the same genera are matched in method_comparison."""
    from omiweave.taxonomy import harmonise_name
    assert harmonise_name("Clostridium_sensu_stricto_1") == "Clostridium"
    assert harmonise_name("Candidatus Methanoperedens") == harmonise_name("Methanoperedens")
    assert harmonise_name("[Eubacterium]_coprostanoligenes_group") == "Eubacterium coprostanoligenes"
    assert harmonise_name("Firmicutes", "phylum") == "Bacillota"
    assert harmonise_name("Euryarchaeota", "phylum") == "Euryarchaeota"
    # ST-012 G1/G2/G3: clade placeholders stay apart; strain clusters map to their genus
    assert harmonise_name("Subgroup_10") != harmonise_name("Subgroup_23")
    assert harmonise_name("Marine_Benthic_Group_A") != harmonise_name("Marine_Benthic_Group_B")
    assert harmonise_name("Synechococcus_CC9902") == "Synechococcus"
    assert harmonise_name("Clostridium_J") == "Clostridium" and harmonise_name("Ruminococcus_1") == "Ruminococcus"
    assert harmonise_name("Bacillus_A paranthracis") == "Bacillus paranthracis"
    rng = np.random.default_rng(4)
    ids = [f"S{i}" for i in range(12)]
    silva = ["Clostridium_sensu_stricto_1", "Ruminococcus_1", "Candidatus_Methanoperedens"] + [f"G{j}" for j in range(12)]
    ncbi = ["Clostridium", "Ruminococcus", "Candidatus Methanoperedens"] + [f"G{j}" for j in range(12)]
    base = rng.gamma(2, 50, (15, 12))
    for name, gen in [("ill", silva), ("ont", ncbi)]:
        t = pd.DataFrame(rng.poisson(base), index=[f"{name}{j}" for j in range(15)], columns=ids)
        t.index.name = "#OTU ID"
        _tsv(t, tmp_path / f"{name}.tsv")
        _tsv(pd.DataFrame({"otu": t.index, "taxonomy": [f"d__Bacteria;p__Firmicutes;c__C;o__O;f__F;g__{g}" for g in gen]}),
             tmp_path / f"{name}_tax.tsv", index=False)
    _tsv(pd.DataFrame({"sample_id": ids}), tmp_path / "s.tsv", index=False)
    (tmp_path / "p.yaml").write_text("samples: s.tsv\nlayers:\n"
                                     "  ill: {format: otu_table, table: ill.tsv, taxonomy: ill_tax.tsv, assay: amplicon, marker: 16S}\n"
                                     "  ont: {format: otu_table, table: ont.tsv, taxonomy: ont_tax.tsv, assay: amplicon, marker: 16S}\n")
    m = build_project(load_config(str(tmp_path / "p.yaml")))
    from omiweave.analysis import integration
    r = integration.method_comparison(m, "ill", "ont", "genus")
    assert any("12 genus names shared before, 15 after" in s for s in r.summary)
    assert (r.tables["per_taxon"]["detected_in"] == "both").sum() == 15


# ---------------------------------------------------------------- second demo + repeated samples (D-026)
@pytest.fixture(scope="module")
def gut_project(tmp_path_factory):
    from omiweave.demo import write_demo
    d = tmp_path_factory.mktemp("gut")
    cfg = load_config(write_demo(str(d), "gut"))
    errors, _ = validate_config(cfg)
    assert not errors
    return build_project(cfg)


def test_gut_demo_builds_all_layers(gut_project):
    assert set(gut_project.mod) == {"amp16s", "mg_taxa", "mg_pathways", "metabolites"}
    st = sample_table(gut_project)
    assert st["subject"].nunique() == 16 and len(st) == 48


def test_differential_tests_subjects_not_samples(gut_project):
    """Diagnosis is constant per subject: the 16 subjects are the replicates, not the 48 samples.
    The simulated effects (fewer butyrate producers, more Enterobacteriaceae in cases) are recovered."""
    from omiweave.analysis.composition import differential, lefse
    naive = differential(gut_project, "amp16s", "diagnosis", method="clr")
    blocked = differential(gut_project, "amp16s", "diagnosis", method="clr", strata="subject")
    assert blocked.params["tested_unit"] == "subject"
    assert any("16 subject means" in c for c in blocked.caveats)
    t = blocked.tables["kruskal"].set_index("feature")
    assert t.loc["Escherichia-Shigella", "enriched_in"] == "case"
    assert t.loc["Faecalibacterium", "enriched_in"] == "control"
    assert t.loc["Faecalibacterium", "q_bh"] < 0.05
    # pseudo-replication makes p-values smaller
    assert naive.tables["kruskal"].set_index("feature").loc["Faecalibacterium", "p"] < t.loc["Faecalibacterium", "p"]
    vis = differential(gut_project, "amp16s", "visit", method="clr", strata="subject", permutations=199)
    assert vis.params["tested_unit"] == "within subject" and "within_block" in vis.tables
    # the demo has no visit effect: few features may pass by chance
    assert (vis.tables["within_block"]["q_bh"] < 0.05).mean() <= 0.1
    lf = lefse(gut_project, "amp16s", "diagnosis", strata="subject")
    assert any("subject means" in c for c in lf.caveats)


def test_readers_read_only_project_samples(tmp_path):
    """ST-005 N8: with keep_samples the big public tables are read for the project's samples only,
    and the values equal those of a full read."""
    from omiweave.demo import write_demo
    d = tmp_path / "g"
    write_demo(str(d), "gut")
    keep = {"P01_V1", "P02_V3", "P05_V2"}
    for fmt, f in [("humann", "humann_pathabundance.tsv"), ("metaphlan", "metaphlan_merged.tsv"),
                   ("feature_table", "asv_table.tsv"), ("metabolite_table", "metabolites.tsv")]:
        full = readers.read_layer(fmt, table=str(d / f))
        part = readers.read_layer(fmt, table=str(d / f), keep_samples=keep)
        assert set(part.values.columns) == keep, fmt
        pd.testing.assert_frame_equal(part.values[sorted(keep)], full.values[sorted(keep)], check_names=False)


def test_projects_written_before_the_rename_open(tmp_path, gut_project):
    """D-029: project.h5mu files written as omiXplore keep their settings under 'omixplore'."""
    save_project(gut_project, str(tmp_path / "new.h5mu"))
    import mudata as md
    m = md.read_h5mu(str(tmp_path / "new.h5mu"))
    m.uns["omixplore"] = m.uns.pop("omiweave")
    for a in m.mod.values():
        a.uns["omixplore"] = a.uns.pop("omiweave")
    save_project(m, str(tmp_path / "old.h5mu"))
    back = load_project(str(tmp_path / "old.h5mu"))
    from omiweave.model import settings, layer_info
    assert settings(back)["project"] == "demo_gut_cohort"
    assert layer_info(back, "amp16s")["assay"] == "amplicon"


def test_wizard_roles_and_layer_entries_st014(tmp_path):
    """ST-014 G1/G2/G4: subjects with single samples are still offered as the repeated-sample unit;
    group columns and ID-like columns are not preselected as groups. G5/G6: omic follows the assay;
    EC tables with 'ID: description' rows are recognised and read without the UNGROUPED row."""
    from omiweave.catalog import detect
    from omiweave.io.readers import read_layer
    from omiweave.wizard import column_roles, layer_entry
    rng = np.random.default_rng(0)
    parts = [f"P{i:02d}" for i in range(30)]
    rows = []
    for i, p in enumerate(parts):
        for v in range(1 if i < 8 else 3):            # 8 participants with a single sample
            rows.append({"sample_id": f"{p}_{v}", "participant": p, "diagnosis": ["CD", "UC", "nonIBD"][i % 3],
                         "barcode": f"bc{len(rows):02d}", "age": int(rng.integers(20, 60))})
    df = pd.DataFrame(rows)
    roles = column_roles(df, "sample_id")
    assert roles["blocks"][0] == "participant"
    assert "diagnosis" not in roles["blocks"] and "barcode" not in roles["blocks"]
    assert roles["groups"] == ["diagnosis"]
    df2 = df.assign(sample_type=["sediment"] * (len(df) - 2) + ["water", "culture"])
    assert "sample_type" not in column_roles(df2, "sample_id")["groups"]       # ST-015 N1
    assert layer_entry("humann", {"table": "x"}, {"assay": "metatranscriptome"})["omic"] == "RNA"
    prot = layer_entry("ko_table", {"table": "x"}, {"assay": "metaproteome", "kind": "spectral_counts"})
    assert prot["omic"] == "protein" and prot["platform"] == "MS" and "marker" not in prot
    ec = tmp_path / "ec.tsv"
    ec.write_text("Gene\tA\tB\tC\nUNGROUPED\t50\t60\t70\n1.1.1.1: Alcohol dehydrogenase\t3\t4\t0\n"
                  "1.2.1.12: GAPDH\t9\t1\t2\n2.7.7.7: DNA polymerase\t1\t1\t1\n", encoding="utf-8")
    assert detect(str(ec))[0] == "ko_table"
    imp = read_layer("ko_table", table=str(ec), split_feature_id=prot["split_feature_id"],
                     drop_features=prot["drop_features"])
    assert list(imp.values.index) == ["1.1.1.1", "1.2.1.12", "2.7.7.7"]


def test_cli_demo_command(tmp_path):
    """The first command a new user runs (Python 3.10 rejected an f-string here; CI smoke test)."""
    from typer.testing import CliRunner
    from omiweave.cli import app
    r = CliRunner().invoke(app, ["demo", str(tmp_path / "g"), "--which", "gut"])
    assert r.exit_code == 0, r.output
    assert "omiweave run" in r.output and (tmp_path / "g" / "omiweave.yaml").exists()


def test_within_block_test_power_and_error_rate():
    """D-031: a small treatment effect hidden under large subject differences is found when each
    subject is compared with itself, missed by a test that ignores subjects; without an effect
    the test rejects at about the nominal rate."""
    from scipy import stats
    from omiweave.analysis import within_block_test
    rng = np.random.default_rng(3)
    n_sub, p = 12, 200
    blocks = np.repeat(np.arange(n_sub), 2)
    groups = np.tile(["before", "after"], n_sub)
    X = rng.normal(0, 3, (n_sub, p))[blocks] + rng.normal(0, 0.3, (2 * n_sub, p))
    X[groups == "after", :20] += 0.5                      # effect in the first 20 features
    out = within_block_test(X, groups, blocks, permutations=999, seed=1)
    assert out["n_blocks"] == n_sub
    assert (out["p"][:20] < 0.05).mean() >= 0.9          # found within subjects
    naive = np.array([stats.kruskal(X[groups == "before", j], X[groups == "after", j]).pvalue for j in range(20)])
    assert (naive < 0.01).mean() <= 0.1                   # lost between subjects
    null = out["p"][20:]
    assert 0.01 <= (null < 0.05).mean() <= 0.10           # nominal error rate
    assert (out["means"].loc["after", :19] > 0).all()
    # blocks sampled in one group only carry no information
    one = within_block_test(X[:3], groups[:3], blocks[:3], permutations=99)
    assert one["n_blocks"] == 1 and one["n_samples"] == 2


def test_within_differential_seed_stable_and_no_absent_features(gut_project):
    """ST-016 G1/G2: enough permutations for the number of features (same significant set for
    different seeds); features absent from the tested samples are not reported."""
    from omiweave.analysis.composition import differential
    import mudata as md
    a = differential(gut_project, "amp16s", "visit", method="clr", strata="subject", permutations=99, seed=1)
    b = differential(gut_project, "amp16s", "visit", method="clr", strata="subject", permutations=99, seed=2)
    n = len(a.tables["within_block"])
    assert a.params["permutations_used"] >= 2 * n / 0.05 - 1
    sa = set(a.tables["within_block"].query("q_bh < 0.05")["feature"])
    sb = set(b.tables["within_block"].query("q_bh < 0.05")["feature"])
    assert sa == sb
    t = a.tables["within_block"]
    assert (t[[c for c in t.columns if c.startswith("mean_")]].sum(axis=1) > 0).all()


def test_scan_pipeline_folders(tmp_path):
    """D-033: layers are found in nf-core-shaped results folders (documented paths), MAG names
    match CheckM2/GTDB-Tk with or without '.fa', and the written project builds."""
    from omiweave.demo import write_demo
    from omiweave.upstream import scan
    from omiweave.wizard import layer_entry, make_config, save_config
    import shutil
    src = tmp_path / "src"
    write_demo(str(src), "gut")
    res = tmp_path / "results"
    (res / "qiime2/abundance_tables").mkdir(parents=True)
    (res / "qiime2/taxonomy").mkdir(parents=True)
    shutil.copy(src / "asv_table.tsv", res / "qiime2/abundance_tables/feature-table.tsv")
    shutil.copy(src / "asv_taxonomy.tsv", res / "qiime2/taxonomy/taxonomy.tsv")
    (res / "metaphlan").mkdir()
    shutil.copy(src / "metaphlan_merged.tsv", res / "metaphlan/metaphlan_mpa_combined_reports.txt")
    (res / "humann").mkdir()
    shutil.copy(src / "humann_pathabundance.tsv", res / "humann/joined_pathabundance.tsv")
    # nf-core/mag: bin depths with '.fa', CheckM2 and GTDB-Tk without
    samples = pd.read_csv(src / "samples.tsv", sep="\t")["sample_id"].tolist()
    rng = np.random.default_rng(0)
    bins = [f"MEGAHIT-MetaBAT2-pool.{i}.fa" for i in range(1, 6)]
    (res / "GenomeBinning/depths/bins").mkdir(parents=True)
    (res / "GenomeBinning/QC").mkdir(parents=True)
    (res / "Taxonomy/GTDB-Tk").mkdir(parents=True)
    pd.DataFrame(rng.gamma(2, 3, (5, len(samples))).round(2), index=pd.Index(bins, name="bin"),
                 columns=[f"Depth {s}" for s in samples]).to_csv(res / "GenomeBinning/depths/bins/bin_depths_summary.tsv", sep="\t")
    pd.DataFrame({"Name": [b[:-3] for b in bins], "Completeness": 90.0, "Contamination": 2.0}) \
        .to_csv(res / "GenomeBinning/QC/checkm2_summary.tsv", sep="\t", index=False)
    pd.DataFrame({"user_genome": [b[:-3] for b in bins],
                  "classification": ["d__Bacteria;p__Bacillota;c__Clostridia;o__Lachnospirales;f__Lachnospiraceae;g__Blautia;s__"] * 5}) \
        .to_csv(res / "Taxonomy/GTDB-Tk/gtdbtk_summary.tsv", sep="\t", index=False)
    found, notes = scan(str(res))
    kinds = {f.dtype: f for f in found}
    assert set(kinds) == {"amplicon_table", "metaphlan", "mag_depths", "humann"}, [(f.dtype, f.files) for f in found]
    assert kinds["amplicon_table"].files["taxonomy"].endswith("taxonomy.tsv")
    assert kinds["mag_depths"].files["checkm2"] and kinds["mag_depths"].files["gtdbtk"]
    layers = {f.name: layer_entry(f.dtype, f.files, options=f.options) for f in found}
    cfg = make_config("scan_test", str(src / "samples.tsv"), "sample_id", ["diagnosis"], [], layers, base=str(tmp_path))
    m = build_project(load_config(save_config(cfg, str(tmp_path))))
    mags = m.mod["mags"]
    assert mags.n_obs == 48 and mags.var["Completeness"].notna().all() and (mags.var["genus"] == "Blautia").all()
    assert m.mod["amplicon"].n_vars > 0 and m.mod["mg_taxa" if "mg_taxa" in m.mod else "metaphlan_mpa"].n_obs == 48


def test_within_near_threshold_flag(gut_project):
    """ST-017 G1: features whose q could cross alpha by Monte-Carlo error are flagged."""
    from omiweave.analysis.composition import differential
    r = differential(gut_project, "amp16s", "visit", method="clr", strata="subject", permutations=99, seed=1)
    t = r.tables["within_block"]
    assert "near_threshold" in t.columns and t["near_threshold"].dtype == bool
    far = t[~t["near_threshold"]]
    assert ((far["q_bh"] < 0.05) | (far["q_bh"] >= 0.05)).all()


def test_scan_writes_project_from_run_info(tmp_path):
    """D-034: without --samples, the sample table comes from the run's ampliseq metadata (ID
    column) or samplesheet; sequencing_type sets the platform of the amplicon layer."""
    import json, shutil
    from typer.testing import CliRunner
    from omiweave.cli import app
    from omiweave.demo import write_demo
    src = tmp_path / "src"
    write_demo(str(src), "gut")
    res = tmp_path / "results"
    (res / "qiime2/abundance_tables").mkdir(parents=True)
    (res / "qiime2/taxonomy").mkdir(parents=True)
    (res / "pipeline_info").mkdir()
    shutil.copy(src / "asv_table.tsv", res / "qiime2/abundance_tables/feature-table.tsv")
    shutil.copy(src / "asv_taxonomy.tsv", res / "qiime2/taxonomy/taxonomy.tsv")
    st = pd.read_csv(src / "samples.tsv", sep="\t")
    sheet = pd.DataFrame({"sample": st["sample_id"], "fastq_1": [f"/reads/{s}_R1.fq.gz" for s in st["sample_id"]],
                          "run": "A"})
    sheet.to_csv(tmp_path / "samplesheet.csv", index=False)
    meta = st.rename(columns={"sample_id": "ID"})[["ID", "diagnosis", "visit"]]
    meta.to_csv(tmp_path / "metadata.tsv", sep="\t", index=False)
    (res / "pipeline_info/params_2026-12-02_10-00-00.json").write_text(json.dumps(
        {"input": str(tmp_path / "samplesheet.csv"), "metadata": str(tmp_path / "metadata.tsv"),
         "sequencing_type": "pacbio"}), encoding="utf-8")
    out = tmp_path / "proj"
    r = CliRunner().invoke(app, ["scan", str(res), "-w", str(out)])
    assert r.exit_code == 0, r.output
    assert "metadata.tsv" in r.output and "PacBio" in r.output
    cfg = load_config(str(out / "omiweave.yaml"))
    lay = cfg.layers[0]
    assert lay.platform == "PacBio" and lay.read_type == "long"
    t = pd.read_csv(out / "samples.tsv", sep="\t")
    assert list(t.columns) == ["sample_id", "diagnosis", "visit"] and len(t) == 48
    m = build_project(cfg)
    assert m.mod["amplicon"].n_obs == 48
    # samplesheet only (no metadata): file columns dropped
    from omiweave.upstream import sample_table
    (res / "pipeline_info/params_2026-12-02_10-00-00.json").write_text(json.dumps(
        {"input": str(tmp_path / "samplesheet.csv")}), encoding="utf-8")
    t2, source = sample_table(str(res))
    assert source.endswith("samplesheet.csv") and list(t2.columns) == ["sample_id", "run"]


def test_scan_real_nfcore_layouts_st018(tmp_path):
    """ST-018: shapes of real nf-core output (ampliseq 3.1.0, taxprofiler 2.0.1, mag 5.5.0 test
    profiles): biom comment line, Bracken directly under bracken/, sample suffixes '_<db>.bracken.tsv'
    and '_<db>.metaphlan', BUSCO instead of CheckM2, unbinned pseudo-bins, intermediate tables not
    added; the project written by `scan -w` builds without edits."""
    from typer.testing import CliRunner
    from omiweave.cli import app
    from omiweave.upstream import scan
    res = tmp_path / "results"
    S = ["2611", "2612", "2613", "2614"]
    rng = np.random.default_rng(0)
    # ampliseq
    (res / "qiime2/abundance_tables").mkdir(parents=True)
    (res / "qiime2/taxonomy").mkdir(parents=True)
    (res / "dada2").mkdir()
    (res / "barrnap").mkdir()
    asv = [f"{i:032x}" for i in range(1, 9)]
    counts = rng.integers(0, 40, (8, 4))
    with open(res / "qiime2/abundance_tables/feature-table.tsv", "w", encoding="utf-8") as fh:
        fh.write("# Constructed from biom file\n#OTU ID\t" + "\t".join(S) + "\n")
        for a, row in zip(asv, counts):
            fh.write(a + "\t" + "\t".join(f"{x:.1f}" for x in row) + "\n")
    pd.DataFrame({"Feature ID": asv, "Taxon": ["d__Bacteria; p__Bacillota; c__Bacilli; o__Bacillales; f__Bacillaceae; g__Bacillus"] * 8,
                  "Confidence": 0.9}).to_csv(res / "qiime2/taxonomy/taxonomy.tsv", sep="\t", index=False)
    pd.DataFrame(counts, index=pd.Index(asv, name="ASV_ID"), columns=S).to_csv(res / "dada2/ASV_table.tsv", sep="\t")
    pd.DataFrame({"ASV_ID": asv, "mito_eval": 1, "euk_eval": 1, "arc_eval": 1e-30, "bac_eval": 1e-60, "result": "bac"}) \
        .to_csv(res / "barrnap/result.tsv", sep="\t", index=False)
    # taxprofiler 2.0
    (res / "bracken/db1").mkdir(parents=True)
    b = pd.DataFrame({"name": ["Homo sapiens", "Saccharomyces cerevisiae", "Escherichia coli"], "taxonomy_id": [9606, 4932, 562],
                      "taxonomy_lvl": "S"})
    for s in S:
        n = rng.integers(1, 300, 3)
        b[f"{s}_db1.bracken.tsv_num"] = n
        b[f"{s}_db1.bracken.tsv_frac"] = (n / n.sum()).round(5)
    b.to_csv(res / "bracken/bracken_db1_combined_reports.txt", sep="\t", index=False)
    b.iloc[:, :4].to_csv(res / "bracken/db1/2611_db1.bracken.tsv", sep="\t", index=False)     # per-sample copy
    (res / "metaphlan").mkdir()
    with open(res / "metaphlan/metaphlan_metaphlan4_combined_reports.txt", "w", encoding="utf-8") as fh:
        fh.write("#mpa_vJan21_TOY_CHOCOPhlAnSGB_202103\nclade_name\t" + "\t".join(f"{s}_metaphlan4.metaphlan" for s in S) + "\n")
        fh.write("k__Bacteria\t" + "\t".join(["100.0"] * 4) + "\n")
        fh.write("k__Bacteria|p__Firmicutes|c__Bacilli|o__Bacillales|f__Bacillaceae|g__Bacillus|s__Bacillus_subtilis\t"
                 + "\t".join(["60.0"] * 4) + "\n")
        fh.write("k__Bacteria|p__Proteobacteria|c__Gammaproteobacteria|o__Enterobacterales|f__Enterobacteriaceae|g__Escherichia|s__Escherichia_coli\t"
                 + "\t".join(["40.0"] * 4) + "\n")
    # mag 5.5 (BUSCO default, unbinned pseudo-bins, CAT annotation)
    (res / "GenomeBinning/depths/bins").mkdir(parents=True)
    (res / "GenomeBinning/QC").mkdir(parents=True)
    (res / "Taxonomy/GTDB-Tk").mkdir(parents=True)
    (res / "Taxonomy/CAT").mkdir(parents=True)
    bins = ["MEGAHIT-MetaBAT2-pool.1.fa", "MEGAHIT-MetaBAT2-pool.2.fa", "SPAdes-MaxBin2-pool.001.fa",
            "MEGAHIT-MetaBAT2-pool.unbinned.1.fa", "SPAdes-MaxBin2-pool.noclass.1.fa"]
    pd.DataFrame(rng.gamma(2, 3, (5, 4)).round(2), index=pd.Index(bins, name="bin"), columns=S) \
        .to_csv(res / "GenomeBinning/depths/bins/bin_depths_summary.tsv", sep="\t")
    pd.DataFrame({"Input_file": bins, "Dataset": "bacteria_odb10", "Complete": [91.2, 80.0, 55.5, 10.0, 5.0],
                  "Single": 90.0, "Duplicated": 1.2, "Fragmented": 2.0, "Missing": 6.8}) \
        .to_csv(res / "GenomeBinning/QC/busco_summary.tsv", sep="\t", index=False)
    pd.DataFrame({"user_genome": bins, "classification": "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__"}) \
        .to_csv(res / "Taxonomy/GTDB-Tk/gtdbtk_summary.tsv", sep="\t", index=False)
    pd.DataFrame({"# bin": bins, "classification": "taxid assigned", "superkingdom": "Bacteria: 1.00", "phylum": "Bacillota: 1.00",
                  "genus": "Bacillus: 0.9"}).to_csv(res / "Taxonomy/CAT/bat_summary.tsv", sep="\t", index=False)
    found, notes = scan(str(res))
    kinds = sorted((f.dtype, f.name) for f in found)
    assert kinds == [("amplicon_table", "amplicon"), ("bracken", "bracken_db1"), ("mag_depths", "mags"),
                     ("metaphlan", "metaphlan_metaphlan4")], kinds
    assert any("not added" in n for n in notes)
    pd.DataFrame({"sample": S, "group": ["A", "A", "B", "B"]}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    out = tmp_path / "proj"
    r = CliRunner().invoke(app, ["scan", str(res), "-s", str(tmp_path / "samples.tsv"), "-w", str(out)])
    assert r.exit_code == 0, r.output
    cfg = load_config(str(out / "omiweave.yaml"))
    assert cfg.groups == ["group"]                       # G20
    m = build_project(cfg)
    assert m.mod["amplicon"].n_obs == 4 and m.mod["amplicon"].n_vars > 0          # G1
    assert m.mod["bracken_db1"].n_obs == 4 and m.mod["metaphlan_metaphlan4"].n_obs == 4   # G2, G3
    mags = m.mod["mags"]
    assert mags.n_vars == 3 and mags.var["BUSCO_Complete"].notna().all()           # G13, G16
    notes_mag = " ".join(mags.uns["omiweave"]["notes"])
    assert "unbinned/noclass" in notes_mag and "assembler-binner" in notes_mag     # G16, G17
    log = "\n".join(m.uns["omiweave"]["build_log"])                                 # ST-019 G2
    assert "removed the suffix" in log and "unbinned/noclass" in log and "WARNING: 2 assembler-binner sets" in log
    assert "BUSCO" in log
    # ST-019 G3: one binning set on request
    cfg.layers[[l.name for l in cfg.layers].index("mags")].options["binning_set"] = "MEGAHIT-MetaBAT2"
    m2 = build_project(cfg)
    assert list(m2.mod["mags"].var_names) == ["MEGAHIT-MetaBAT2-pool.1.fa", "MEGAHIT-MetaBAT2-pool.2.fa"]
    # ST-019 G1: a layer without data is skipped with a warning, the others build
    with open(res / "metaphlan/metaphlan_metaphlan3_combined_reports.txt", "w", encoding="utf-8") as fh:
        fh.write("#mpa_v30\nclade_name\t" + "\t".join(f"{s}_metaphlan3.metaphlan" for s in S) + "\nUNCLASSIFIED\t"
                 + "\t".join(["100.0"] * 4) + "\n")
    out3 = tmp_path / "proj3"
    r = CliRunner().invoke(app, ["scan", str(res), "-s", str(tmp_path / "samples.tsv"), "-w", str(out3)])
    assert r.exit_code == 0, r.output
    m3 = build_project(load_config(str(out3 / "omiweave.yaml")))
    assert "metaphlan_metaphlan3" not in m3.mod and "metaphlan_metaphlan4" in m3.mod
    assert any("metaphlan_metaphlan3 skipped" in x for x in m3.uns["omiweave"]["build_log"])


def test_metaphlan_all_unclassified_message(tmp_path):
    """ST-018 G19: a MetaPhlAn table without species rows says so (not 'no sample IDs match')."""
    p = tmp_path / "m.txt"
    p.write_text("#mpa_v30\nclade_name\tA\tB\nUNCLASSIFIED\t100.0\t100.0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="no rows at level species"):
        readers.read_layer("metaphlan", table=str(p))


def test_taxpasta_tables_from_taxprofiler(tmp_path):
    """D-037: taxpasta tables of taxprofiler are read; tools already read from their own combined
    reports are not added twice; sample names lose '_<db>.<tool>...'; with rank/lineage only the
    chosen rank is kept and a taxonomy is built, without them taxa are NCBI IDs (with a note)."""
    from omiweave.upstream import scan
    res = tmp_path / "results"
    (res / "taxpasta").mkdir(parents=True)
    (res / "bracken").mkdir()
    S = ["2611", "2612", "2613"]
    b = pd.DataFrame({"name": ["Homo sapiens"], "taxonomy_id": [9606], "taxonomy_lvl": "S"})
    for s in S:
        b[f"{s}_db1.bracken.tsv_num"] = 5
        b[f"{s}_db1.bracken.tsv_frac"] = 1.0
    b.to_csv(res / "bracken/bracken_db1_combined_reports.txt", sep="\t", index=False)
    pd.DataFrame({"taxonomy_id": ["4932", "9606"], **{f"{s}_db1.bracken": [3, 7] for s in S}}) \
        .to_csv(res / "taxpasta/bracken_db1.tsv", sep="\t", index=False)                       # covered: skipped
    pd.DataFrame({"taxonomy_id": ["562", "1423", "9606"], **{f"{s}_db2.kraken2.kraken2.report": [10, 4, 1] for s in S}}) \
        .to_csv(res / "taxpasta/kraken2_db2.tsv", sep="\t", index=False)
    pd.DataFrame({"taxonomy_id": ["2", "562", "1423", "561"],
                  "name": ["Bacteria", "Escherichia coli", "Bacillus subtilis", "Escherichia"],
                  "rank": ["superkingdom", "species", "species", "genus"],
                  "lineage": ["Bacteria", "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia;Escherichia coli",
                              "Bacteria;Bacillota;Bacilli;Bacillales;Bacillaceae;Bacillus;Bacillus subtilis",
                              "Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia"],
                  "rank_lineage": ["superkingdom", "superkingdom;phylum;class;order;family;genus;species",
                                   "superkingdom;phylum;class;order;family;genus;species",
                                   "superkingdom;phylum;class;order;family;genus"],
                  **{f"{s}_db1.kaiju": [100, 30, 20, 50] for s in S}}) \
        .to_csv(res / "taxpasta/kaiju_db1.tsv", sep="\t", index=False)
    found, notes = scan(str(res))
    names = sorted(f.name for f in found)
    assert names == ["bracken_db1", "kaiju_db1", "kraken2_db2"], names
    pd.DataFrame({"sample_id": S, "group": ["A", "A", "B"]}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    from omiweave.wizard import layer_entry, make_config, save_config
    layers = {f.name: layer_entry(f.dtype, f.files, options=f.options) for f in found}
    cfg = load_config(save_config(make_config("tp", str(tmp_path / "samples.tsv"), "sample_id", [], [], layers,
                                              base=str(tmp_path)), str(tmp_path)))
    m = build_project(cfg)
    kj = m.mod["kaiju_db1"]
    assert kj.n_obs == 3 and set(kj.var_names) == {"Escherichia coli", "Bacillus subtilis"}
    assert kj.var.loc["Bacillus subtilis", "phylum"] == "Bacillota"
    kr = m.mod["kraken2_db2"]
    assert kr.n_obs == 3 and "taxid 562" in set(kr.var_names)
    assert any("NCBI taxonomy IDs only" in n for n in kr.uns["omiweave"]["notes"])


def test_prepare_nfcore_runs(tmp_path):
    """D-038: one reads table -> ampliseq, taxprofiler (short and long separately) and mag samplesheets in the
    documented formats; short and long reads of a sample share one mag row; mistakes stop with a clear message."""
    from omiweave.launch import ReadsError, prepare
    r = pd.DataFrame([
        ["S1", "amplicon", "illumina", "a/S1_R1.fastq.gz", "a/S1_R2.fastq.gz"],
        ["S2", "amplicon", "illumina", "a/S2_R1.fastq.gz", "a/S2_R2.fastq.gz"],
        ["S1", "metagenome", "illumina", "m/S1_R1.fastq.gz", "m/S1_R2.fastq.gz"],
        ["S2", "metagenome", "illumina", "m/S2_R1.fastq.gz", "m/S2_R2.fastq.gz"],
        ["S1", "metagenome", "ont", "m/S1_ont.fastq.gz", ""],
    ], columns=["sample", "data", "platform", "fastq_1", "fastq_2"])
    r.to_csv(tmp_path / "reads.tsv", sep="\t", index=False)
    pd.DataFrame({"sample_id": ["S1", "S2"], "site": ["a", "a"], "depth": [1, 2]}).to_csv(tmp_path / "s.tsv", sep="\t", index=False)
    pd.DataFrame({"tool": ["kraken2", "bracken"], "db_name": ["k2", "k2"], "db_params": ["", ";-r 150"],
                  "db_path": ["/db/k2", "/db/k2"]}).to_csv(tmp_path / "db.csv", index=False)
    out = tmp_path / "runs"
    with pytest.raises(ReadsError, match="primers"):
        prepare(str(tmp_path / "reads.tsv"), str(out), str(tmp_path / "s.tsv"))
    notes = prepare(str(tmp_path / "reads.tsv"), str(out), str(tmp_path / "s.tsv"), str(tmp_path / "db.csv"),
                    "GTGYCAGCMGCCGCGGTAA", "GGACTACNVGGGTWTCTAAT")
    a = pd.read_csv(out / "ampliseq/samplesheet.csv")
    assert list(a.columns) == ["sample", "fastq_1", "fastq_2"] and os.path.isabs(a.fastq_1[0])
    ap = (out / "ampliseq/params.yaml").read_text()
    assert "primer_fwd: GTGYCAGCMGCCGCGGTAA" in ap and "sequencing_type" not in ap and "metadata" not in ap
    ts = pd.read_csv(out / "taxprofiler_short/samplesheet.csv", keep_default_na=False)
    assert list(ts.columns) == ["sample", "run_accession", "instrument_platform", "fastq_1", "fastq_2", "fasta"]
    tl = pd.read_csv(out / "taxprofiler_long/samplesheet.csv", keep_default_na=False)
    assert list(tl.instrument_platform) == ["OXFORD_NANOPORE"] and tl.fastq_2[0] == ""
    assert "run_bracken: true" in (out / "taxprofiler_short/params.yaml").read_text()
    assert "run_kraken2: true" in (out / "taxprofiler_short/params.yaml").read_text()  # Bracken needs Kraken2 (ST-029)
    lp = (out / "taxprofiler_long/params.yaml").read_text()
    assert "run_kraken2: true" in lp and "run_bracken" not in lp                        # no Bracken on long reads
    assert list(pd.read_csv(out / "taxprofiler_long/databases.csv")["tool"]) == ["kraken2"]
    # a Bracken-only sheet (the setup download): the long run gets Kraken2 on the same database (ST-032 N1)
    pd.DataFrame({"tool": ["bracken"], "db_name": ["k2std8"], "db_params": [";-r 150"], "db_path": ["/db/k2.tar.gz"]}) \
        .to_csv(tmp_path / "db_b.csv", index=False)
    notes_b = prepare(str(tmp_path / "reads.tsv"), str(tmp_path / "runs_b"), str(tmp_path / "s.tsv"),
                      str(tmp_path / "db_b.csv"), "GTGYCAGCMGCCGCGGTAA", "GGACTACNVGGGTWTCTAAT")
    lb = pd.read_csv(tmp_path / "runs_b/taxprofiler_long/databases.csv", keep_default_na=False)
    assert lb.to_dict("records") == [{"tool": "kraken2", "db_name": "k2std8", "db_params": "", "db_path": "/db/k2.tar.gz"}]
    assert list(pd.read_csv(tmp_path / "runs_b/taxprofiler_short/databases.csv")["tool"]) == ["bracken"]
    assert any("Kraken2 is used on the same database" in n for n in notes_b)
    pd.DataFrame({"tool": ["ganon"], "db_name": ["g"], "db_params": [""], "db_path": ["/db/g"]}) \
        .to_csv(tmp_path / "db_g.csv", index=False)
    notes_g = prepare(str(tmp_path / "reads.tsv"), str(tmp_path / "runs_g"), str(tmp_path / "s.tsv"),
                      str(tmp_path / "db_g.csv"), "GTGYCAGCMGCCGCGGTAA", "GGACTACNVGGGTWTCTAAT")
    assert not (tmp_path / "runs_g/taxprofiler_long").exists() and any("taxprofiler_long left out" in n for n in notes_g)
    m = pd.read_csv(out / "mag/samplesheet.csv", keep_default_na=False)
    assert list(m.columns) == ["sample", "run", "group", "short_reads_1", "short_reads_2", "long_reads",
                               "short_reads_platform", "long_reads_platform"]
    s1 = m[m["sample"] == "S1"].iloc[0]
    assert len(m) == 2 and s1.long_reads.endswith("S1_ont.fastq.gz") and s1.long_reads_platform == "OXFORD_NANOPORE"
    assert s1.group == "ILLUMINA_OXFORD_NANOPORE" and m.loc[m["sample"] == "S2", "group"].iloc[0] == "ILLUMINA_none"
    tp = (out / "taxprofiler_short/params.yaml").read_text()
    assert "perform_runmerging: true" in tp
    # ST-022: digits-only IDs for mag, a file listed twice, sylph without its taxonomy
    num = r[r.data == "metagenome"].replace({"S1": "2611", "S2": "2612"})
    num.to_csv(tmp_path / "num.tsv", sep="\t", index=False)
    with pytest.raises(ReadsError, match="only of digits"):
        prepare(str(tmp_path / "num.tsv"), str(tmp_path / "o3"), pipelines=["mag"])
    dup = r.copy(); dup.loc[3, "fastq_1"] = dup.loc[2, "fastq_1"]
    dup.to_csv(tmp_path / "dup.tsv", sep="\t", index=False)
    with pytest.raises(ReadsError, match="more than once"):
        prepare(str(tmp_path / "dup.tsv"), str(tmp_path / "o4"), skip_cutadapt=True)
    pd.DataFrame({"tool": ["sylph"], "db_name": ["s1"], "db_params": [""], "db_path": ["/db/s.syldb"]}) \
        .to_csv(tmp_path / "sy.csv", index=False)
    n2 = prepare(str(tmp_path / "reads.tsv"), str(tmp_path / "o5"), databases=str(tmp_path / "sy.csv"),
                 skip_cutadapt=True, pipelines=["taxprofiler"])
    assert "run_sylph: false" in (tmp_path / "o5/taxprofiler_short/params.yaml").read_text()
    assert any("sylph left out" in n for n in n2)
    sh = (out / "mag/run.sh").read_text()
    assert "nf-core/mag -r 5.5.0" in sh and "omiweave scan results -s samples.tsv -w project" in sh
    # mistakes
    bad = r.copy(); bad.loc[0, "fastq_1"] = "a/S1_R1.fastq"
    bad.to_csv(tmp_path / "bad.tsv", sep="\t", index=False)
    with pytest.raises(ReadsError, match="gzipped"):
        prepare(str(tmp_path / "bad.tsv"), str(out), skip_cutadapt=True)
    bad = r.copy(); bad.loc[0, "sample"] = "1-S"
    bad.to_csv(tmp_path / "bad.tsv", sep="\t", index=False)
    with pytest.raises(ReadsError, match="start with a letter"):
        prepare(str(tmp_path / "bad.tsv"), str(out), skip_cutadapt=True)
    ont = r[r.data == "amplicon"].assign(platform="ont", fastq_2="")
    ont.to_csv(tmp_path / "ont.tsv", sep="\t", index=False)
    prepare(str(tmp_path / "ont.tsv"), str(tmp_path / "o2"), skip_cutadapt=True)
    assert "sequencing_type: nanopore" in (tmp_path / "o2/ampliseq/params.yaml").read_text()


def test_reads_from_folder_pairs_illumina_names(tmp_path):
    """D-038: Illumina names pair into fastq_1/fastq_2, lanes become runs, long reads stay one file per sample."""
    from omiweave.launch import reads_from_folder
    for f in ["A1_S1_L001_R1_001.fastq.gz", "A1_S1_L001_R2_001.fastq.gz", "A1_S1_L002_R1_001.fastq.gz",
              "A1_S1_L002_R2_001.fastq.gz", "B_1.fq.gz", "B_2.fq.gz", "C.fastq.gz", "notes.txt"]:
        (tmp_path / f).write_bytes(b"")
    t = reads_from_folder(str(tmp_path), "metagenome", "illumina")
    assert list(t["sample"]) == ["A1", "A1", "B", "C"] and list(t["run"]) == ["L001", "L002", "", ""]
    assert t.loc[2, "fastq_2"].endswith("B_2.fq.gz") and t.loc[3, "fastq_2"] == ""
    assert len(reads_from_folder(str(tmp_path), "metagenome", "ont")) == 7


def test_st021_taxpasta_fixes(tmp_path):
    """ST-021: kraken2_<db>-bracken is skipped when Bracken is a layer, skipped tables are named in the scan notes,
    taxid 0 (unclassified) is removed (only-unclassified tables are skipped), and concordance skips flat layers."""
    from omiweave.analysis.integration import concordance
    from omiweave.upstream import scan
    res = tmp_path / "results"
    (res / "taxpasta").mkdir(parents=True)
    (res / "bracken").mkdir()
    S = ["2611", "2612", "2613", "2614", "2615"]
    b = pd.DataFrame({"name": ["Homo sapiens", "Escherichia coli"], "taxonomy_id": [9606, 562], "taxonomy_lvl": "S"})
    for i, s in enumerate(S):
        b[f"{s}_db1.bracken.tsv_num"] = [5 + i, 10 + 3 * i * i]
        b[f"{s}_db1.bracken.tsv_frac"] = 0.5
    b.to_csv(res / "bracken/bracken_db1_combined_reports.txt", sep="\t", index=False)
    pd.DataFrame({"taxonomy_id": ["0", "9606"], **{f"{s}_db1.bracken.kraken2.report": [3, 7] for s in S}}) \
        .to_csv(res / "taxpasta/kraken2_db1-bracken.tsv", sep="\t", index=False)
    pd.DataFrame({"taxonomy_id": ["0"], **{f"{s}_db1.diamond": [9] for s in S}}) \
        .to_csv(res / "taxpasta/diamond_db1.tsv", sep="\t", index=False)
    pd.DataFrame({"taxonomy_id": ["0", "562", "9606"], **{f"{s}_db2.centrifuge": [50, 10 + i, 40 - i]
                                                       for i, s in enumerate(S)}}) \
        .to_csv(res / "taxpasta/centrifuge_db2.tsv", sep="\t", index=False)
    pd.DataFrame({"taxonomy_id": ["0", "9606"], **{f"{s}_db3.kaijutable": [1, 4] for s in S}}) \
        .to_csv(res / "taxpasta/kaiju_db3.tsv", sep="\t", index=False)
    found, notes = scan(str(res))
    assert sorted(f.name for f in found) == ["bracken_db1", "centrifuge_db2", "diamond_db1", "kaiju_db3"]
    assert any("kraken2_db1-bracken.tsv not added: Bracken" in n for n in notes), notes
    pd.DataFrame({"sample_id": S}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    from omiweave.wizard import layer_entry, make_config, save_config
    layers = {f.name: layer_entry(f.dtype, f.files, options=f.options) for f in found}
    cfg = load_config(save_config(make_config("tp", str(tmp_path / "samples.tsv"), "sample_id", [], [], layers,
                                              base=str(tmp_path)), str(tmp_path)))
    m = build_project(cfg)
    assert "diamond_db1" not in m.mod                                   # only unclassified -> skipped
    ce = m.mod["centrifuge_db2"]
    assert "taxid 0" not in set(ce.var_names) and ce.n_vars == 2
    assert any("Unclassified reads" in n and "50%" in n for n in ce.uns["omiweave"]["notes"])
    r = concordance(m, permutations=19)
    assert any("kaiju_db3" in c for c in r.caveats)                      # one feature: not compared, not failed


def test_st022_import_fixes(tmp_path):
    """ST-022 I1–I3: ampliseq without QIIME 2 taxonomy takes DADA2's (same ASV IDs); a taxonomy with none of the
    table's IDs stops the build; sylph columns (read files) are mapped to samples via the samplesheet; melon per-sample
    tables become one layer (not Emu)."""
    import json
    from omiweave.catalog import detect
    from omiweave.upstream import scan
    res = tmp_path / "results"
    for d in ["qiime2/abundance_tables", "dada2", "sylph/db1", "melon/db1/S1_db1", "melon/db1/S2_db1", "pipeline_info"]:
        (res / d).mkdir(parents=True)
    (res / "qiime2/abundance_tables/feature-table.tsv").write_text(
        "# Constructed from biom file\n#OTU ID\tS1\tS2\nh1\t10\t0\nh2\t5\t7\n")
    pd.DataFrame({"ASV_ID": ["h1", "h2"], "Domain": ["Bacteria"] * 2, "Phylum": ["Bacillota", "Pseudomonadota"],
                  "Class": [None] * 2, "Order": [None] * 2, "Family": [None] * 2, "Genus": ["Bacillus", None],
                  "Species": [None, None], "Species_exact": [None, None], "confidence": [1.0, 0.9], "seq": ["A", "C"]}) \
        .to_csv(res / "dada2/ASV_tax_species.sbdi-gtdb_R11.tsv", sep="\t", index=False)
    (res / "sylph/sylph_db1_combined_reports.tsv").write_text(
        "clade_name\tS1_ont.fastq.gz\tS2_ont.fastq.gz\nd__Bacteria|p__Bacillota|c__Bacilli|o__Bacillales|f__Bacillaceae"
        "|g__Bacillus|s__Bacillus subtilis\t80.0\t10.0\nd__Bacteria|p__Bacillota|c__Bacilli|o__Bacillales|f__Bacillaceae"
        "|g__Bacillus|s__Bacillus cereus\t20.0\t90.0\n")
    pd.DataFrame({"sample": ["S1", "S2"], "run_accession": ["r1", "r1"], "instrument_platform": ["OXFORD_NANOPORE"] * 2,
                  "fastq_1": ["/d/S1_ont.fastq.gz", "/d/S2_ont.fastq.gz"], "fastq_2": ["", ""], "fasta": ["", ""]}) \
        .to_csv(res / "pipeline_info/samplesheet.valid.csv", index=False)
    json.dump({"input": str(res / "pipeline_info/samplesheet.valid.csv")}, open(res / "pipeline_info/params_1.json", "w"))
    for smp, ab in [("S1", [0.7, 0.3]), ("S2", [0.2, 0.8])]:
        pd.DataFrame({"superkingdom": ["Bacteria"] * 2, "phylum": ["Bacillota"] * 2, "class": ["Bacilli"] * 2,
                      "order": ["Bacillales"] * 2, "family": ["Bacillaceae"] * 2, "genus": ["Bacillus"] * 2,
                      "species": ["Bacillus subtilis", "Bacillus cereus"], "copy": [7.0, 3.0], "abundance": ab,
                      "identity": [0.98, 0.97]}).to_csv(res / f"melon/db1/{smp}_db1/{smp}.tsv", sep="\t", index=False)
    assert detect(str(res / "melon/db1/S1_db1/S1.tsv"))[0] == "melon"
    found, notes = scan(str(res))
    by = {f.name: f for f in found}
    assert set(by) == {"amplicon", "sylph_db1", "melon_db1"}, list(by)
    assert by["amplicon"].files["taxonomy"].endswith("ASV_tax_species.sbdi-gtdb_R11.tsv")
    pd.DataFrame({"sample_id": ["S1", "S2"]}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    from omiweave.wizard import layer_entry, make_config, save_config
    layers = {f.name: layer_entry(f.dtype, f.files, options=f.options) for f in found}
    cfg = load_config(save_config(make_config("x", str(tmp_path / "samples.tsv"), "sample_id", [], [], layers,
                                              base=str(tmp_path)), str(tmp_path)))
    m = build_project(cfg)
    assert m.mod["amplicon"].var.loc["h1", "genus"] == "Bacillus"
    sy = m.mod["sylph_db1"]
    assert list(sy.obs_names) == ["S1", "S2"] and sy.n_vars == 2
    me = m.mod["melon_db1"]
    assert me.n_obs == 2 and me.uns["omiweave"]["kind"] == "relative" and me.var.loc["Bacillus cereus", "genus"] == "Bacillus"
    # a taxonomy file that does not belong to the table stops the build
    pd.DataFrame({"ASV_ID": ["zz"], "Domain": ["Bacteria"]}).to_csv(res / "wrong_tax.tsv", sep="\t", index=False)
    from omiweave.io.readers import read_feature_table
    with pytest.raises(ValueError, match="none of its feature IDs"):
        read_feature_table(str(res / "qiime2/abundance_tables/feature-table.tsv"), taxonomy=str(res / "wrong_tax.tsv"))


def test_st024_metatdenovo_and_mztab(tmp_path):
    """ST-024: metatdenovo long counts are pivoted (zeros filled, merged multi-run sample '_1' renamed via the
    samplesheet, library sizes from overall_stats); quantms mzTab PRT gives protein intensities per assay named by the
    OpenMS design, without protein_details rows or decoys, with 0 as missing."""
    import json
    from omiweave.catalog import detect
    from omiweave.upstream import scan
    res = tmp_path / "results"
    (res / "summary_tables").mkdir(parents=True)
    (res / "pipeline_info").mkdir()
    qres = tmp_path / "quantms"
    (qres / "proteomicslfq").mkdir(parents=True)
    (qres / "pipeline_info").mkdir()
    long = pd.DataFrame({"orf": ["k1_1", "k1_1", "k2_1", "k3_1"], "chr": ["k1", "k1", "k2", "k3"], "start": 1, "end": 300,
                         "strand": "+", "length": 300, "sample": ["S1", "S3_1", "S1", "S2"], "count": [10, 4, 7, 9],
                         "tpm": 1.0})
    long.to_csv(res / "summary_tables/megahit.prodigal.counts.tsv.gz", sep="\t", index=False)
    long.assign(callers="prodigal", n_calls=1).to_csv(res / "summary_tables/megahit.locus_consolidate.counts.tsv.gz",
                                                       sep="\t", index=False)
    pd.DataFrame({"sample": ["S1", "S2", "S3_1"], "n_post_trimming": [100, 50, 40], "n_non_contaminated": [99, 49, 40],
                  "idxs_n_mapped": [90, 40, 30], "Unassigned_NoFeatures": [1, 1, 1], "locus_consolidate": [17, 9, 4]}) \
        .to_csv(res / "summary_tables/megahit.locus_consolidate.overall_stats.tsv.gz", sep="\t", index=False)
    pd.DataFrame({"sample": ["S1", "S2", "S3", "S3"], "fastq_1": ["a.fq.gz", "b.fq.gz", "c1.fq.gz", "c2.fq.gz"],
                  "fastq_2": ""}).to_csv(res / "pipeline_info/samplesheet.csv", index=False)
    design = qres / "pipeline_info/design.tsv"
    design.write_text("Fraction_Group\tFraction\tSpectra_Filepath\tLabel\tSample\n1\t1\t/x/A_F1.mzML\t1\tS1\n"
                      "1\t2\t/x/A_F2.mzML\t1\tS1\n2\t1\t/x/B_F1.mzML\t1\tS2\n2\t2\t/x/B_F2.mzML\t1\tS2\n\n"
                      "Sample\tMSstats_Condition\tMSstats_BioReplicate\nS1\t1\t1\nS2\t2\t2\n")
    json.dump({"input": "https://example.org/design.tsv"}, open(qres / "pipeline_info/params_1.json", "w"))
    hdr = ["accession", "description", "ambiguity_members", "protein_abundance_assay[1]", "protein_abundance_assay[2]",
           "protein_abundance_study_variable[1]", "opt_global_nr_found_peptides", "opt_global_cv_PRIDE:0000303_decoy_hit",
           "opt_global_result_type"]
    rows = [["P1", "Albumin", "P1", "1.8e08", "1.1e08", "1.8e08", "25", "0", "single_protein"],
            ["P1", "Albumin", "null", "null", "null", "null", "25", "0", "protein_details"],
            ["P2", "Enolase", "P2", "0.0", "2.0e06", "null", "3", "0", "single_protein"],
            ["P3_rev", "decoy", "P3_rev", "5.0e05", "5.0e05", "null", "1", "1", "single_protein"]]
    text = ("MTD\tmzTab-version\t1.0.0\nMTD\tms_run[1]-location\tfile:///x/A_F1.mzML\nMTD\tms_run[2]-location\tfile:///x/B_F1.mzML\n"
            "MTD\tms_run[3]-location\tfile:///x/A_F2.mzML\nMTD\tms_run[4]-location\tfile:///x/B_F2.mzML\n"
            "MTD\tassay[1]-ms_run_ref\tms_run[1],ms_run[3]\nMTD\tassay[2]-ms_run_ref\tms_run[2],ms_run[4]\n\n"
            "PRH\t" + "\t".join(hdr) + "\n" + "".join("PRT\t" + "\t".join(r) + "\n" for r in rows))
    (qres / "proteomicslfq/design_openms.mzTab").write_text(text)
    assert detect(str(qres / "proteomicslfq/design_openms.mzTab"))[0] == "mztab"
    found = scan(str(res))[0] + scan(str(qres))[0]
    by = {f.name: f for f in found}
    assert by["mt_megahit"].files["table"].endswith("locus_consolidate.counts.tsv.gz")
    assert by["mt_megahit"].options["sample_rename"] == {"S3_1": "S3"}
    assert by["proteins_design"].files["design"].endswith("design.tsv")
    pd.DataFrame({"sample_id": ["S1", "S2", "S3"]}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    from omiweave.wizard import layer_entry, make_config, save_config
    layers = {f.name: layer_entry(f.dtype, f.files, options=f.options) for f in found}
    cfg = load_config(save_config(make_config("x", str(tmp_path / "samples.tsv"), "sample_id", [], [], layers,
                                              base=str(tmp_path)), str(tmp_path)))
    m = build_project(cfg)
    mt = m.mod["mt_megahit"]
    assert mt.uns["omiweave"]["omic"] == "RNA" and sorted(mt.obs_names) == ["S1", "S2", "S3"]
    x = mt.to_df()
    assert x.loc["S1", "k1_1"] == 10 and x.loc["S2", "k1_1"] == 0 and x.loc["S3", "k1_1"] == 4
    pr = m.mod["proteins_design"]
    p = pr.to_df()
    assert sorted(pr.var_names) == ["P1", "P2"] and np.isnan(p.loc["S1", "P2"]) and p.loc["S2", "P1"] == 1.1e08
    assert pr.uns["omiweave"]["kind"] == "intensity" and pr.var.loc["P1", "n_peptides"] == "25"


def test_st025_fixes(tmp_path):
    """ST-025: ampliseq's own summary_tables/ampliseq.counts.tsv.gz is not taken for metatdenovo (scan crashed);
    a metatdenovo '<sample>_1' is matched to <sample> without a samplesheet; concordance skips a 1-sample layer."""
    from omiweave.analysis.integration import concordance
    from omiweave.upstream import scan
    res = tmp_path / "results"
    (res / "summary_tables").mkdir(parents=True)
    (res / "dada2").mkdir()
    pd.DataFrame({"asv_id": ["h1"], "sample": ["S1"], "count": [3]}).to_csv(
        res / "summary_tables/ampliseq.counts.tsv.gz", sep="\t", index=False)
    pd.DataFrame({"ASV_ID": ["h1", "h2"], "S1": [3, 0], "S2": [1, 4], "sequence": ["A", "C"]}).to_csv(
        res / "dada2/ASV_table.tsv", sep="\t", index=False)
    found, _ = scan(str(res))
    assert [f.dtype for f in found] == ["amplicon_table"]
    from omiweave.io.readers import read_metatdenovo
    long = pd.DataFrame({"orf": ["a", "b", "a"], "chr": "c", "length": 3, "sample": ["S1", "S2_1", "X9"],
                         "count": [1, 2, 3], "tpm": 1.0})
    long.to_csv(tmp_path / "m.counts.tsv.gz", sep="\t", index=False)
    imp = read_metatdenovo(str(tmp_path / "m.counts.tsv.gz"), keep_samples={"S1", "S2"})
    assert sorted(imp.values.columns) == ["S1", "S2"]
    assert any("S2_1 → S2" in n for n in imp.notes) and any("X9" in n for n in imp.notes)
    from omiweave.demo import write_demo
    m = build_project(load_config(write_demo(str(tmp_path / "demo"), "gut")))
    first = list(m.mod)[0]
    m.mod["tiny"] = m.mod[first][:1].copy()
    m.mod["tiny"].uns["omiweave"] = dict(m.mod[first].uns["omiweave"])
    m.update()
    r = concordance(m, permutations=9)
    assert any("tiny" in c for c in r.caveats)


def _fake_nextflow(run_dir, args, profile, log):
    """Stand-in for run.sh in tests: writes the files the real pipeline writes (D-044); mag 'fails'."""
    rng = np.random.default_rng(1)
    samples = list(pd.read_csv(os.path.join(run_dir, "samples.tsv"), sep="\t").iloc[:, 0])
    res = os.path.join(run_dir, "results")
    kind = os.path.basename(run_dir)
    open(log, "w").write(f"fake {kind} {args} {profile}\n")
    if kind == "mag":
        return 1
    if kind == "ampliseq":
        os.makedirs(os.path.join(res, "dada2"), exist_ok=True)
        asv = [f"h{i}" for i in range(12)]
        t = pd.DataFrame(rng.poisson(30, (12, len(samples))), index=asv, columns=samples)
        t.index.name = "ASV_ID"
        t.to_csv(os.path.join(res, "dada2/ASV_table.tsv"), sep="\t")
        pd.DataFrame({"ASV_ID": asv, "Domain": "Bacteria", "Phylum": ["Bacillota", "Pseudomonadota"] * 6,
                      "Genus": [f"G{i % 6}" for i in range(12)]}).to_csv(
            os.path.join(res, "dada2/ASV_tax_species.silva.tsv"), sep="\t", index=False)
    else:
        os.makedirs(os.path.join(res, "bracken"), exist_ok=True)
        b = pd.DataFrame({"name": [f"Species {i}" for i in range(8)], "taxonomy_id": range(100, 108),
                          "taxonomy_lvl": "S"})
        for s in samples:
            b[f"{s}_db1.bracken.tsv_num"] = rng.poisson(50, 8)
            b[f"{s}_db1.bracken.tsv_frac"] = 0.1
        b.to_csv(os.path.join(res, "bracken/bracken_db1_combined_reports.txt"), sep="\t", index=False)
    return 0


def test_auto_reads_to_report_and_watch(tmp_path):
    """D-044: `auto` prepares, runs every pipeline (a failed one does not stop the others), merges the finished runs
    into one project, runs every analysis and writes the report, status.json and SUMMARY.md; `watch` runs it once
    the inbox settles, leaves out samples missing from the sample table and does nothing when nothing changed."""
    import json
    from omiweave.auto import auto, watch
    S = [f"S{i}" for i in range(1, 7)]
    reads = pd.DataFrame([[s, d, "illumina", f"r/{s}_{d}_R1.fastq.gz", f"r/{s}_{d}_R2.fastq.gz"]
                          for s in S for d in ("amplicon", "metagenome")],
                         columns=["sample", "data", "platform", "fastq_1", "fastq_2"])
    reads.to_csv(tmp_path / "reads.tsv", sep="\t", index=False)
    pd.DataFrame({"sample_id": S, "site": ["A", "A", "A", "B", "B", "B"], "depth": range(6)}).to_csv(
        tmp_path / "samples.tsv", sep="\t", index=False)
    pd.DataFrame({"tool": ["bracken"], "db_name": ["db1"], "db_params": [""], "db_path": ["/db"]}).to_csv(
        tmp_path / "db.csv", index=False)
    out = tmp_path / "auto"
    s = auto(str(tmp_path / "reads.tsv"), str(tmp_path / "samples.tsv"), str(out), execute=_fake_nextflow,
             databases=str(tmp_path / "db.csv"), skip_cutadapt=True, nextflow_args=["-c", "x.config"])
    assert {k: v["state"] for k, v in s["runs"].items()} == {"ampliseq": "done", "mag": "failed", "taxprofiler_short": "done"}
    assert s["ok"] is False and s["analyses"]["failed"] == 0 and s["analyses"]["ok"] > 5
    assert os.path.exists(out / "project/results/omiweave_report.html")
    cfg = load_config(str(out / "project/omiweave.yaml"))
    assert sorted(l.name for l in cfg.layers) == ["amplicon", "bracken_db1"] and cfg.groups == ["site"]
    assert json.load(open(out / "status.json"))["runs"]["mag"]["exit_code"] == 1
    assert "| mag | failed (exit 1)" in (out / "SUMMARY.md").read_text()
    summary = (out / "SUMMARY.md").read_text()
    assert "## Layers" in summary and "- amplicon: 6 samples × " in summary      # per-layer shapes (ST-028 A4)
    # watch: an inbox of paired reads; S7 is not in the sample table yet
    inbox = tmp_path / "inbox"
    inbox.mkdir()
    for smp in S[:3] + ["S7"]:
        for r in ("R1", "R2"):
            (inbox / f"{smp}_{r}_001.fastq.gz").write_bytes(b"")
    logs = []
    w = watch(str(inbox), str(tmp_path / "samples.tsv"), str(tmp_path / "w"), settle_minutes=0, once=True,
              log=logs.append, execute=_fake_nextflow, databases=str(tmp_path / "db.csv"), pipelines=["taxprofiler"])
    assert w is not None and w["runs"]["taxprofiler_short"]["state"] == "done"
    assert any("S7" in m for m in logs)
    assert set(pd.read_csv(tmp_path / "w/reads_used.tsv", sep="\t")["sample"]) == {"S1", "S2", "S3"}
    assert watch(str(inbox), str(tmp_path / "samples.tsv"), str(tmp_path / "w"), settle_minutes=0, once=True,
                 log=logs.append, execute=_fake_nextflow, databases=str(tmp_path / "db.csv"),
                 pipelines=["taxprofiler"]) is None                       # nothing new
    (inbox / "S4_R1_001.fastq.gz").write_bytes(b"")
    (inbox / "S4_R2_001.fastq.gz").write_bytes(b"")
    assert watch(str(inbox), str(tmp_path / "samples.tsv"), str(tmp_path / "w"), settle_minutes=60, once=True,
                 log=logs.append, execute=_fake_nextflow) is None          # still arriving: waits
    assert "waiting until nothing changes" in logs[-1]


def test_watch_retries_and_picks_up_late_samples(tmp_path, monkeypatch):
    """ST-028 W1–W5: a relative inbox path works; a failed run is not marked processed and is repeated after a change
    or READY; a sample added to the sample table later is run then; a quiet check logs 'nothing new'."""
    from omiweave.auto import watch
    monkeypatch.chdir(tmp_path)
    (tmp_path / "inbox").mkdir()
    for smp in ("S1", "S2", "S3", "S7"):
        for r in ("R1", "R2"):
            (tmp_path / "inbox" / f"{smp}_{r}_001.fastq.gz").write_bytes(b"")
    pd.DataFrame({"sample_id": ["S1", "S2", "S3"], "site": ["A", "A", "B"]}).to_csv("samples.tsv", sep="\t", index=False)
    pd.DataFrame({"tool": ["bracken"], "db_name": ["db1"], "db_params": [""], "db_path": ["/db"]}).to_csv("db.csv", index=False)
    calls = []

    def failing(run_dir, args, profile, log):        # the pipeline fails the first time
        calls.append(run_dir)
        return 1 if len(calls) == 1 else _fake_nextflow(run_dir, args, profile, log)

    logs = []
    kw = dict(settle_minutes=0, once=True, log=logs.append, execute=failing, databases="db.csv", pipelines=["taxprofiler"])
    w = watch("inbox", "samples.tsv", "w", **kw)                         # relative paths (W1)
    assert w["runs"]["taxprofiler_short"]["state"] == "failed"
    assert watch("inbox", "samples.tsv", "w", **kw) is None and "nothing new" in logs[-1]   # W5; no endless retries
    (tmp_path / "inbox/READY").write_text("")
    w = watch("inbox", "samples.tsv", "w", **kw)                         # READY repeats the failed run (W2)
    assert w["runs"]["taxprofiler_short"]["state"] == "done" and not (tmp_path / "inbox/READY").exists()
    assert watch("inbox", "samples.tsv", "w", **kw) is None and "S7" in logs[-1]
    import time
    time.sleep(1.1)                                                      # a new modification time
    pd.DataFrame({"sample_id": ["S1", "S2", "S3", "S7"], "site": ["A", "A", "B", "B"]}).to_csv(
        "samples.tsv", sep="\t", index=False)
    w = watch("inbox", "samples.tsv", "w", **kw)                         # S7 now in the table: run (W4)
    assert w is not None and set(pd.read_csv("w/reads_used.tsv", sep="\t")["sample"]) == {"S1", "S2", "S3", "S7"}
    assert watch("inbox", "samples.tsv", "w", **kw) is None


def test_protein_databases_per_sample(tmp_path):
    """D-047: one search database per sample from its own assembly proteins (or its MAGs), shared proteomes and
    contaminants added to each, identical sequences once, a pooled database, a protein → sample/MAG map; missing
    protein files and unknown samples are explained."""
    import gzip
    from omiweave.protdb import build, read_fasta
    res = tmp_path / "mag"
    (res / "Annotation/Prodigal").mkdir(parents=True)
    (res / "Annotation/Prodigal/MEGAHIT/S2").mkdir(parents=True)
    files = {"S1": "MEGAHIT-S1.faa.gz",                                  # layout in the docs
             "S2": "MEGAHIT/S2/MEGAHIT-S2_prodigal.faa.gz"}              # layout mag 5.5 writes (ST-030 G1)
    for smp, seqs in {"S1": ["MKLV*", "MAAA", "MSHARED"], "S2": ["MPPP", "MSHARED"]}.items():
        with gzip.open(res / "Annotation/Prodigal" / files[smp], "wt") as fh:
            for i, q in enumerate(seqs):
                fh.write(f">k141_{i}_1 # 1 # 300 # 1\n{q}\n")
    for b, seqs in {"MEGAHIT-MetaBAT2-S1.1": ["MKLV"], "MEGAHIT-MetaBAT2-S2.4": ["MPPP"],
                    "SPAdes-MetaBAT2-S1.2": ["MKLV"]}.items():         # same protein in a bin of another assembly
        d = res / "Annotation/Prokka" / b.split("-")[0] / b
        d.mkdir(parents=True)
        (d / f"{b}.faa").write_text("".join(f">PROKKA_{i:05d} hypothetical\n{q}\n" for i, q in enumerate(seqs)))
    d = res / "Annotation/Prokka/MEGAHIT/MEGAHIT-CONCOCT-S2_0"            # CONCOCT bins end in _<n> (ST-030 G2)
    d.mkdir(parents=True)
    (d / "MEGAHIT-CONCOCT-S2_0.faa").write_text(">PROKKA_00001 x\nMCCC\n")
    (d / "MEGAHIT-CONCOCT-S2_0.tmp.123.faa").write_text(">tmp\nMTMP\n")  # Prokka leftovers are skipped (G5)
    (tmp_path / "host.fasta").write_text(">sp|P1|HOST human protein\nMHOST\n>sp|P2|DUP\nMSHARED\n")
    (tmp_path / "crap.fasta").write_text(">sp|P00761|TRYP_PIG Trypsin\nMTRYP\n>sp|ALBU_BOVIN|\nMALB\n")
    out = tmp_path / "db"
    summ = build(str(out), mag_results=str(res), shared=[str(tmp_path / "host.fasta")],
                 contaminants=str(tmp_path / "crap.fasta"))
    s1 = dict(read_fasta(str(out / "S1.fasta")))
    assert len(s1) == 6 and "MKLV" in s1.values()                    # 3 own + MHOST + 2 cRAP; MSHARED once
    assert any(k.startswith("S1_MEGAHIT-S1_k141_0_1") for k in s1) and any(k.startswith("CONTAM_") for k in s1)
    row = summ.set_index("sample").loc["S1"]
    assert (row["from the sample"], row["shared"], row["contaminants"], row["identical sequences merged"]) == (3, 1, 2, 1)
    pooled = list(read_fasta(str(out / "all_samples.fasta")))
    assert len(pooled) == len({q for _, q in pooled}) == 7               # MKLV MAAA MSHARED MPPP MHOST MTRYP MALB
    m = pd.read_csv(out / "protein_map.tsv", sep="\t")
    assert set(m["source"]) == {"mag_assembly", "user", "contaminant"}
    assert set(m.loc[m["source"] == "mag_assembly", "sample"]) == {"S1", "S2"}
    assert set(m.loc[m["source"] != "mag_assembly", "sample"]) == {"*"}           # shared rows listed once (G3)
    assert m["accession"].is_unique and not any(a.endswith("_") for a in m["accession"])   # N5
    b = build(str(tmp_path / "db_bins"), mag_results=str(res), mag_source="bins", contaminants=False)
    mb = pd.read_csv(tmp_path / "db_bins/protein_map.tsv", sep="\t")
    assert set(mb["mag_or_bin"]) == {"MEGAHIT-MetaBAT2-S1.1", "MEGAHIT-MetaBAT2-S2.4", "MEGAHIT-CONCOCT-S2_0"}
    assert mb.set_index("mag_or_bin").loc["MEGAHIT-MetaBAT2-S1.1", "also_in"] == "SPAdes-MetaBAT2-S1.2"   # N4
    assert set(b["sample"]) - {"all_samples (pooled)"} == {"S1", "S2"} and "MTMP" not in dict(read_fasta(str(tmp_path / "db_bins/S2.fasta"))).values()
    with pytest.raises(ValueError, match="no proteins for these samples"):
        build(str(tmp_path / "x"), mag_results=str(res), samples=["S9"], contaminants=False)
    with pytest.raises(ValueError, match="no protein files"):
        (tmp_path / "empty_results").mkdir()
        build(str(tmp_path / "y"), mag_results=str(tmp_path / "empty_results"), contaminants=False)


def test_metatdenovo_function_layers(tmp_path):
    """D-048 (ST-027): metatdenovo ORF reads summed per function. KO: score ≥ the KO's threshold only, no threshold =
    not assigned, the highest-scoring significant KO per ORF; CAZy: ≥ 2 dbCAN tools, eCAMI suffix removed, several
    families share the reads; COG: letters share the reads. locus_consolidate uses the ORF caller's annotations."""
    from omiweave.upstream import scan
    res = tmp_path / "results"
    (res / "summary_tables").mkdir(parents=True)
    counts = pd.DataFrame({"orf": ["k1_1", "k1_1", "k2_1", "k3_1", "k3_1"], "chr": ["k1", "k1", "k2", "k3", "k3"],
                           "start": 1, "end": 300, "strand": "+", "length": 300,
                           "sample": ["S1", "S2", "S1", "S1", "S2"], "count": [10, 20, 7, 4, 6], "tpm": 1.0})
    for set_ in ("prodigal", "locus_consolidate"):
        counts.to_csv(res / f"summary_tables/megahit.{set_}.counts.tsv.gz", sep="\t", index=False)
    pd.DataFrame({"orf": ["k1_1", "k1_1", "k2_1", "k3_1"], "ko": ["K00001", "K00002", "K00003", "K00004"],
                  "thrshld": ["50", "30", "", "100"], "score": [80, 90, 200, 20], "evalue": 1e-20,
                  "ko_definition": ["alpha", "beta", "gamma", "delta"]}).to_csv(
        res / "summary_tables/megahit.prodigal.kofamscan.tsv.gz", sep="\t", index=False)
    pd.DataFrame({"orf": ["k1_1", "k2_1"], "EC#": "-", "dbCAN_hmm": "-", "dbCAN_sub": "-", "DIAMOND": "-",
                  "#ofTools": [3, 1], "Recommend Results": ["GH29_e171|CBM32_e372", "GT2"], "Substrate": "-"}).to_csv(
        res / "summary_tables/megahit.prodigal.dbcan.tsv.gz", sep="\t", index=False)
    pd.DataFrame({"orf": ["k1_1", "k3_1"], "COG_category": ["KT", "-"], "KEGG_ko": ["ko:K00002", "-"]}).to_csv(
        res / "summary_tables/megahit.prodigal.emapper.tsv.gz", sep="\t", index=False)
    found, notes = scan(str(res))
    by = {f.name: f for f in found}
    assert set(by) == {"mt_megahit", "mt_megahit_ko", "mt_megahit_cazy", "mt_megahit_cog"}, list(by)
    assert by["mt_megahit_ko"].files["annotation"].endswith("megahit.prodigal.kofamscan.tsv.gz")
    assert by["mt_megahit_ko"].files["table"].endswith("locus_consolidate.counts.tsv.gz")
    pd.DataFrame({"sample_id": ["S1", "S2"]}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    from omiweave.wizard import layer_entry, make_config, save_config
    layers = {f.name: layer_entry(f.dtype, f.files, options=f.options) for f in found}
    cfg = load_config(save_config(make_config("x", str(tmp_path / "samples.tsv"), "sample_id", [], [], layers,
                                              base=str(tmp_path)), str(tmp_path)))
    m = build_project(cfg)
    ko = m.mod["mt_megahit_ko"]
    assert list(ko.var_names) == ["K00002"] and ko.var.loc["K00002", "description"] == "beta"
    assert ko.to_df().loc["S1", "K00002"] == 10 and ko.uns["omiweave"]["feature_type"] == "function"
    assert any("1 of 3 ORFs have a KO assignment" in n for n in ko.uns["omiweave"]["notes"])
    cz = m.mod["mt_megahit_cazy"].to_df()
    assert sorted(cz.columns) == ["CBM32", "GH29"] and cz.loc["S2", "GH29"] == 10       # 20 reads shared by 2 families
    cog = m.mod["mt_megahit_cog"]
    assert cog.to_df().loc["S1", "K"] == 5 and cog.var.loc["T", "description"] == "Signal transduction mechanisms"
    assert cog.uns["omiweave"]["kind"] == "estimated_counts"
    from omiweave.io.readers import read_metatdenovo
    best = read_metatdenovo(str(res / "summary_tables/megahit.prodigal.counts.tsv.gz"),
                            annotation=str(res / "summary_tables/megahit.prodigal.kofamscan.tsv.gz"), function="ko",
                            kofam="best")
    assert sorted(best.values.index) == ["K00002", "K00003", "K00004"]                 # top hit per ORF, no threshold


def test_quantms_tmt_dia_readers(tmp_path):
    """ST-034: MSstats tables (LFQ/DIA and TMT) are summarised to proteins per BioReplicate by median polish, which
    recovers a simulated 4-fold change from peptides with different ionisation; TMT fractions of one mixture count
    once; DIA-NN pg_matrix runs are named via the SDRF; scan picks the right table per mode."""
    from omiweave.io.readers import read_msstats, read_diann_matrix, _median_polish
    from omiweave.catalog import detect
    from omiweave.upstream import scan
    m = np.array([[10.0, 12, np.nan], [20, 22, 21], [15, 17, 16]])   # additive: column effects 0, +2, +1
    est = _median_polish(m)
    assert np.allclose(est - est[0], [0, 2, 1])
    rng = np.random.default_rng(1)
    rows = []
    for prot, fc in (("P1", 4.0), ("P2", 1.0), ("DECOY_P9", 1.0)):
        for k in range(5):
            base = 2 ** rng.uniform(18, 26)                        # peptides ionise very differently
            for i, smp in enumerate(["A1", "A2", "B1", "B2"]):
                f = fc if smp.startswith("B") else 1.0
                if prot == "P1" and k == 0 and smp == "A2":
                    continue                                       # one missing value
                rows.append([prot, f"PEP{prot}{k}", 2, "NA", 0, "L", smp[0], smp, f"run{i}", base * f * rng.normal(1, .02)])
    lfq = pd.DataFrame(rows, columns=["ProteinName", "PeptideSequence", "PrecursorCharge", "FragmentIon",
                                      "ProductCharge", "IsotopeLabelType", "Condition", "BioReplicate", "Run",
                                      "Intensity"])
    lfq.to_csv(tmp_path / "out_msstats.csv", index=False)
    imp = read_msstats(str(tmp_path / "out_msstats.csv"))
    assert sorted(imp.values.index) == ["P1", "P2"] and sorted(imp.values.columns) == ["A1", "A2", "B1", "B2"]
    lfc = np.log2(imp.values[["B1", "B2"]].mean(axis=1) / imp.values[["A1", "A2"]].mean(axis=1))
    assert abs(lfc["P1"] - 2) < 0.1 and abs(lfc["P2"]) < 0.1 and imp.kind == "intensity"
    assert detect(str(tmp_path / "out_msstats.csv"))[0] == "msstats"
    # TMT: 2 mixtures × 2 fractions, channels → BioReplicate
    t = []
    for mix in (1, 2):
        for frac in (1, 2):
            for prot, fc in (("P1", 4.0), ("P2", 1.0)):
                for k in range(4):
                    base = 2 ** (20 + k)
                    for ch, smp in (("126", f"A{mix}"), ("127N", f"B{mix}")):
                        f = fc if smp.startswith("B") else 1.0
                        t.append([prot, f"PEP{prot}{k}", 2, f"P{k}_{frac}", mix, 1, f"m{mix}_f{frac}", ch,
                                  smp[0], smp, base * f * (0.5 if frac == 2 else 1)])
    pd.DataFrame(t, columns=["ProteinName", "PeptideSequence", "Charge", "PSM", "Mixture", "TechRepMixture", "Run",
                             "Channel", "Condition", "BioReplicate", "Intensity"]).to_csv(tmp_path / "tmt.csv", index=False)
    it = read_msstats(str(tmp_path / "tmt.csv"))
    assert sorted(it.values.columns) == ["A1", "A2", "B1", "B2"]
    assert abs(np.log2(it.values.loc["P1", "B1"] / it.values.loc["P1", "A1"]) - 2) < 1e-6
    assert any("reference-channel" in n for n in it.notes)
    # DIA-NN pg_matrix + SDRF
    pg = pd.DataFrame({"Protein.Group": ["P1", "P2;P3", "DECOY_P9"], "Protein.Ids": ["P1", "P2;P3", "x"],
                       "Protein.Names": ["a", "b", "c"], "Genes": ["g1", "g2", "g3"],
                       "First.Protein.Description": ["d1", "d2", "d3"],
                       "/data/run_1.mzML": [100.0, 50, 1], "/data/run_2.mzML": [400.0, 0, 1]})
    (tmp_path / "dia/diannsummary").mkdir(parents=True)
    pg.to_csv(tmp_path / "dia/diannsummary/diann_report.pg_matrix.tsv", sep="\t", index=False)
    pd.DataFrame({"source name": ["S1", "S2"], "comment[data file]": ["run_1.raw", "run_2.raw"]}).to_csv(
        tmp_path / "design.sdrf.tsv", sep="\t", index=False)
    idia = read_diann_matrix(str(tmp_path / "dia/diannsummary/diann_report.pg_matrix.tsv"), str(tmp_path / "design.sdrf.tsv"))
    assert list(idia.values.columns) == ["S1", "S2"] and list(idia.values.index) == ["P1", "P2;P3"]
    assert np.isnan(idia.values.loc["P2;P3", "S2"])                  # 0 = not quantified
    assert detect(str(tmp_path / "dia/diannsummary/diann_report.pg_matrix.tsv"))[0] == "diann"
    # scan: DIA folder → the pg_matrix (MSstats table noted, not added); TMT folder → the MSstats table
    (tmp_path / "dia/convert2msstats").mkdir()
    lfq.to_csv(tmp_path / "dia/convert2msstats/out_msstats.csv", index=False)
    found, notes = scan(str(tmp_path / "dia"))
    assert [f.dtype for f in found] == ["diann"] and any("out_msstats.csv not added" in n for n in notes)
    (tmp_path / "tmt/msstatsconverter").mkdir(parents=True)
    os.replace(tmp_path / "tmt.csv", tmp_path / "tmt/msstatsconverter/out_msstats.csv")
    found, _ = scan(str(tmp_path / "tmt"))
    assert [(f.dtype, f.name) for f in found] == [("msstats", "proteins_tmt")]


def test_proteins_linked_to_mag_taxonomy(tmp_path):
    """D-051: protein-db writes protein_taxonomy.tsv (assembly proteins → contig → bins → GTDB-Tk lineage; bins mode
    → bin + also_in); a metaproteome layer with `protein_taxonomy` gets MAG and lineage per protein group (LCA when
    members differ) and `aggregate_by: mag` sums intensities per MAG."""
    import gzip
    from omiweave.config import config_from_dict
    from omiweave.model import build_project
    from omiweave.protdb import build, lca
    assert lca(["d__Bacteria;p__Bacillota;g__X", "d__Bacteria;p__Bacillota;g__Y"])["phylum"] == "Bacillota"
    assert lca(["d__Bacteria;p__Bacillota;g__X", "d__Bacteria;p__Bacillota;g__Y"])["genus"] is None
    res = tmp_path / "mag"
    (res / "Annotation/Prodigal/MEGAHIT/S1").mkdir(parents=True)
    with gzip.open(res / "Annotation/Prodigal/MEGAHIT/S1/MEGAHIT-S1_prodigal.faa.gz", "wt") as fh:
        fh.write(">c1_1\nMAAA\n>c1_2\nMBBB\n>c2_1\nMCCC\n>c3_1\nMDDD\n")
    (res / "GenomeBinning/MetaBAT2/bins").mkdir(parents=True)
    with gzip.open(res / "GenomeBinning/MetaBAT2/bins/MEGAHIT-MetaBAT2-S1.1.fa.gz", "wt") as fh:
        fh.write(">c1\nACGT\n")
    with gzip.open(res / "GenomeBinning/MetaBAT2/bins/MEGAHIT-MetaBAT2-S1.2.fa.gz", "wt") as fh:
        fh.write(">c2\nACGT\n")
    with gzip.open(res / "GenomeBinning/MetaBAT2/bins/MEGAHIT-MetaBAT2-S1.unbinned.fa.gz", "wt") as fh:
        fh.write(">c3\nACGT\n")
    (res / "Taxonomy/GTDB-Tk").mkdir(parents=True)
    pd.DataFrame({"user_genome": ["MEGAHIT-MetaBAT2-S1.1.fa", "MEGAHIT-MetaBAT2-S1.2.fa"],
                  "classification": ["d__Bacteria;p__Bacillota;c__Bacilli;o__O;f__F;g__Bacillus;s__Bacillus subtilis",
                                     "d__Bacteria;p__Bacillota;c__Clostridia;o__O2;f__F2;g__G2;s__"]}).to_csv(
        res / "Taxonomy/GTDB-Tk/gtdbtk_summary.tsv", sep="\t", index=False)
    (tmp_path / "crap.fasta").write_text(">sp|TRYP|\nMTRYP\n")
    build(str(tmp_path / "db"), mag_results=str(res), contaminants=str(tmp_path / "crap.fasta"))
    t = pd.read_csv(tmp_path / "db/protein_taxonomy.tsv", sep="\t", keep_default_na=False).set_index("accession")
    a = lambda o: f"S1_MEGAHIT-S1_{o}"                               # noqa: E731
    assert t.at[a("c1_1"), "mag"] == "MEGAHIT-MetaBAT2-S1.1" and t.at[a("c1_1"), "genus"] == "Bacillus"
    assert t.at[a("c3_1"), "mag"] == "" and t.at[a("c3_1"), "domain"] == ""      # unbinned contig
    assert "CONTAM_sp_TRYP" not in t.index
    # a metaproteome layer: c1_1;c1_2 (same MAG), c1_1;c2_1 (two MAGs → LCA = Bacillota), c3_1, a contaminant
    feats = [f"{a('c1_1')};{a('c1_2')}", f"{a('c1_1')};{a('c2_1')}", a("c3_1"), "CONTAM_sp_TRYP"]
    tab = pd.DataFrame({"protein": feats, "S1": [100.0, 50, 30, 20], "S2": [200.0, 50, 30, 20]})
    tab.to_csv(tmp_path / "prot.tsv", sep="\t", index=False)
    pd.DataFrame({"sample_id": ["S1", "S2"]}).to_csv(tmp_path / "s.tsv", sep="\t", index=False)
    base = {"format": "feature_table", "table": "prot.tsv", "omic": "protein", "assay": "metaproteome",
            "feature_type": "protein", "kind": "intensity", "protein_taxonomy": "db/protein_taxonomy.tsv"}
    cfg = config_from_dict({"samples": "s.tsv", "layers": {"p": base, "p_mag": {**base, "aggregate_by": "mag"}}},
                           str(tmp_path))
    mdata = build_project(cfg)
    v = mdata.mod["p"].var
    assert v.loc[feats[0], "mag"] == "MEGAHIT-MetaBAT2-S1.1" and v.loc[feats[0], "species"] == "Bacillus subtilis"
    assert v.loc[feats[1], "mag"] == "several MAGs" and v.loc[feats[1], "phylum"] == "Bacillota"
    assert pd.isna(v.loc[feats[1], "class"]) and pd.isna(v.loc[feats[3], "domain"])
    agg = mdata.mod["p_mag"]
    assert set(agg.var_names) == {"MEGAHIT-MetaBAT2-S1.1", "several MAGs"}
    assert float(agg[agg.obs_names == "S2", "MEGAHIT-MetaBAT2-S1.1"].X.squeeze()) == 200.0
    assert any("2 with a MAG lineage" in r for r in mdata.uns["omiweave"]["build_log"])
