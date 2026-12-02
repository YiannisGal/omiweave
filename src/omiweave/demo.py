"""Synthetic multi-omics dataset for tests, CI and the app's demo mode.

It imitates a sediment core: 24 depth slices with opposing sulfate/sulfide
gradients, taxa with depth optima, and every layer written in the native
format of a real upstream tool (Emu, MetaXplore OTU table + tree, Bracken,
CoverM + CheckM2 + GTDB-Tk + DRAM, featureCounts, MaxQuant). The numbers are
simulated and carry no biological meaning.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

GENERA = [
    # name, phylum, class, order, family, depth optimum (cm), KOs encoded
    ("Desulfosarcina", "Desulfobacterota", "Desulfobacteria", "Desulfobacterales", "Desulfosarcinaceae", 30, ["K11180", "K11181", "K00394", "K00958"]),
    ("Desulfatiglans", "Desulfobacterota", "Desulfobacteria", "Desulfatiglandales", "Desulfatiglandaceae", 55, ["K11180", "K11181", "K00394"]),
    ("SEEP-SRB1", "Desulfobacterota", "Desulfobacteria", "Desulfobacterales", "Desulfosarcinaceae", 45, ["K11180", "K11181"]),
    ("Methanosarcina", "Halobacteriota", "Methanosarcinia", "Methanosarcinales", "Methanosarcinaceae", 95, ["K00399", "K00401", "K14080"]),
    ("Methanococcoides", "Halobacteriota", "Methanosarcinia", "Methanosarcinales", "Methanosarcinaceae", 85, ["K00399", "K00401", "K14080"]),
    ("Methanomassiliicoccus", "Thermoplasmatota", "Thermoplasmata", "Methanomassiliicoccales", "Methanomassiliicoccaceae", 100, ["K00399", "K14081"]),
    ("Bathyarchaeia_g", "Thermoproteota", "Bathyarchaeia", "B26-1", "B26-1_f", 80, ["K00198"]),
    ("Lokiarchaeia_g", "Asgardarchaeota", "Lokiarchaeia", "Lokiarchaeales", "Lokiarchaeaceae", 105, ["K00198"]),
    ("Anaerolinea", "Chloroflexota", "Anaerolineae", "Anaerolineales", "Anaerolineaceae", 60, ["K00198", "K01895"]),
    ("Dehalococcoides", "Chloroflexota", "Dehalococcoidia", "Dehalococcoidales", "Dehalococcoidaceae", 75, ["K01895"]),
    ("Sulfurovum", "Campylobacterota", "Campylobacteria", "Campylobacterales", "Sulfurovaceae", 5, ["K17224", "K17222"]),
    ("Thiomicrorhabdus", "Pseudomonadota", "Gammaproteobacteria", "Thiomicrospirales", "Thiomicrospiraceae", 8, ["K17224", "K17222", "K00368"]),
    ("Marinobacter", "Pseudomonadota", "Gammaproteobacteria", "Pseudomonadales", "Marinobacteraceae", 12, ["K00368", "K00376"]),
    ("Sporosarcina", "Bacillota", "Bacilli", "Caryophanales", "Planococcaceae", 40, ["K01915", "K01895"]),
    ("Clostridium", "Bacillota", "Clostridia", "Clostridiales", "Clostridiaceae", 50, ["K01895", "K00198", "K02588"]),
    ("Bacteroides", "Bacteroidota", "Bacteroidia", "Bacteroidales", "Bacteroidaceae", 35, ["K01915"]),
    ("Lutibacter", "Bacteroidota", "Bacteroidia", "Flavobacteriales", "Flavobacteriaceae", 15, ["K01915"]),
    ("Pirellula", "Planctomycetota", "Planctomycetia", "Pirellulales", "Pirellulaceae", 20, ["K01915"]),
    ("Aminicenantes_g", "Acidobacteriota", "Aminicenantia", "Aminicenantales", "Aminicenantaceae", 70, ["K00198"]),
    ("Atribacter", "Atribacterota", "Atribacteria", "Atribacterales", "Atribacteraceae", 90, ["K00198", "K01895"]),
]
HOUSEKEEPING = ["K01915", "K01895", "K00198", "K02588", "K03043", "K03046", "K02358", "K01872"]


def make_demo(outdir: str, seed: int = 7) -> str:
    """Write the demo dataset to `outdir`; return the path of its config YAML."""
    rng = np.random.default_rng(seed)
    os.makedirs(outdir, exist_ok=True)
    n = 24
    depth = np.arange(n) * 5 + 2.5
    sids = [f"S{i + 1:02d}" for i in range(n)]
    zone = np.where(depth < 40, "upper", np.where(depth < 80, "middle", "lower"))
    sulfate = np.clip(28 * np.exp(-depth / 35) + rng.normal(0, 0.8, n), 0.2, None)
    sulfide = np.clip(46 * (1 - np.exp(-depth / 40)) + rng.normal(0, 2, n), 0, None)
    toc = 3.5 + 0.01 * depth + rng.normal(0, 0.2, n)
    samples = pd.DataFrame({"sample_id": sids, "depth_cm": depth, "zone": zone,
                            "sulfate_mM": sulfate.round(2), "sulfide_mgL": sulfide.round(1),
                            "TOC_pct": toc.round(2), "salinity_psu": (28 + rng.normal(0, 0.5, n)).round(1)})
    samples.to_csv(f"{outdir}/samples.tsv", sep="\t", index=False)

    # true genus abundances: Gaussian depth response x lognormal noise
    G = len(GENERA)
    opt = np.array([g[5] for g in GENERA], float)
    base = rng.lognormal(0, 0.8, G)
    true = np.exp(-((depth[:, None] - opt[None, :]) ** 2) / (2 * 22 ** 2)) * base[None, :]
    true = true * rng.lognormal(0, 0.35, true.shape)
    true = true / true.sum(axis=1, keepdims=True)
    gnames = [g[0] for g in GENERA]

    def multinom(p, depth_reads):
        return np.vstack([rng.multinomial(depth_reads, row / row.sum()) for row in p])

    # --- ONT full-length 16S, Emu genus counts (ont16s output)
    c = multinom(true, 20000)
    emu = pd.DataFrame({"superkingdom": ["Archaea" if g[1] in {"Halobacteriota", "Thermoplasmatota", "Thermoproteota", "Asgardarchaeota"} else "Bacteria" for g in GENERA],
                        "phylum": [g[1] for g in GENERA], "class": [g[2] for g in GENERA],
                        "order": [g[3] for g in GENERA], "family": [g[4] for g in GENERA], "genus": gnames})
    emu = pd.concat([emu, pd.DataFrame(c.T, columns=sids)], axis=1)
    emu.to_csv(f"{outdir}/emu-combined-genus-counts.tsv", sep="\t", index=False)

    # --- Illumina 16S V3-V4, OTU table (MetaXplore format) + taxonomy + tree; 2-4 OTUs per genus
    otu_rows, tax_rows, parent = [], [], []
    for gi, g in enumerate(GENERA):
        for k in range(rng.integers(2, 5)):
            otu_rows.append(f"Otu{len(otu_rows) + 1:03d}")
            dom = emu.loc[gi, "superkingdom"]
            tax_rows.append(f"d__{dom};p__{g[1]};c__{g[2]};o__{g[3]};f__{g[4]};g__{g[0]};s__")
            parent.append(gi)
    parent = np.array(parent)
    split = rng.dirichlet(np.ones(len(parent)) * 2)
    p_otu = true[:, parent] * split[None, :]
    # short-read primer bias: archaea under-represented
    bias = np.where(np.isin([GENERA[i][1] for i in parent], ["Halobacteriota", "Thermoplasmatota", "Thermoproteota", "Asgardarchaeota"]), 0.4, 1.0)
    p_otu = p_otu * bias
    oc = multinom(p_otu, 30000)
    otu = pd.DataFrame(oc.T, index=otu_rows, columns=sids)
    otu.index.name = "OTU_ID"
    otu.to_csv(f"{outdir}/otu_table.tsv", sep="\t")
    pd.DataFrame({"OTU_ID": otu_rows, "Taxon": tax_rows}).to_csv(f"{outdir}/taxonomy.tsv", sep="\t", index=False)
    from scipy.cluster.hierarchy import average
    from skbio import TreeNode
    emb = np.vstack([rng.normal(parent[i] * 3, 1, 4) for i in range(len(otu_rows))])
    tree = TreeNode.from_linkage_matrix(average(emb), otu_rows)
    with open(f"{outdir}/tree.nwk", "w", encoding="utf-8") as fh:
        fh.write(str(tree).strip() + "\n")

    # --- Illumina shotgun read profile, Bracken species table
    bc = multinom(true, 50000)
    br = pd.DataFrame({"name": [f"{g} sp." for g in gnames], "taxonomy_id": np.arange(G) + 1000, "taxonomy_lvl": "S"})
    for j, s in enumerate(sids):
        br[f"{s}.bracken_num"] = bc[j]
        br[f"{s}.bracken_frac"] = (bc[j] / bc[j].sum()).round(5)
    br.to_csv(f"{outdir}/bracken_species.tsv", sep="\t", index=False)

    # --- ONT/hybrid MAGs: CoverM relative abundance, CheckM2, GTDB-Tk, DRAM
    mag_idx = list(range(0, G, 1))[:15]
    mags = [f"MAG_{i + 1:03d}" for i in range(len(mag_idx))]
    mab = true[:, mag_idx] * 100 * 0.6
    cov = pd.DataFrame({"Genome": ["unmapped"] + mags})
    for j, s in enumerate(sids):
        cov[f"{s} Relative Abundance (%)"] = np.r_[100 - mab[j].sum(), mab[j]].round(4)
    cov.to_csv(f"{outdir}/coverm_genome.tsv", sep="\t", index=False)
    pd.DataFrame({"Name": mags, "Completeness": rng.uniform(55, 99, len(mags)).round(2),
                  "Contamination": rng.uniform(0.2, 8, len(mags)).round(2),
                  "Genome_Size": rng.integers(1_500_000, 5_000_000, len(mags))}).to_csv(f"{outdir}/checkm2_quality_report.tsv", sep="\t", index=False)
    gt = []
    for m, gi in zip(mags, mag_idx):
        g = GENERA[gi]
        dom = emu.loc[gi, "superkingdom"]
        gt.append({"user_genome": m, "classification": f"d__{dom};p__{g[1]};c__{g[2]};o__{g[3]};f__{g[4]};g__{g[0]};s__"})
    pd.DataFrame(gt).to_csv(f"{outdir}/gtdbtk_summary.tsv", sep="\t", index=False)
    dram = []
    for m, gi in zip(mags, mag_idx):
        kos = set(GENERA[gi][6]) | set(rng.choice(HOUSEKEEPING, 5, replace=False))
        for k, ko in enumerate(sorted(kos)):
            dram.append({"gene": f"{m}_{k + 1}", "fasta": m, "ko_id": ko})
    pd.DataFrame(dram).to_csv(f"{outdir}/dram_annotations.tsv", sep="\t", index=False)

    # --- metagenome KO table (DNA), metatranscriptome genes (RNA), metaproteome (protein)
    kos = sorted({k for g in GENERA for k in g[6]} | set(HOUSEKEEPING))
    gk = np.array([[1.0 if k in g[6] or k in HOUSEKEEPING[:3] else 0.0 for k in kos] for g in GENERA])
    dna_ko = true @ gk
    ko_dna = multinom(dna_ko, 40000)
    pd.DataFrame(ko_dna.T, index=pd.Index(kos, name="KO"), columns=sids).to_csv(f"{outdir}/mg_ko_counts.tsv", sep="\t")
    # expression: dsr and mcr up-regulated relative to gene copy in their zones
    expr = np.ones((n, len(kos)))
    for j, k in enumerate(kos):
        if k in {"K11180", "K11181", "K00394"}:
            expr[:, j] = 1 + 3 * np.exp(-((depth - 40) ** 2) / (2 * 15 ** 2))
        if k in {"K00399", "K00401"}:
            expr[:, j] = 1 + 4 * (depth > 80)
    mt_idx = list(range(0, n, 2))
    rna = (dna_ko * expr)[mt_idx]
    genes, gene_ko = [], []
    for k in kos:
        for r in range(3):
            genes.append(f"contig_{len(genes) + 1}_gene")
            gene_ko.append(k)
    gw = rng.dirichlet(np.ones(3), len(kos)).ravel()
    p_gene = np.repeat(rna, 3, axis=1) * gw[None, :]
    rc = multinom(p_gene, 60000)
    fc = pd.DataFrame({"Geneid": genes, "Chr": "c", "Start": 1, "End": 900, "Strand": "+", "Length": 900})
    for jj, j in enumerate(mt_idx):
        fc[f"/data/bam/{sids[j]}.sorted.bam"] = rc[jj]
    with open(f"{outdir}/metaT_featurecounts.txt", "w", encoding="utf-8") as fh:
        fh.write("# Program:featureCounts v2.0.6\n")
        fc.to_csv(fh, sep="\t", index=False)
    pd.DataFrame({"gene_id": genes, "KO": gene_ko}).to_csv(f"{outdir}/metaT_gene2ko.tsv", sep="\t", index=False)
    mp_idx = list(range(0, n, 3))
    prot = (dna_ko * expr)[mp_idx] * rng.lognormal(0, 0.3, (len(mp_idx), len(kos)))
    lfq = prot / prot.sum(axis=1, keepdims=True) * 1e10
    lfq[lfq < np.quantile(lfq, 0.25)] = 0  # detection limit
    pg = pd.DataFrame({"Protein IDs": [f"PROT_{k}" for k in kos], "Protein names": kos,
                       "Reverse": "", "Potential contaminant": "", "Only identified by site": ""})
    for jj, j in enumerate(mp_idx):
        pg[f"LFQ intensity {sids[j]}"] = lfq[jj].round(0)
    pg = pd.concat([pg, pd.DataFrame([{"Protein IDs": "REV_x", "Reverse": "+", **{f"LFQ intensity {sids[j]}": 1e6 for j in mp_idx}}])])
    pg.to_csv(f"{outdir}/proteinGroups.txt", sep="\t", index=False)
    pd.DataFrame({"protein": [f"PROT_{k}" for k in kos], "KO": kos}).to_csv(f"{outdir}/protein2ko.tsv", sep="\t", index=False)

    # --- isolates
    pd.DataFrame([
        {"isolate_id": "YGCC01", "taxonomy": "d__Bacteria;p__Bacillota;c__Bacilli;o__Caryophanales;f__Planococcaceae;g__Sporosarcina;s__", "linked_mag": "", "best_otu": "", "source_depth_cm": "37.5"},
        {"isolate_id": "YGCC07", "taxonomy": "d__Bacteria;p__Bacillota;c__Clostridia;o__Clostridiales;f__Clostridiaceae;g__Clostridium;s__", "linked_mag": "MAG_015", "best_otu": "", "source_depth_cm": "37.5"},
        {"isolate_id": "YGCC12", "taxonomy": "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Marinobacteraceae;g__Marinobacter;s__", "linked_mag": "MAG_013", "best_otu": "", "source_depth_cm": "37.5"},
    ]).to_csv(f"{outdir}/isolates.tsv", sep="\t", index=False)

    cfg = f"""# OmiWeave demo project (synthetic data)
project: demo_sediment_core
samples: samples.tsv
groups: [zone]
environment: [depth_cm, sulfate_mM, sulfide_mgL, TOC_pct, salinity_psu]
isolates: isolates.tsv

layers:
  amp16s_ont:
    format: emu
    table: emu-combined-genus-counts.tsv
    assay: amplicon
    omic: DNA
    feature_type: taxon
    platform: ONT
    read_type: long
    marker: 16S
    target: Prokaryotes
  amp16s_illumina:
    format: otu_table
    table: otu_table.tsv
    taxonomy: taxonomy.tsv
    tree: tree.nwk
    assay: amplicon
    omic: DNA
    feature_type: taxon
    platform: Illumina
    read_type: short
    marker: 16S
    target: Prokaryotes
  mg_taxa:
    format: bracken
    table: bracken_species.tsv
    assay: metagenome
    omic: DNA
    feature_type: taxon
    platform: Illumina
    read_type: short
  mags:
    format: coverm
    table: coverm_genome.tsv
    checkm2: checkm2_quality_report.tsv
    gtdbtk: gtdbtk_summary.tsv
    genome_functions: dram_annotations.tsv
    assay: mag
    omic: DNA
    feature_type: genome
    platform: hybrid
    read_type: hybrid
  mg_ko:
    format: ko_table
    table: mg_ko_counts.tsv
    assay: metagenome
    omic: DNA
    feature_type: function
    platform: Illumina
    read_type: short
  mt_ko:
    format: featurecounts
    table: metaT_featurecounts.txt
    feature_annotation: metaT_gene2ko.tsv
    aggregate_by: KO
    assay: metatranscriptome
    omic: RNA
    feature_type: function
    platform: Illumina
    read_type: short
  mp_ko:
    format: maxquant
    table: proteinGroups.txt
    feature_annotation: protein2ko.tsv
    aggregate_by: KO
    assay: metaproteome
    omic: protein
    feature_type: function
    platform: MS

analysis:
  rank: genus
  permutations: 199
"""
    path = os.path.join(outdir, "omiweave.yaml")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(cfg)
    return path


# ---------------------------------------------------------------- second demo: host cohort
GUT_GENERA = [
    # genus, species, phylum (SILVA 138), class, order, family, response to disease (log fold), butyrate producer
    ("Faecalibacterium", "prausnitzii", "Firmicutes", "Clostridia", "Oscillospirales", "Ruminococcaceae", -1.6, True),
    ("Roseburia", "intestinalis", "Firmicutes", "Clostridia", "Lachnospirales", "Lachnospiraceae", -1.2, True),
    ("Agathobacter", "rectalis", "Firmicutes", "Clostridia", "Lachnospirales", "Lachnospiraceae", -1.0, True),
    ("Coprococcus", "comes", "Firmicutes", "Clostridia", "Lachnospirales", "Lachnospiraceae", -0.8, True),
    ("Ruminococcus", "gnavus", "Firmicutes", "Clostridia", "Lachnospirales", "Lachnospiraceae", 1.4, False),
    ("Blautia", "obeum", "Firmicutes", "Clostridia", "Lachnospirales", "Lachnospiraceae", 0.0, False),
    ("Dorea", "longicatena", "Firmicutes", "Clostridia", "Lachnospirales", "Lachnospiraceae", 0.2, False),
    ("Clostridium", "bolteae", "Firmicutes", "Clostridia", "Lachnospirales", "Lachnospiraceae", 1.0, False),
    ("Veillonella", "parvula", "Firmicutes", "Negativicutes", "Veillonellales-Selenomonadales", "Veillonellaceae", 1.1, False),
    ("Streptococcus", "salivarius", "Firmicutes", "Bacilli", "Lactobacillales", "Streptococcaceae", 0.6, False),
    ("Bacteroides", "vulgatus", "Bacteroidota", "Bacteroidia", "Bacteroidales", "Bacteroidaceae", 0.3, False),
    ("Bacteroides", "uniformis", "Bacteroidota", "Bacteroidia", "Bacteroidales", "Bacteroidaceae", -0.2, False),
    ("Alistipes", "putredinis", "Bacteroidota", "Bacteroidia", "Bacteroidales", "Rikenellaceae", -1.0, False),
    ("Prevotella", "copri", "Bacteroidota", "Bacteroidia", "Bacteroidales", "Prevotellaceae", -0.4, False),
    ("Parabacteroides", "distasonis", "Bacteroidota", "Bacteroidia", "Bacteroidales", "Tannerellaceae", 0.1, False),
    ("Bifidobacterium", "longum", "Actinobacteriota", "Actinobacteria", "Bifidobacteriales", "Bifidobacteriaceae", -0.3, False),
    ("Akkermansia", "muciniphila", "Verrucomicrobiota", "Verrucomicrobiae", "Verrucomicrobiales", "Akkermansiaceae", -0.6, False),
    ("Escherichia-Shigella", "coli", "Proteobacteria", "Gammaproteobacteria", "Enterobacterales", "Enterobacteriaceae", 1.8, False),
    ("Klebsiella", "pneumoniae", "Proteobacteria", "Gammaproteobacteria", "Enterobacterales", "Enterobacteriaceae", 1.3, False),
    ("Methanobrevibacter", "smithii", "Euryarchaeota", "Methanobacteria", "Methanobacteriales", "Methanobacteriaceae", -0.7, False),
]
# MetaPhlAn (NCBI) phylum names differ from SILVA 138 ones; OmiWeave harmonises them for comparisons (D-023)
_NCBI_PHYLUM = {"Firmicutes": "Firmicutes", "Bacteroidota": "Bacteroidetes", "Actinobacteriota": "Actinobacteria",
                "Verrucomicrobiota": "Verrucomicrobia", "Proteobacteria": "Proteobacteria", "Euryarchaeota": "Euryarchaeota"}
# pathway, description, contributing genera (index into GUT_GENERA, by role)
GUT_PATHWAYS = [
    ("CENTFERM-PWY", "pyruvate fermentation to butanoate", "butyrate"),
    ("PWY-5022", "4-aminobutanoate degradation V", "butyrate"),
    ("PWY-6737", "starch degradation V", "all"),
    ("PWY-1042", "glycolysis IV", "all"),
    ("ANAGLYCOLYSIS-PWY", "glycolysis III (from glucose)", "all"),
    ("COA-PWY", "coenzyme A biosynthesis I", "all"),
    ("PWY-5100", "pyruvate fermentation to acetate and lactate II", "all"),
    ("ENTBACSYN-PWY", "enterobactin biosynthesis", "enterobacteria"),
    ("PWY0-1338", "polymyxin resistance", "enterobacteria"),
    ("PWY-7237", "myo-, chiro- and scyllo-inositol degradation", "all"),
    ("PWY-6629", "superpathway of L-tryptophan biosynthesis", "all"),
    ("METHANOGENESIS-PWY", "methanogenesis from H2 and CO2", "archaea"),
]
GUT_METABOLITES = [
    # name, log fold change in disease, correlated with butyrate producers
    ("butyrate", -1.0, True), ("propionate", -0.4, False), ("acetate", -0.1, False),
    ("deoxycholate", -1.2, True), ("lithocholate", -1.0, True), ("cholate", 1.0, False),
    ("chenodeoxycholate", 0.8, False), ("taurocholate", 0.9, False), ("tryptophan", 0.2, False),
    ("indole-3-propionate", -0.9, True), ("urobilin", -0.6, False), ("nicotinate", 0.4, False),
    ("sphingosine", 0.7, False), ("glycerophosphocholine", 0.3, False), ("hypoxanthine", 0.5, False),
    ("urate", 0.6, False), ("tyramine", -0.2, False), ("cadaverine", 0.4, False),
]


def make_gut_demo(outdir: str, seed: int = 11) -> str:
    """Write a host-associated demo: a case-control cohort with repeated visits (16 subjects x 3
    visits) and four layers (16S ASVs, MetaPhlAn species, HUMAnN pathways, untargeted metabolites).
    Cases carry fewer butyrate producers, more Enterobacteriaceae and higher faecal calprotectin;
    every subject has its own baseline community, so samples of one subject are not independent.
    The numbers are simulated and carry no biological meaning."""
    rng = np.random.default_rng(seed)
    os.makedirs(outdir, exist_ok=True)
    n_sub, n_vis = 16, 3
    subjects = [f"P{i + 1:02d}" for i in range(n_sub)]
    case = np.array([i % 2 == 0 for i in range(n_sub)])
    rows = []
    for i, s in enumerate(subjects):
        age = int(rng.integers(22, 66))
        bmi = round(float(rng.normal(25, 3)), 1)
        for v in range(n_vis):
            rows.append({"sample_id": f"{s}_V{v + 1}", "subject": s, "visit": f"V{v + 1}", "week": 4 * v,
                         "diagnosis": "case" if case[i] else "control", "age": age, "BMI": bmi})
    samples = pd.DataFrame(rows)
    n = len(samples)
    sids = samples["sample_id"].tolist()
    sub_idx = np.repeat(np.arange(n_sub), n_vis)
    is_case = samples["diagnosis"].eq("case").to_numpy()
    # disease activity: cases vary between visits (flares), controls stay low
    activity = np.where(is_case, rng.uniform(0.3, 1.0, n), rng.uniform(0.0, 0.15, n))
    samples["calprotectin_ugg"] = np.round(np.exp(3.2 + 2.6 * activity + rng.normal(0, 0.3, n)), 0)
    samples.to_csv(f"{outdir}/samples.tsv", sep="\t", index=False)

    G = len(GUT_GENERA)
    effect = np.array([g[6] for g in GUT_GENERA])
    base = rng.lognormal(0, 1.0, G)
    subject_offset = rng.normal(0, 0.8, (n_sub, G))           # each person's own community
    logab = np.log(base)[None, :] + subject_offset[sub_idx] + effect[None, :] * activity[:, None] * 1.6
    logab += rng.normal(0, 0.35, (n, G))
    true = np.exp(logab)
    true /= true.sum(axis=1, keepdims=True)

    def multinom(p, depth):
        return np.vstack([rng.multinomial(depth, row / row.sum()) for row in p])

    # --- 16S V4 ASVs (QIIME 2 / DADA2 export: feature table + taxonomy with SILVA lineages)
    asv_parent, asv_ids, taxon = [], [], []
    for gi, g in enumerate(GUT_GENERA):
        for k in range(int(rng.integers(1, 4))):
            asv_parent.append(gi)
            asv_ids.append(f"ASV{len(asv_ids) + 1:03d}")
            dom = "Archaea" if g[2] == "Euryarchaeota" else "Bacteria"
            taxon.append(f"d__{dom}; p__{g[2]}; c__{g[3]}; o__{g[4]}; f__{g[5]}; g__{g[0]}")
    asv_parent = np.array(asv_parent)
    split = rng.dirichlet(np.ones(len(asv_parent)) * 2)
    p_asv = true[:, asv_parent] * split[None, :]
    p_asv[:, asv_parent == G - 1] *= 0.3                      # V4 primers under-detect archaea
    depths = rng.integers(15000, 40000, n)
    ac = np.vstack([rng.multinomial(int(d), row / row.sum()) for d, row in zip(depths, p_asv)])
    ft = pd.DataFrame(ac.T, index=pd.Index(asv_ids, name="#OTU ID"), columns=sids)
    ft.to_csv(f"{outdir}/asv_table.tsv", sep="\t")
    pd.DataFrame({"Feature ID": asv_ids, "Taxon": taxon, "Confidence": rng.uniform(0.8, 1, len(asv_ids)).round(3)}) \
        .to_csv(f"{outdir}/asv_taxonomy.tsv", sep="\t", index=False)

    # --- shotgun: MetaPhlAn 4 merged species table (percent)
    sp = true * 100
    lines = ["#mpa_vJun23_CHOCOPhlAnSGB_202403", "clade_name\t" + "\t".join(sids)]
    for gi, g in enumerate(GUT_GENERA):
        dom = "Archaea" if g[2] == "Euryarchaeota" else "Bacteria"
        lineage = (f"k__{dom}|p__{_NCBI_PHYLUM[g[2]]}|c__{g[3]}|o__{g[4]}|f__{g[5]}|"
                   f"g__{g[0].split('-')[0]}|s__{g[0].split('-')[0]}_{g[1]}")
        lines.append(lineage + "\t" + "\t".join(f"{x:.5f}" for x in sp[:, gi]))
    with open(f"{outdir}/metaphlan_merged.tsv", "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")

    # --- HUMAnN pathway abundance (joined, unstratified + a few stratified rows)
    butyr = np.array([g[7] for g in GUT_GENERA], float)
    entero = np.array([g[5] == "Enterobacteriaceae" for g in GUT_GENERA], float)
    arch = np.array([g[2] == "Euryarchaeota" for g in GUT_GENERA], float)
    weights = {"butyrate": butyr, "enterobacteria": entero, "archaea": arch, "all": np.ones(G)}
    pw = pd.DataFrame({"# Pathway": ["UNMAPPED", "UNINTEGRATED"] + [f"{p}: {d}" for p, d, _ in GUT_PATHWAYS]})
    vals = np.vstack([np.full(n, 0.3), np.full(n, 0.5)] +
                     [(true @ (weights[r] * rng.uniform(0.5, 1.5, G))) * rng.lognormal(0, 0.15, n) * 0.02
                      for _, _, r in GUT_PATHWAYS])
    for j, s in enumerate(sids):
        pw[f"{s}_Abundance"] = vals[:, j].round(6)
    strat = pw.iloc[[2]].copy()
    strat["# Pathway"] = strat["# Pathway"] + "|g__Faecalibacterium.s__Faecalibacterium_prausnitzii"
    pd.concat([pw, strat]).to_csv(f"{outdir}/humann_pathabundance.tsv", sep="\t", index=False)

    # --- untargeted metabolomics (LC-MS peak intensities, metabolites x samples; blank = not detected)
    met = []
    for name, lfc, linked in GUT_METABOLITES:
        driver = (true[:, butyr == 1].sum(axis=1) / true[:, butyr == 1].sum(axis=1).mean()) if linked else 1.0
        lvl = np.exp(rng.normal(14, 1)) * np.exp(lfc * activity) * np.power(driver, 0.8) * rng.lognormal(0, 0.3, n)
        lvl[lvl < np.quantile(lvl, 0.1)] = np.nan                   # below detection
        met.append(lvl)
    mt = pd.DataFrame(np.vstack(met), index=pd.Index([m[0] for m in GUT_METABOLITES], name="metabolite"), columns=sids)
    mt.round(0).to_csv(f"{outdir}/metabolites.tsv", sep="\t")

    cfg = """# OmiWeave demo project 2 (synthetic data): a host-associated case-control cohort,
# 16 subjects sampled at three visits. The numbers are simulated and carry no biological meaning.
project: demo_gut_cohort
samples: samples.tsv
groups: [diagnosis, visit]
environment: [calprotectin_ugg, age, BMI]

layers:
  amp16s:
    format: feature_table
    table: asv_table.tsv
    taxonomy: asv_taxonomy.tsv
    assay: amplicon
    omic: DNA
    feature_type: taxon
    platform: Illumina
    read_type: short
    marker: 16S
    target: Prokaryotes
  mg_taxa:
    format: metaphlan
    table: metaphlan_merged.tsv
    assay: metagenome
    omic: DNA
    feature_type: taxon
    platform: Illumina
    read_type: short
    marker: shotgun
  mg_pathways:
    format: humann
    table: humann_pathabundance.tsv
    assay: metagenome
    omic: DNA
    feature_type: function
    platform: Illumina
    read_type: short
  metabolites:
    format: metabolite_table
    table: metabolites.tsv
    kind: intensity
    assay: metabolome
    omic: metabolite
    feature_type: metabolite
    platform: MS

analysis:
  rank: genus
  permutations: 199
  strata: subject                  # three visits per person: the subjects are the replicates
  env_unit: samples                # calprotectin is measured in every sample
  reference:
    - {name: controls, diagnosis: control, subject: subject}
  network_condition_on: [diagnosis]
"""
    path = os.path.join(outdir, "omiweave.yaml")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(cfg)
    return path


DEMOS = {
    "sediment": ("Sediment core: 24 depth samples along a chemical gradient; 7 layers "
                 "(two 16S methods, shotgun taxa, MAGs, genes, transcripts, proteins)", make_demo),
    "gut": ("Gut cohort: 16 people (cases and controls) at three visits; 4 layers "
            "(16S ASVs, MetaPhlAn species, HUMAnN pathways, metabolites)", make_gut_demo),
}


def write_demo(outdir: str, which: str = "sediment") -> str:
    """Write one of the demo datasets (see DEMOS) and return the path of its config."""
    if which not in DEMOS:
        raise ValueError(f"unknown demo {which!r}; choose one of {', '.join(DEMOS)}")
    return DEMOS[which][1](outdir)
