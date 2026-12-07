"""Catalogue of the input types OmiWeave reads, in the words a user knows them by.

One source for the new-project wizard of the web app, the guide and the format detector:
each entry names the upstream tools that produce the file, the reader (`format`), the layer
descriptors to preset, and the extra files the reader can use.
"""
from __future__ import annotations

import gzip
import os
import re
from dataclasses import dataclass, field


@dataclass(frozen=True)
class FileSlot:
    key: str            # config key (table, taxonomy, tree, checkm2, ...)
    label: str
    required: bool = False
    help: str = ""
    multiple: bool = False   # several files allowed (per-sample outputs)


@dataclass(frozen=True)
class DataType:
    key: str
    label: str              # what the user calls it
    tools: str              # upstream tools that write this file
    format: str             # OmiWeave reader
    what: str               # one or two sentences: what the layer measures
    defaults: dict
    files: tuple[FileSlot, ...]
    example: str = ""       # first lines of a typical file
    choices: dict = field(default_factory=dict)   # descriptors the user should pick (key -> options)


_TABLE = "table"
_MARKERS = ["16S", "18S", "ITS", "other"]
_TARGETS = ["Prokaryotes", "Bacteria", "Archaea", "Fungi", "Eukaryotes", "other"]

DATA_TYPES: dict[str, DataType] = {d.key: d for d in [
    DataType(
        "amplicon_table", "Amplicon OTU / ASV table (16S, 18S, ITS)",
        "QIIME 2, DADA2, mothur, nf-core/ampliseq, MetaXplore, USEARCH", "feature_table",
        "Read counts of OTUs or ASVs per sample from marker-gene sequencing. With a taxonomy file the "
        "features are grouped by genus, family, ...; with a tree, Faith's PD and UniFrac become possible.",
        dict(assay="amplicon", omic="DNA", feature_type="taxon", platform="Illumina", read_type="short", marker="16S",
             target="Prokaryotes"),
        (FileSlot(_TABLE, "Feature table (features in rows, samples in columns)", True,
                  "TSV/CSV, optionally .gz. A QIIME 2 table exported with `biom convert --to-tsv` works as is."),
         FileSlot("taxonomy", "Taxonomy (feature ID + lineage)", False,
                  "QIIME 2 taxonomy.tsv, DADA2 assignTaxonomy output or any two-column ID → lineage table. "
                  "Not needed if the lineage is already a column of the feature table."),
         FileSlot("tree", "Phylogenetic tree (Newick)", False, "Enables Faith's PD and UniFrac.")),
        "#OTU ID\tS01\tS02\t...\nASV001\t120\t88\t...",
        {"marker": _MARKERS, "target": _TARGETS, "platform": ["Illumina", "PacBio", "ONT", "other"]}),
    DataType(
        "emu", "Full-length 16S from Nanopore (Emu)", "Emu, ont16s, epi2me wf-16s (Emu mode)", "emu",
        "Estimated read counts per taxon from long 16S reads. The `-counts` table is used as estimated counts; "
        "values below one read are set to zero.",
        dict(assay="amplicon", omic="DNA", feature_type="taxon", platform="ONT", read_type="long", marker="16S",
             target="Prokaryotes"),
        (FileSlot(_TABLE, "emu-combined-<rank>-counts.tsv", True, "Rank columns (phylum … genus/species) + one column per sample."),
         FileSlot("sample_map", "Barcode → sample table", False, "Two columns, if the table uses barcodes instead of sample names.")),
        "superkingdom\tphylum\t...\tgenus\tbarcode01\tbarcode02\nBacteria\tBacillota\t...\tBacillus\t412.3\t18.0",
        {"target": _TARGETS}),
    DataType(
        "bracken", "Shotgun read profile (Kraken2 + Bracken)", "Kraken2/Bracken, nf-core/taxprofiler", "bracken",
        "Reads assigned to each species (or genus) per sample from shotgun metagenomes.",
        dict(assay="metagenome", omic="DNA", feature_type="taxon", platform="Illumina", read_type="short", marker="shotgun"),
        (FileSlot(_TABLE, "Bracken table(s)", True,
                  "The combined table of combine_bracken_outputs.py, or one file per sample (the sample name is the "
                  "file name).", multiple=True),),
        "name\ttaxonomy_id\ttaxonomy_lvl\tS01.bracken_num\tS01.bracken_frac\nEscherichia coli\t562\tS\t1200\t0.012",
        {"platform": ["Illumina", "ONT", "PacBio", "other"], "read_type": ["short", "long"]}),
    DataType(
        "taxpasta", "Shotgun read profile (taxpasta / nf-core/taxprofiler)",
        "taxpasta: Kraken2, Centrifuge, Kaiju, ganon, KMCP, MetaCache, mOTUs, DIAMOND, KrakenUniq, MetaPhlAn",
        "taxpasta",
        "Reads per taxon and sample in taxpasta's standard format. Names and ranks are there only if taxprofiler ran with "
        "--taxpasta_add_name / --taxpasta_add_rank / --taxpasta_add_lineage; otherwise taxa are NCBI IDs.",
        dict(assay="metagenome", omic="DNA", feature_type="taxon", platform="Illumina", read_type="short", marker="shotgun"),
        (FileSlot(_TABLE, "taxpasta table (taxpasta/<tool>_<db>.tsv)", True),),
        "taxonomy_id\t2611_db1.kraken2\t2612_db1.kraken2\n562\t120\t4",
        {"platform": ["Illumina", "ONT", "PacBio", "other"], "read_type": ["short", "long"]}),
    DataType(
        "melon", "Long-read profile (melon / nf-core/taxprofiler)", "melon (nf-core/taxprofiler, Nanopore/PacBio reads)",
        "melon",
        "Relative abundance of species per sample from marker genes in long reads; one table per sample "
        "(melon/<db>/<sample>_<db>/<file>.tsv). Give all of them; the sample is the folder name.",
        dict(assay="metagenome", omic="DNA", feature_type="taxon", platform="ONT", read_type="long", marker="shotgun"),
        (FileSlot(_TABLE, "melon tables (one per sample)", True, multiple=True),),
        "superkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\tcopy\tabundance\tidentity\n"
        "Bacteria\tBacillota\tBacilli\tLactobacillales\tStreptococcaceae\tStreptococcus\tStreptococcus mitis\t12.1\t0.4\t0.97",
        {"platform": ["ONT", "PacBio", "other"], "read_type": ["long"]}),
    DataType(
        "metaphlan", "Shotgun read profile (MetaPhlAn)", "MetaPhlAn 2–4 (merge_metaphlan_tables.py), bioBakery", "metaphlan",
        "Relative abundance (%) of species per sample from marker genes in shotgun reads.",
        dict(assay="metagenome", omic="DNA", feature_type="taxon", platform="Illumina", read_type="short", marker="shotgun"),
        (FileSlot(_TABLE, "Merged MetaPhlAn table", True),),
        "clade_name\tS01\tS02\nk__Bacteria|p__Firmicutes|...|s__Faecalibacterium_prausnitzii\t8.1\t0.4"),
    DataType(
        "mags", "Genomes from metagenomes (MAGs) with CoverM", "CoverM genome, CheckM2, GTDB-Tk, DRAM, nf-core/mag", "coverm",
        "Abundance of each recovered genome per sample. Add CheckM2 quality, GTDB-Tk taxonomy and DRAM functions "
        "for genome-resolved analyses. Profiles are relative to the reads the genomes recruit (the mapped fraction "
        "is reported).",
        dict(assay="mag", omic="DNA", feature_type="genome", platform="Illumina", read_type="short", marker="shotgun"),
        (FileSlot(_TABLE, "CoverM genome table(s)", True, "One combined table or one file per sample.", multiple=True),
         FileSlot("checkm2", "CheckM2 quality_report.tsv", False),
         FileSlot("gtdbtk", "GTDB-Tk summary (bac120 and/or ar53)", False, multiple=True),
         FileSlot("genome_functions", "Genome functions (DRAM annotations.tsv or a KO × genome table)", False,
                  "Adds a derived layer: the community-weighted function profile.")),
        "Genome\tS01 Relative Abundance (%)\tS02 Relative Abundance (%)\nunmapped\t71.2\t80.4\nbin.12\t3.1\t0.8",
        {"platform": ["Illumina", "ONT", "PacBio", "hybrid"], "read_type": ["short", "long", "hybrid"]}),
    DataType(
        "mag_depths", "Genomes from metagenomes (MAGs): bin depths from nf-core/mag", "nf-core/mag (bin_depths_summary.tsv)",
        "mag_depths",
        "Median coverage of each bin per sample. Profiles are shares of the summed bin depth per sample (unbinned "
        "reads are not counted). Add CheckM2 and GTDB-Tk summaries and DRAM functions as for CoverM.",
        dict(assay="mag", omic="DNA", feature_type="genome", platform="Illumina", read_type="short", marker="shotgun"),
        (FileSlot(_TABLE, "bin_depths_summary.tsv (or bin_refined_depths_summary.tsv)", True),
         FileSlot("checkm2", "CheckM2 summary (checkm2_summary.tsv)", False),
         FileSlot("busco", "BUSCO summary (busco_summary.tsv; nf-core/mag default)", False),
         FileSlot("gtdbtk", "GTDB-Tk summary (gtdbtk_summary.tsv)", False, multiple=True),
         FileSlot("genome_functions", "Genome functions (DRAM annotations.tsv or a KO × genome table)", False)),
        "bin\tS01\tS02\nMEGAHIT-MetaBAT2-S01.1.fa\t12.4\t0.8",
        {"platform": ["Illumina", "ONT", "PacBio", "hybrid"], "read_type": ["short", "long", "hybrid"]}),
    DataType(
        "humann", "Functional profile (HUMAnN)", "HUMAnN 3/4 (humann_join_tables, humann_regroup_table)", "humann",
        "Pathway or gene-family abundance per sample. Stratified rows (per taxon) are skipped unless asked for.",
        dict(assay="metagenome", omic="DNA", feature_type="function", platform="Illumina", read_type="short", marker="shotgun"),
        (FileSlot(_TABLE, "Joined pathabundance or genefamilies table", True),),
        "# Pathway\tS01_Abundance\tS02_Abundance\nUNMAPPED\t12000\t9000\nPWY-6737: starch degradation V\t310.2\t50.1",
        {"assay": ["metagenome", "metatranscriptome"]}),
    DataType(
        "ko_table", "Function table (KO, EC, COG) of a metagenome, metatranscriptome or metaproteome",
        "eggNOG-mapper, DRAM, MicrobeAnnotator, HUMAnN regrouped tables, metaproteomic function tables, any count table",
        "ko_table",
        "Counts (or abundances) of functions per sample, functions in rows. IDs such as 'K00001: description' are "
        "split into ID and description; UNGROUPED / UNMAPPED / UNINTEGRATED rows are removed. Choose which data the "
        "table comes from: a metatranscriptome is stored as RNA, a metaproteome as protein.",
        dict(assay="metagenome", omic="DNA", feature_type="function", platform="Illumina", read_type="short", marker="shotgun",
             split_feature_id=": ", drop_features=["UNGROUPED", "UNMAPPED", "UNINTEGRATED"]),
        (FileSlot(_TABLE, "Function × sample table", True),),
        "KO\tS01\tS02\nK00001: alcohol dehydrogenase\t13\t0",
        {"assay": ["metagenome", "metatranscriptome", "metaproteome", "mag", "other"],
         "kind": ["counts", "relative", "spectral_counts", "intensity"]}),
    DataType(
        "featurecounts", "Metatranscriptome (featureCounts)", "featureCounts (Subread), nf-core/rnaseq-style mapping",
        "featurecounts",
        "Reads mapped to each gene per sample. With a gene → KO table the genes are summed per function.",
        dict(assay="metatranscriptome", omic="RNA", feature_type="function", platform="Illumina", read_type="short"),
        (FileSlot(_TABLE, "featureCounts output", True),
         FileSlot("feature_annotation", "Gene → function table (e.g. gene_id, KO)", False,
                  "Two or more columns; the column to sum by is set under 'aggregate by'.")),
        "# Program:featureCounts v2.0.6\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tS01.bam\ncontig_1_1\tc1\t1\t900\t+\t900\t44"),
    DataType(
        "metatdenovo", "Metatranscriptome (nf-core/metatdenovo)", "nf-core/metatdenovo summary counts", "metatdenovo",
        "Reads per ORF and sample from metatdenovo's de novo assembly (summary_tables/<assembly>.<set>.counts.tsv.gz, "
        "long format). With an ORF → function table the ORFs are summed per function.",
        dict(assay="metatranscriptome", omic="RNA", feature_type="gene", platform="Illumina", read_type="short"),
        (FileSlot(_TABLE, "summary_tables/<assembly>.<set>.counts.tsv.gz", True),
         FileSlot("stats", "overall_stats.tsv.gz (optional: reads per sample)", False),
         FileSlot("feature_annotation", "ORF → function table (optional)", False)),
        "orf\tchr\tstart\tend\tstrand\tlength\tsample\tcount\ttpm\nk141_440_1\tk141_440\t3\t1046\t+\t1044\tS01\t51\t509.05"),
    DataType(
        "salmon", "Metatranscriptome (Salmon)", "Salmon quant", "salmon",
        "Reads per transcript or gene per sample (NumReads of quant.sf).",
        dict(assay="metatranscriptome", omic="RNA", feature_type="gene", platform="Illumina", read_type="short"),
        (FileSlot(_TABLE, "Folder with <sample>/quant.sf (server path only)", True),)),
    DataType(
        "maxquant", "Metaproteome (MaxQuant)", "MaxQuant proteinGroups.txt, MetaLab", "maxquant",
        "Protein intensities per sample. Zeros mean 'not detected' and are treated as missing, not as absent.",
        dict(assay="metaproteome", omic="protein", feature_type="protein", platform="MS", read_type="none"),
        (FileSlot(_TABLE, "proteinGroups.txt", True),
         FileSlot("feature_annotation", "Protein → function table (e.g. protein, KO)", False)),
        "Protein IDs\tProtein names\tReverse\tPotential contaminant\tLFQ intensity S01\nP12345\tGroEL\t\t\t2.3E+08"),
    DataType(
        "mztab", "Metaproteome (mzTab, nf-core/quantms)", "nf-core/quantms proteomicsLFQ, OpenMS, any mzTab 1.0", "mztab",
        "Protein abundances per assay from the PRT section of an mzTab file. Zeros and nulls are treated as missing.",
        dict(assay="metaproteome", omic="protein", feature_type="protein", platform="MS", read_type="none"),
        (FileSlot(_TABLE, "mzTab file (*.mzTab)", True),
         FileSlot("design", "OpenMS experimental design (optional: names assays by Sample)", False)),
        "MTD\tmzTab-version\t1.0.0\nPRH\taccession\t…\tprotein_abundance_assay[1]\nPRT\tP02769\t…\t1.8e08"),
    DataType(
        "msstats", "Metaproteome (MSstats table, nf-core/quantms TMT / DIA / LFQ)",
        "nf-core/quantms out_msstats.csv (TMT, DIA-NN, LFQ), MSstats / MSstatsTMT input", "msstats",
        "Peptide intensities per run (or TMT channel), summarised to proteins per sample (BioReplicate) by median "
        "polish, as MSstats does. Missing values stay missing.",
        dict(assay="metaproteome", omic="protein", feature_type="protein", platform="MS", read_type="none"),
        (FileSlot(_TABLE, "out_msstats.csv", True),),
        "ProteinName,PeptideSequence,PrecursorCharge,…,Run,BioReplicate,Intensity\nP02769,LVNELTEFAK,2,…,1,S1,1.8e08"),
    DataType(
        "diann", "Metaproteome (DIA-NN protein groups)", "DIA-NN *.pg_matrix.tsv (nf-core/quantms DIA)", "diann",
        "Protein-group quantities per run (DIA-NN MaxLFQ, normalised by DIA-NN). Missing values stay missing.",
        dict(assay="metaproteome", omic="protein", feature_type="protein", platform="MS", read_type="none"),
        (FileSlot(_TABLE, "*.pg_matrix.tsv", True),
         FileSlot("design", "SDRF or OpenMS design (optional: names runs by sample)", False)),
        "Protein.Group\tProtein.Ids\tProtein.Names\tGenes\tFirst.Protein.Description\t/data/S1.mzML"),
    DataType(
        "fragpipe", "Metaproteome (FragPipe)", "FragPipe / IonQuant combined_protein.tsv", "fragpipe",
        "Protein intensities per sample (MaxLFQ). Zeros are treated as missing.",
        dict(assay="metaproteome", omic="protein", feature_type="protein", platform="MS", read_type="none"),
        (FileSlot(_TABLE, "combined_protein.tsv", True),),
        "Protein\tGene\tS01 MaxLFQ Intensity\tS02 MaxLFQ Intensity"),
    DataType(
        "metabolites", "Metabolome (peak or compound table)", "MZmine, MS-DIAL, XCMS, Compound Discoverer, NMR tables",
        "metabolite_table",
        "Intensities of metabolites per sample, metabolites in rows. Empty cells mean 'not detected'.",
        dict(assay="metabolome", omic="metabolite", feature_type="metabolite", platform="MS", read_type="none",
             kind="intensity"),
        (FileSlot(_TABLE, "Metabolite × sample table", True),),
        "metabolite\tS01\tS02\nbutyrate\t1.2E+06\t3.4E+05"),
    DataType(
        "other", "Other table (features × samples)", "any", "feature_table",
        "Any table with features in rows and samples in columns. Choose what the values are.",
        dict(assay="other", omic="DNA", feature_type="taxon", platform="other", read_type="none"),
        (FileSlot(_TABLE, "Feature table", True),
         FileSlot("taxonomy", "Taxonomy", False)),
        "",
        {"kind": ["counts", "relative", "intensity", "coverage", "presence"],
         "feature_type": ["taxon", "function", "gene", "protein", "metabolite"],
         "omic": ["DNA", "RNA", "protein", "metabolite"]}),
]}


SAMPLE_MAP = FileSlot("sample_map", "Sample name map (file name → sample ID)", False,
                      "Two columns: the sample name used in this table (e.g. barcode01, a read-file name) and the "
                      "sample ID of the sample table. Only needed if the names differ.")
# every layer can rename its samples
DATA_TYPES = {k: (d if any(f.key == "sample_map" for f in d.files) else
                  DataType(d.key, d.label, d.tools, d.format, d.what, d.defaults, d.files + (SAMPLE_MAP,), d.example,
                           d.choices))
              for k, d in DATA_TYPES.items()}


def _head(path: str, n: int = 40) -> list[str]:
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        return [ln.rstrip("\n") for _, ln in zip(range(n), fh)]


def detect(path: str) -> tuple[str | None, str]:
    """Guess the data type of a file from its first lines. Returns (DATA_TYPES key or None, reason)."""
    if os.path.isdir(path):
        if any(os.path.exists(os.path.join(path, d, "quant.sf")) for d in os.listdir(path)):
            return "salmon", "folder with <sample>/quant.sf"
        return None, "a folder; choose the data type"
    try:
        lines = _head(path)
    except (OSError, UnicodeDecodeError) as exc:
        return None, f"could not read the file ({exc})"
    text = "\n".join(lines)
    header = next((ln for ln in lines if ln and not ln.startswith("##")), "")
    low = header.lower()
    if lines and lines[0].startswith("MTD\t") or any(ln.startswith("PRH\t") for ln in lines):
        return "mztab", "mzTab sections (MTD / PRH / PRT)"
    if low.startswith("protein.group\t"):
        return "diann", "DIA-NN protein-group matrix (Protein.Group, …, one column per run)"
    if low.startswith("proteinname,peptidesequence") or low.startswith("proteinname\tpeptidesequence"):
        return "msstats", "MSstats table (ProteinName, PeptideSequence, …, BioReplicate, Intensity)"
    if low.startswith("orf\tchr\tstart\tend\tstrand\tlength\tsample\tcount"):
        return "metatdenovo", "metatdenovo summary counts (orf, chr, …, sample, count, tpm)"
    if "featureCounts" in text or low.startswith("geneid\tchr"):
        return "featurecounts", "featureCounts header (Geneid, Chr, Start, End …)"
    if "clade_name" in low or text.startswith("#mpa") or re.search(r"^k__\w+\|p__", text, re.M):
        return "metaphlan", "MetaPhlAn clade names (k__…|p__…)"
    if re.match(r"#\s*(pathway|gene family)", low) or "_abundance" in low and "unmapped" in text.lower():
        return "humann", "HUMAnN header (# Pathway / # Gene Family, *_Abundance)"
    if low.startswith("taxonomy_id\t") or low.startswith("taxonomy_id,"):
        return "taxpasta", "taxpasta standardised profile (taxonomy_id + sample columns)"
    if "taxonomy_lvl" in low or "bracken_num" in low or "new_est_reads" in low:
        return "bracken", "Bracken columns (taxonomy_lvl, *_num / new_est_reads)"
    if "relative abundance (%)" in low or (low.startswith("genome\t") and re.search(r"\t\S.* (mean|tpm|read count)", low)):
        return "mags", "CoverM genome columns (<sample> Relative Abundance (%))"
    if re.search(r"/depths/bins/bin(_refined)?_depths_summary", path.replace(os.sep, "/")):
        return "mag_depths", "nf-core/mag bin depth summary"
    if "lfq intensity" in low or ("protein ids" in low and "intensity" in low):
        return "maxquant", "MaxQuant proteinGroups columns"
    if "maxlfq intensity" in low:
        return "fragpipe", "FragPipe combined_protein columns"
    cols = [c.strip().lower() for c in header.lstrip("#").split("\t" if "\t" in header else ",")]
    if {"copy", "abundance", "identity"} <= set(cols) and "species" in cols:
        return "melon", "rank columns + copy, abundance, identity (melon, one sample per file)"
    if {"phylum", "genus"} <= set(cols) or {"superkingdom", "phylum"} <= set(cols):
        return "emu", "rank columns (phylum, genus …) followed by sample columns (Emu)"
    if text.lstrip().startswith("("):
        return None, "a Newick tree (add it to an amplicon layer)"
    body = [ln for ln in lines[1:] if ln and not ln.startswith("#")]

    def _num(x: str) -> bool:
        try:
            float(x.strip('"') or "nan")
            return True
        except ValueError:
            return False
    fields = [re.split(r"[\t,]", ln)[1:] for ln in body[:10]]
    numeric = [sum(_num(v) for v in f) for f in fields]
    if not body or max(numeric, default=0) < 2 or max(n / max(len(f), 1) for n, f in zip(numeric, fields)) <= 0.5:
        return None, "no numeric sample columns: an annotation or sample table, not a layer"
    first = [re.split(r"[\t,]", ln, maxsplit=1)[0].strip('"') for ln in body]
    func = r"^(ko:)?K\d{5}\b|^(EC[: ]?)?\d+\.[\d-]+\.[\d-]+\.[\d-]+|^COG\d{4}|^PWY|^UNGROUPED|^UNMAPPED|^UNINTEGRATED"
    if first and sum(bool(re.match(func, f)) for f in first) >= 0.6 * len(first):
        return "ko_table", ("feature IDs look like KO / EC / COG: a function table (if the columns are genomes, "
                            "not samples, it is a MAG annotation: add it to the MAG layer instead)")
    if cols and re.search(r"otu|asv|feature", cols[0]):
        return "amplicon_table", f"first column '{cols[0]}' names OTUs/ASVs"
    if cols and re.search(r"metabolite|compound|m/z|mz|feature", cols[0]):
        return "metabolites", f"first column '{cols[0]}' names metabolites"
    return None, "format not recognised; choose the data type"


def suggest_name(dtype: str, existing: list[str]) -> str:
    base = {"amplicon_table": "amplicon", "emu": "amplicon_ont", "bracken": "mg_taxa", "metaphlan": "mg_taxa", "taxpasta": "mg_taxa", "melon": "mg_long_taxa", "metatdenovo": "mt_genes", "mztab": "proteins", "msstats": "proteins", "diann": "proteins",
            "mags": "mags", "mag_depths": "mags", "humann": "mg_functions", "ko_table": "functions", "featurecounts": "mt_genes",
            "salmon": "mt_genes", "maxquant": "proteins", "fragpipe": "proteins", "metabolites": "metabolites"}.get(dtype, "layer")
    name, k = base, 2
    while name in existing:
        name, k = f"{base}_{k}", k + 1
    return name
