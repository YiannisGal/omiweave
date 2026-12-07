"""Find OmiWeave layers in the results folder of an upstream pipeline (D-033).

`scan(folder)` looks for the documented output files of common pipelines and returns one
`Found` per layer: the data type (omiweave.catalog), the files for each slot and a note. It
reads only file names and the first lines of candidate tables; nothing is computed.

Layouts (from the pipelines' output documentation):
- nf-core/ampliseq: qiime2/abundance_tables/feature-table.tsv + qiime2/taxonomy/taxonomy.tsv +
  qiime2/phylogenetic_tree/tree.nwk, or dada2/ASV_table.tsv + dada2/ASV_tax.<db>.tsv
- nf-core/taxprofiler: bracken/bracken_<db>_combined_reports.txt (2.0: directly under bracken/;
  older: bracken/<db>/), metaphlan/metaphlan_<db>_combined_reports.txt; sample columns carry
  '_<db>.bracken.tsv' / '_<db>.metaphlan', removed via the layer option sample_suffix (ST-018 G2/G3)
- nf-core/mag: GenomeBinning/depths/bins/bin_depths_summary.tsv (or bin_refined_depths_summary.tsv),
  GenomeBinning/QC/checkm2_summary.tsv (with --run_checkm2) or busco_summary.tsv (default in 5.x),
  Taxonomy/GTDB-Tk/gtdbtk_summary.tsv
Checked on nf-core/ampliseq 3.1.0, taxprofiler 2.0.1 and mag 5.5.0 test output (ST-018).
- Emu / ont16s / epi2me wf-16s: emu-combined-<rank>-counts.tsv
- HUMAnN: joined *pathabundance* / *genefamilies* tables
- anything else: format detection on every table (catalog.detect)
"""
from __future__ import annotations

import glob
import json
import os
import re
from dataclasses import dataclass, field

import pandas as pd

from .catalog import DATA_TYPES, detect

MAX_FILES = 2000
TABLE_EXT = (".tsv", ".txt", ".csv", ".tsv.gz", ".txt.gz", ".csv.gz")


@dataclass
class Found:
    pipeline: str
    dtype: str                      # key of catalog.DATA_TYPES
    name: str                       # suggested layer name
    files: dict                     # slot -> path or list of paths
    note: str = ""
    options: dict = field(default_factory=dict)

    @property
    def label(self) -> str:
        return DATA_TYPES[self.dtype].label


def _one(folder: str, *patterns: str) -> str | None:
    for pat in patterns:
        hits = sorted(glob.glob(os.path.join(folder, pat), recursive=True))
        if hits:
            return hits[0]
    return None


def _all(folder: str, pattern: str) -> list[str]:
    return sorted(glob.glob(os.path.join(folder, pattern), recursive=True))


def _dada2_taxonomy(folder: str) -> str | None:
    """ampliseq's DADA2 taxonomy: the species-level table if present (it adds exact species matches;
    some references, e.g. sbdi-gtdb, write only this one), otherwise ASV_tax.<db>.tsv."""
    sp = _all(folder, "**/dada2/ASV_tax_species.*.tsv")
    tx = [p for p in _all(folder, "**/dada2/ASV_tax.*.tsv") if "ASV_tax_species" not in p]
    return (sp or tx or [None])[0]


def _slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_]+", "_", text).strip("_").lower() or "layer"


def scan(folder: str, detect_all: bool | None = None) -> tuple[list[Found], list[str]]:
    """Layers found under `folder` and notes on what was seen but not used.
    detect_all: also run format detection on the other tables. Default: only when no pipeline
    rule matched; inside a pipeline's folder the other tables are intermediate files, per-sample
    copies or annotations (ST-018 G4-G12), so they are counted in a note instead."""
    folder = os.path.abspath(os.path.expanduser(folder))
    if not os.path.isdir(folder):
        raise FileNotFoundError(folder)
    found: list[Found] = []
    used: set[str] = set()
    notes: list[str] = []

    def add(f: Found):
        found.append(f)
        for v in f.files.values():
            used.update(v if isinstance(v, list) else [v] if v else [])

    # ---- nf-core/ampliseq
    q_table = _one(folder, "**/qiime2/abundance_tables/feature-table.tsv")
    if q_table:
        q_tax = _one(folder, "**/qiime2/taxonomy/taxonomy.tsv")
        note = "ASV table exported by QIIME 2; check marker and target."
        if not q_tax:                # QIIME 2 classification is optional; DADA2's uses the same ASV IDs (ST-022 I1)
            q_tax = _dada2_taxonomy(folder)
            note += (f" Taxonomy from DADA2 ({os.path.basename(q_tax)})." if q_tax else
                     " No taxonomy table found: the layer has ASV IDs only.")
        add(Found("nf-core/ampliseq (QIIME 2)", "amplicon_table", "amplicon",
                  {"table": q_table, "taxonomy": q_tax,
                   "tree": _one(folder, "**/qiime2/phylogenetic_tree/tree.nwk")}, note))
    else:
        d_table = _one(folder, "**/dada2/ASV_table.tsv")
        if d_table:
            tax = _dada2_taxonomy(folder)
            add(Found("nf-core/ampliseq (DADA2)", "amplicon_table", "amplicon", {"table": d_table, "taxonomy": tax},
                      (f"Taxonomy: {os.path.basename(tax)}." if tax else "No taxonomy table found.")
                      + " Check marker and target."))
    # ---- nf-core/metatdenovo (ST-024): summary_tables/<assembly>.<set>.counts.tsv.gz, long format
    mt = [p for p in _all(folder, "**/summary_tables/*.counts.tsv.gz")
          if "." in os.path.basename(p)[: -len(".counts.tsv.gz")] and _header(p).startswith("orf\t")]
    if mt:          # ampliseq also writes summary_tables/ampliseq.counts.tsv.gz (asv_id, sample, count): ST-025 G1
        by_asm: dict[str, list[str]] = {}
        for p in mt:
            asm, set_ = os.path.basename(p)[: -len(".counts.tsv.gz")].split(".", 1)
            by_asm.setdefault(asm, []).append(p)
        sheet_samples = _sheet_samples(run_info(folder).get("input"))
        for asm, files in sorted(by_asm.items()):
            sets = {os.path.basename(p)[: -len(".counts.tsv.gz")].split(".", 1)[1]: p for p in files}
            pick = next((k for k in sets if k == "locus_consolidate"), None) or \
                next((k for k in sets if not k.startswith("protein_consolidate")), None) or sorted(sets)[0]
            stats = sets[pick].replace(".counts.tsv.gz", ".overall_stats.tsv.gz")
            merged = {f"{s}_1": s for s, n in sheet_samples.items() if n > 1}   # multi-run samples get '_1' (ST-024 M8)
            opts = {"sample_rename": merged} if merged else {}
            others = sorted(set(sets) - {pick})
            ann = _metatdenovo_annotations(folder, asm, pick, sets)
            add(Found("nf-core/metatdenovo", "metatdenovo", _slug(f"mt_{asm}"),
                      {"table": sets[pick], "stats": stats if os.path.isfile(stats) else None},
                      f"assembly {asm}, ORFs from {pick}" + (f"; other feature sets not used: {', '.join(others)}"
                                                              if others else "")
                      + (f"; function layers: {', '.join(ann)}" if ann else "; no function annotation tables (run "
                         "metatdenovo with KofamScan, dbCAN or eggNOG-mapper)") + ".", options=opts))
            for fn, (path, from_set) in ann.items():   # one layer per annotation, ORF reads summed per function (D-048)
                add(Found("nf-core/metatdenovo", "metatdenovo", _slug(f"mt_{asm}_{fn}"),
                          {"table": sets[pick], "annotation": path},
                          {"ko": "KEGG orthologs (KofamScan, score ≥ threshold)", "cazy": "CAZy families (dbCAN, ≥ 2 "
                           "tools)", "cog": "COG categories (eggNOG-mapper)"}[fn]
                          + (f"; annotations of {from_set}, same ORF IDs as {pick}" if from_set != pick else ""),
                          options={**opts, "function": fn, "feature_type": "function"}))
            used.update(files)
            used.update(_all(folder, "**/summary_tables/*.tsv.gz"))
        used.update(_all(folder, "**/featurecounts/*.featureCounts.tsv"))
    # ---- nf-core/quantms (ST-024): proteomicsLFQ mzTab, assays named via the experimental design
    for p in _all(folder, "**/proteomicslfq/*.mzTab"):
        design = run_info(folder).get("input")
        add(Found("nf-core/quantms (proteomicsLFQ)", "mztab", _slug("proteins_" + os.path.basename(p).split("_openms")[0]),
                  {"table": p, "design": design if design and not design.endswith(".sdrf.tsv") else None},
                  "protein abundances (PRT section)" + ("" if design else "; no design found: assays named assay_<i>")))
    # quantms TMT and DIA (ST-034): the MSstats input table (samples = BioReplicate) of every mode; for DIA also
    # DIA-NN's protein-group matrix, preferred (DIA-NN's own MaxLFQ and normalisation). LFQ keeps the mzTab layer.
    lfq = bool(_all(folder, "**/proteomicslfq/*.mzTab"))
    pg = [p for p in _all(folder, "**/*pg_matrix.tsv") if "/work/" not in p]
    for p in pg:
        design = run_info(folder).get("input")
        add(Found("nf-core/quantms (DIA-NN)", "diann", _slug("proteins_dia"), {"table": p, "design": design},
                  "DIA-NN protein groups (MaxLFQ)"))
    for p in _all(folder, "**/out_msstats*.csv"):
        if lfq or pg or "/work/" in p:
            notes.append(f"{os.path.relpath(p, folder)} not added: the same proteins are read from "
                         f"{'the mzTab' if lfq else 'the DIA-NN matrix'}.")
            used.add(p)
            continue
        add(Found("nf-core/quantms (MSstats table)", "msstats", _slug("proteins_" + ("tmt" if "msstatsconverter" in p
                  or "tmt" in p.lower() else "msstats")), {"table": p}, "peptide intensities → proteins per sample"))
    # ---- nf-core/taxprofiler
    brk = sorted(set(_all(folder, "**/bracken/bracken_*_combined_reports.txt") +
                     _all(folder, "**/bracken/*/bracken_*_combined_reports.txt")))
    for p in brk:
        db = re.sub(r"^bracken_|_combined_reports\.txt$", "", os.path.basename(p))
        add(Found("nf-core/taxprofiler (Bracken)", "bracken", _slug(f"bracken_{db}"), {"table": p},
                  f"database {db}", options={"sample_suffix": [f"_{db}.bracken.tsv", f"_{db}.bracken", f"_{db}"]}))
    for p in _all(folder, "**/metaphlan/metaphlan_*_combined_reports.txt"):
        db = re.sub(r"^metaphlan_|_combined_reports\.txt$", "", os.path.basename(p))
        add(Found("nf-core/taxprofiler (MetaPhlAn)", "metaphlan", _slug(f"metaphlan_{db}"), {"table": p},
                  f"database {db}", options={"sample_suffix": [f"_{db}.metaphlan", f"_{db}"]}))
    # sylph and melon are not standardised by taxpasta (ST-022 I2/I3)
    sheet = _read_sheet(run_info(folder).get("input"))
    for p in _all(folder, "**/sylph/sylph_*_combined_reports.tsv"):
        db = re.sub(r"^sylph_|_combined_reports\.tsv$", "", os.path.basename(p))
        opts = {"sample_suffix": [r"re:\.(fastq|fq)(\.gz)?$"]}
        if sheet:                     # columns are read file names: map them to sample IDs via the samplesheet
            opts["sample_rename"] = sheet
        add(Found("nf-core/taxprofiler (sylph)", "metaphlan", _slug(f"sylph_{db}"), {"table": p},
                  f"database {db}; MetaPhlAn-style profile" + ("" if sheet else
                  "; columns are read file names (no samplesheet found to map them to samples)"), options=opts))
    melon: dict[str, list[str]] = {}
    for p in _all(folder, "**/melon/*/*/*.tsv"):
        melon.setdefault(os.path.basename(os.path.dirname(os.path.dirname(p))), []).append(p)
    for db, files in sorted(melon.items()):
        add(Found("nf-core/taxprofiler (melon)", "melon", _slug(f"melon_{db}"), {"table": files},
                  f"database {db}, {len(files)} per-sample tables", options={"db": db}))
    # taxpasta standardised tables cover every other profiler (D-037); tools already read above are skipped
    covered = {("bracken", f.files["table"].split("bracken_")[-1].replace("_combined_reports.txt", ""))
               for f in found if f.dtype == "bracken"} | \
              {("metaphlan", f.files["table"].split("metaphlan_")[-1].replace("_combined_reports.txt", ""))
               for f in found if f.dtype == "metaphlan"}
    for p in _all(folder, "**/taxpasta/*.tsv"):
        stem = os.path.basename(p)[:-4]
        tool, _, db = stem.partition("_")
        if tool == "kraken2" and db.endswith("-bracken"):        # Kraken2 run started by Bracken (ST-021 G1)
            db = db[: -len("-bracken")]
        if not db:
            continue
        if (tool, db) in covered:
            used.add(p)
            notes.append(f"taxpasta/{os.path.basename(p)} not added: the same {tool} profile is read from its "
                         f"combined report (layer {tool}_{_slug(db)}).")
            continue
        if tool == "kraken2" and ("bracken", db) in covered:
            used.add(p)
            notes.append(f"taxpasta/{os.path.basename(p)} not added: Bracken re-estimates these Kraken2 counts for "
                         f"database {db} (layer bracken_{_slug(db)}).")
            continue
        add(Found("nf-core/taxprofiler (taxpasta)", "taxpasta", _slug(stem), {"table": p},
                  f"{tool}, database {db}", options={"sample_suffix": [f"re:_{re.escape(db)}\\..*"]}))
    if _all(folder, "**/kraken2/*_combined_reports.txt") and any(t == "bracken" for t, _ in covered):
        notes.append("Kraken2 combined reports found; use the Bracken tables (abundance-corrected) instead.")  # not on
        # long-read runs, which have Kraken2 only (ST-033 G1)
    # ---- nf-core/mag
    depths = _one(folder, "**/GenomeBinning/depths/bins/bin_refined_depths_summary.tsv",
                  "**/GenomeBinning/depths/bins/bin_depths_summary.tsv")
    if depths:
        checkm2 = _one(folder, "**/GenomeBinning/QC/checkm2_summary.tsv")
        busco = None if checkm2 else _one(folder, "**/GenomeBinning/QC/busco_summary.tsv")
        files = {"table": depths, "checkm2": checkm2, "gtdbtk": _one(folder, "**/Taxonomy/GTDB-Tk/gtdbtk_summary.tsv")}
        if busco:
            files["busco"] = busco
        add(Found("nf-core/mag", "mag_depths", "mags", files,
                  "bin depths (median coverage) from nf-core/mag" + ("; quality from BUSCO (run with --run_checkm2 for "
                                                                      "contamination estimates)" if busco else "")))
    # ---- Emu (ont16s, epi2me wf-16s)
    emu = _all(folder, "**/emu-combined-*-counts.tsv")
    if emu:
        pick = next((p for p in emu if "-genus-" in p), emu[0])
        add(Found("Emu (ont16s / wf-16s)", "emu", "amplicon_ont", {"table": pick},
                  f"{len(emu)} Emu tables; using {os.path.basename(pick)} (genus rank)." if len(emu) > 1 else ""))
        # the other combined ranks and the per-sample tables are the same data (ST-018 G4)
        used.update(_all(folder, "**/emu-combined-*.tsv") + _all(folder, "**/*_rel-abundance.tsv"))
    # ---- HUMAnN joined tables
    for kind in ["pathabundance", "genefamilies"]:
        for p in _all(folder, f"**/*{kind}*"):
            if p in used or not p.endswith(TABLE_EXT) or "stratified" in os.path.basename(p):
                continue
            if detect(p)[0] == "humann":
                add(Found("HUMAnN", "humann", _slug(f"humann_{kind}"), {"table": p}))
    # ---- everything else: format detection
    files = [p for p in glob.glob(os.path.join(folder, "**", "*"), recursive=True)
             if os.path.isfile(p) and p.endswith(TABLE_EXT)]
    if detect_all is None:
        detect_all = not found
    if not detect_all:
        rest = [p for p in files if p not in used]
        if rest:
            notes.append(f"{len(rest)} other tables in the folder were not added (intermediate files, per-sample copies "
                         f"and annotations of the pipeline); to check them all, scan with --detect-all.")
        return found, notes
    if len(files) > MAX_FILES:
        notes.append(f"{len(files)} tables under the folder; only the first {MAX_FILES} were checked.")
        files = files[:MAX_FILES]
    names = {f.name for f in found}
    for p in sorted(files):
        if p in used:
            continue
        dtype, why = detect(p)
        if dtype is None or "taxonomy" in p.lower() or os.path.basename(p).startswith(("ASV_tax", "bat_summary")):
            continue
        base = _slug(os.path.splitext(os.path.basename(p).replace(".gz", ""))[0])[:30]
        name, k = base, 2
        while name in names:
            name, k = f"{base}_{k}", k + 1
        names.add(name)
        add(Found("detected", dtype, name, {"table": p}, why))
    return found, notes


# ----------------------------------------------------------------- run information (D-034)
_FILE_COLUMNS = re.compile(r"^(fastq_\d|fasta|short_reads_\d|long_reads|.*reads.*|bam|bai|.*_path)$", re.I)


def _read_sheet(path: str | None) -> dict[str, str]:
    """{read-file stem: sample} from an nf-core samplesheet (fastq_1 / long_reads columns)."""
    if not path or not os.path.isfile(path):
        return {}
    try:
        t = pd.read_csv(path, sep="\t" if path.endswith((".tsv", ".txt")) else ",", dtype=str, keep_default_na=False)
    except (OSError, ValueError):
        return {}
    sc = next((c for c in ["sample", "sampleID", "sample_id", "ID"] if c in t.columns), None)
    out = {}
    for c in [c for c in ["fastq_1", "fastq_2", "long_reads", "forwardReads"] if c in t.columns] if sc else []:
        for f, smp in zip(t[c], t[sc]):
            if f:
                out[re.sub(r"\.(fastq|fq)(\.gz)?$", "", os.path.basename(f))] = smp
    return out


def _header(path: str) -> str:
    """First line of a (gzipped) text file, lower case; '' if unreadable."""
    import gzip
    try:
        with (gzip.open(path, "rt", encoding="utf-8") if path.endswith(".gz") else open(path, encoding="utf-8")) as fh:
            return fh.readline().lower()
    except (OSError, UnicodeDecodeError, EOFError):
        return ""


def _metatdenovo_annotations(folder: str, asm: str, pick: str, sets: dict[str, str]) -> dict[str, tuple[str, str]]:
    """{function: (annotation table, set it belongs to)} for the chosen ORF set. locus_consolidate has no annotation
    tables; its ORF IDs are the ORF caller's (ST-027 G2), so the caller's annotations are used for it."""
    tables = {"ko": "kofamscan", "cazy": "dbcan", "cog": "emapper"}
    order = [pick] + ([s for s in sets if not s.startswith(("locus_", "protein_"))] if pick == "locus_consolidate" else [])
    out = {}
    for fn, tool in tables.items():
        for set_ in order:
            p = _one(folder, f"**/summary_tables/{asm}.{set_}.{tool}.tsv.gz")
            if p:
                out[fn] = (p, set_)
                break
    return out


def _sheet_samples(path: str | None) -> dict[str, int]:
    """{sample: number of rows} in an nf-core samplesheet."""
    if not path or not os.path.isfile(path):
        return {}
    try:
        t = pd.read_csv(path, sep="\t" if path.endswith((".tsv", ".txt")) else ",", dtype=str)
    except (OSError, ValueError):
        return {}
    sc = next((c for c in ["sample", "sampleID", "sample_id", "ID"] if c in t.columns), None)
    return t[sc].value_counts().to_dict() if sc else {}


def run_info(folder: str) -> dict:
    """Parameters of the nf-core run that wrote `folder`: the newest pipeline_info/params_*.json
    (input samplesheet, ampliseq `metadata`, `sequencing_type`), plus the samplesheet found
    there or in the folder. Empty when nothing is found."""
    folder = os.path.abspath(os.path.expanduser(folder))
    info: dict = {}
    params = sorted(glob.glob(os.path.join(folder, "**", "pipeline_info", "params_*.json"), recursive=True),
                    key=os.path.getmtime)
    if params:
        try:
            with open(params[-1], encoding="utf-8") as fh:
                info["params"] = json.load(fh)
            info["params_file"] = params[-1]
        except (OSError, ValueError):
            pass
    p = info.get("params", {})
    for key in ["input", "metadata"]:
        v = p.get(key)
        if isinstance(v, str) and os.path.isfile(v):
            info[key] = v
        elif isinstance(v, str) and v:              # a URL or a moved file: some pipelines copy it to pipeline_info
            copy = glob.glob(os.path.join(folder, "**", "pipeline_info", os.path.basename(v)), recursive=True)
            if copy:
                info[key] = copy[0]
    if "input" not in info:
        sheets = sorted(glob.glob(os.path.join(folder, "**", "samplesheet*.csv"), recursive=True))
        if sheets:
            info["input"] = sheets[0]
    return info


def sample_table(folder: str) -> tuple[pd.DataFrame | None, str]:
    """A sample table for the run: the ampliseq metadata (ID column) if given, otherwise the
    samplesheet without its file columns, one row per sample. Returns (table or None, source)."""
    info = run_info(folder)
    if info.get("metadata"):
        t = pd.read_csv(info["metadata"], sep="\t", dtype=str)
        t = t[~t.iloc[:, 0].astype(str).str.startswith("#")]           # QIIME 2 '#q2:types' row
        idc = "ID" if "ID" in t.columns else t.columns[0]
        return t.rename(columns={idc: "sample_id"}).drop_duplicates("sample_id"), info["metadata"]
    if info.get("input"):
        sep = "\t" if info["input"].endswith((".tsv", ".txt")) else ","
        t = pd.read_csv(info["input"], sep=sep, dtype=str)
        idc = next((c for c in ["sample", "sampleID", "sample_id", "ID"] if c in t.columns), t.columns[0])
        keep = [c for c in t.columns if c == idc or not _FILE_COLUMNS.match(c)]
        t = t[keep].rename(columns={idc: "sample_id"})
        # one row per sample (runs/lanes collapse; a column that differs between runs is dropped)
        varying = [c for c in t.columns if c != "sample_id" and t.groupby("sample_id")[c].nunique().max() > 1]
        t = t.drop(columns=varying).drop_duplicates("sample_id")
        return t, info["input"]
    return None, ""


def platform_hints(folder: str, found: list[Found]) -> list[str]:
    """Set platform/read_type of the layers from the run parameters and samplesheet; returns notes."""
    info = run_info(folder)
    notes = []
    p = info.get("params", {})
    st = str(p.get("sequencing_type", "")).lower()
    amp = {"pacbio": ("PacBio", "long"), "nanopore": ("ONT", "long"), "iontorrent": ("IonTorrent", "short")}.get(st)
    sheet = None
    if info.get("input"):
        try:
            sheet = pd.read_csv(info["input"], sep="\t" if info["input"].endswith((".tsv", ".txt")) else ",", dtype=str)
        except Exception:  # noqa: BLE001
            sheet = None
    for f in found:
        if f.pipeline.startswith("nf-core/ampliseq") and amp:
            f.options.update(platform=amp[0], read_type=amp[1])
            notes.append(f"{f.name}: sequencing_type {st} → platform {amp[0]}, {amp[1]} reads")
        if sheet is not None and f.pipeline.startswith("nf-core/taxprofiler") and "instrument_platform" in sheet.columns:
            plats = set(sheet["instrument_platform"].dropna().str.upper())
            if plats == {"OXFORD_NANOPORE"}:
                f.options.update(platform="ONT", read_type="long")
            elif plats and plats <= {"ILLUMINA"}:
                f.options.update(platform="Illumina", read_type="short")
            elif len(plats) > 1:
                notes.append(f"{f.name}: samples from {', '.join(sorted(plats))}; profiles of different platforms are "
                             f"in one table")
        if sheet is not None and f.pipeline == "nf-core/mag" and "long_reads" in sheet.columns:
            has_long = sheet["long_reads"].fillna("").str.len().gt(0).any()
            has_short = "short_reads_1" in sheet.columns and sheet["short_reads_1"].fillna("").str.len().gt(0).any()
            if has_long and has_short:
                f.options.update(read_type="hybrid", platform="hybrid")
            elif has_long:
                f.options.update(read_type="long", platform="ONT")
    return notes
