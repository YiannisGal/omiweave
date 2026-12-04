"""Prepare nf-core pipeline runs from one table of read files (M2, D-038).

`prepare(reads, samples, outdir, ...)` writes, for each pipeline that fits the reads, a folder with the
nf-core samplesheet, a `params.yaml` and a `run.sh` that runs the pinned pipeline release and then imports
its results with `omiweave scan -w` (D-033–D-037). Nothing is run here; reads are not opened.

The reads table (TSV/CSV) has one row per FASTQ file or pair:

    sample   data        platform   fastq_1                 fastq_2            run   group
    S1       amplicon    illumina   /d/S1_R1.fastq.gz       /d/S1_R2.fastq.gz
    S1       metagenome  illumina   /d/S1_mg_R1.fastq.gz    /d/S1_mg_R2.fastq.gz
    S1       metagenome  ont        /d/S1_ont.fastq.gz

`data`: amplicon → nf-core/ampliseq; metagenome → nf-core/taxprofiler (with a databases sheet) and
nf-core/mag. `platform`: illumina, ont, pacbio_hifi, pacbio_clr, iontorrent, bgiseq/dnbseq, element.
Samplesheet formats as documented for the pinned releases (nf-co.re usage pages, checked 2026-12-02):
- ampliseq 3.1.0: sample,fastq_1,fastq_2,run; --sequencing_type illumina_se|iontorrent|pacbio|nanopore;
  sample IDs start with a letter and contain only letters, digits, underscores; --metadata TSV, first column ID.
- taxprofiler 2.0.1: sample,run_accession,instrument_platform,fastq_1,fastq_2,fasta; ENA platform names;
  short and long reads in separate runs (recommended by the docs); every profiler needs a database row and
  --run_<tool>.
- mag 5.5.0: sample,run,group,short_reads_1,short_reads_2,long_reads,short_reads_platform,long_reads_platform;
  one short-read layout per sheet (single-end needs --single_end).
"""
from __future__ import annotations

import os
import re
import shlex

import pandas as pd

VERSIONS = {"ampliseq": "3.1.0", "taxprofiler": "2.0.1", "mag": "5.5.0"}

_PLATFORM = {
    "illumina": "ILLUMINA", "ont": "OXFORD_NANOPORE", "nanopore": "OXFORD_NANOPORE", "oxford_nanopore": "OXFORD_NANOPORE",
    "ont_hq": "OXFORD_NANOPORE_HQ", "pacbio": "PACBIO_HIFI", "pacbio_hifi": "PACBIO_HIFI", "hifi": "PACBIO_HIFI",
    "pacbio_clr": "PACBIO_CLR", "iontorrent": "ION_TORRENT", "ion_torrent": "ION_TORRENT", "bgiseq": "BGISEQ",
    "dnbseq": "DNBSEQ", "mgi": "DNBSEQ", "element": "ELEMENT",
}
LONG = {"OXFORD_NANOPORE", "OXFORD_NANOPORE_HQ", "PACBIO_HIFI", "PACBIO_CLR"}
_AMPLISEQ_TYPE = {"ION_TORRENT": "iontorrent", "PACBIO_HIFI": "pacbio", "OXFORD_NANOPORE": "nanopore",
                  "OXFORD_NANOPORE_HQ": "nanopore"}


class ReadsError(ValueError):
    """The reads table cannot be turned into a valid samplesheet; the message says what to change."""


def read_reads(path: str) -> pd.DataFrame:
    """Read and check the reads table; paths become absolute (relative to the table's folder)."""
    sep = "," if path.lower().endswith(".csv") else "\t"
    t = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8")
    t.columns = [c.strip().lower() for c in t.columns]
    missing = {"sample", "data", "platform", "fastq_1"} - set(t.columns)
    if missing:
        raise ReadsError(f"reads table needs the columns sample, data, platform, fastq_1 (missing: {', '.join(sorted(missing))})")
    for c in ("fastq_2", "run", "group"):
        if c not in t.columns:
            t[c] = ""
    t = t.apply(lambda s: s.str.strip())
    t["data"] = t["data"].str.lower()
    bad = sorted(set(t["data"]) - {"amplicon", "metagenome"})
    if bad:
        raise ReadsError(f"data must be 'amplicon' or 'metagenome' (found: {', '.join(bad)})")
    plat = t["platform"].str.lower().map(_PLATFORM)
    if plat.isna().any():
        raise ReadsError(f"unknown platform(s): {', '.join(sorted(set(t['platform'][plat.isna()])))}; "
                         f"use one of {', '.join(sorted(_PLATFORM))}")
    t["platform"] = plat
    base = os.path.dirname(os.path.abspath(path))
    for c in ("fastq_1", "fastq_2"):
        t[c] = [os.path.normpath(os.path.join(base, os.path.expanduser(p))) if p else "" for p in t[c]]
    notgz = [p for c in ("fastq_1", "fastq_2") for p in t[c] if p and not p.endswith(".gz")]
    if notgz:
        raise ReadsError(f"nf-core pipelines need gzipped reads (.fastq.gz): {', '.join(notgz[:3])}"
                         + (f" and {len(notgz) - 3} more" if len(notgz) > 3 else ""))
    files = pd.concat([t["fastq_1"], t["fastq_2"][t["fastq_2"] != ""]])
    dup = sorted(set(files[files.duplicated()]))
    if dup:                          # nf-core schemas reject a file listed twice (ST-022)
        raise ReadsError(f"the same read file is listed more than once: {', '.join(dup[:3])}. nf-core pipelines need "
                         "one file per row: if two rows are really one sample, keep one row; if they are different "
                         "samples, they need their own files")
    long_pairs = t[(t["platform"].isin(LONG)) & (t["fastq_2"] != "")]
    if len(long_pairs):
        raise ReadsError(f"long reads have no fastq_2 (rows for {', '.join(long_pairs['sample'])})")
    return t


def _runs(t: pd.DataFrame) -> pd.Series:
    """A run id per row, unique within each sample (given, else run1, run2, ...)."""
    r = t["run"].copy()
    empty = r == ""
    r[empty] = "run" + (t[empty].groupby("sample").cumcount() + 1).astype(str)
    dup = t.assign(r=r).duplicated(["sample", "r"], keep=False)
    if dup.any():
        raise ReadsError(f"run ids repeat within a sample: {', '.join(sorted(set(t['sample'][dup])))}")
    return r


def ampliseq_sheet(t: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Samplesheet and parameters for nf-core/ampliseq from the amplicon rows."""
    a = t[t["data"] == "amplicon"]
    badid = [s for s in a["sample"].unique() if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", s)]
    if badid:
        raise ReadsError("ampliseq sample IDs must start with a letter and contain only letters, digits and "
                         f"underscores; rename in both the reads and the sample table: {', '.join(badid)}")
    plats = set(a["platform"])
    paired = set(a["fastq_2"] != "")
    if len(plats) > 1 or len(paired) > 1:
        raise ReadsError("one ampliseq run takes one sequencing method: the amplicon rows mix "
                         f"{', '.join(sorted(plats))} and/or single and paired reads; split them into separate reads tables")
    plat, is_paired = plats.pop(), paired.pop()
    params: dict = {}
    if plat in _AMPLISEQ_TYPE:
        params["sequencing_type"] = _AMPLISEQ_TYPE[plat]
    elif not is_paired:
        params["sequencing_type"] = "illumina_se"
    sheet = pd.DataFrame({"sample": a["sample"], "fastq_1": a["fastq_1"], "fastq_2": a["fastq_2"], "run": a["run"]})
    if is_paired is False:
        sheet = sheet.drop(columns="fastq_2")
    if (sheet["run"] == "").all():
        sheet = sheet.drop(columns="run")
    return sheet.reset_index(drop=True), params


def taxprofiler_sheets(t: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Samplesheets for nf-core/taxprofiler: {'short': ..., 'long': ...} (separate runs, as the docs advise)."""
    m = t[t["data"] == "metagenome"].copy()
    m["run_accession"] = _runs(m)
    out = {}
    for kind, rows in (("short", m[~m["platform"].isin(LONG)]), ("long", m[m["platform"].isin(LONG)])):
        if len(rows):
            out[kind] = pd.DataFrame({"sample": rows["sample"], "run_accession": rows["run_accession"],
                                      "instrument_platform": rows["platform"].replace({"OXFORD_NANOPORE_HQ": "OXFORD_NANOPORE",
                                                                                       "PACBIO_HIFI": "PACBIO_SMRT",
                                                                                       "PACBIO_CLR": "PACBIO_SMRT"}),
                                      "fastq_1": rows["fastq_1"], "fastq_2": rows["fastq_2"], "fasta": ""}).reset_index(drop=True)
    return out


def mag_sheet(t: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Samplesheet and parameters for nf-core/mag: short and long reads of the same sample and run on one row."""
    m = t[t["data"] == "metagenome"].copy()
    m["run"] = m["run"].where(m["run"] != "", "1")          # pair short and long rows of a sample by run
    short, long_ = m[~m["platform"].isin(LONG)], m[m["platform"].isin(LONG)]
    for part, label in ((short, "short"), (long_, "long")):
        d = part.duplicated(["sample", "run"], keep=False)
        if d.any():
            raise ReadsError(f"more than one {label}-read file for a sample and run: "
                             f"{', '.join(sorted(set(part['sample'][d])))}; give each file its own run id")
    if len(short) and short["fastq_2"].eq("").nunique() > 1:
        raise ReadsError("nf-core/mag takes either single-end or paired-end short reads in one run, not both")
    s = short.rename(columns={"fastq_1": "short_reads_1", "fastq_2": "short_reads_2", "platform": "short_reads_platform"})
    lr = long_.rename(columns={"fastq_1": "long_reads", "platform": "long_reads_platform"})
    rows = pd.merge(s[["sample", "run", "group", "short_reads_1", "short_reads_2", "short_reads_platform"]],
                    lr[["sample", "run", "group", "long_reads", "long_reads_platform"]],
                    on=["sample", "run"], how="outer", suffixes=("", "_l")).fillna("")
    rows["group"] = rows["group"].where(rows["group"] != "", rows.pop("group_l"))
    numeric = sorted(x for x in rows["sample"].unique() if re.fullmatch(r"[0-9]+", x))
    if numeric:                      # mag's schema reads them as integers and rejects them (ST-022)
        raise ReadsError("nf-core/mag rejects sample IDs made only of digits; rename them in both the reads and the "
                         f"sample table (e.g. S{numeric[0]}): {', '.join(numeric)}")
    # mag maps reads within a group and needs one platform combination per group (ST-022): unless groups are given,
    # samples with the same short/long platforms form one group
    sig = (rows["short_reads_platform"].replace("", "none") + "_" + rows["long_reads_platform"].replace("", "none")) \
        if len(short) and len(long_) else None
    if sig is None:
        sig = pd.Series("0", index=rows.index)
    rows["group"] = rows["group"].where(rows["group"] != "", sig)
    cols = ["sample", "run", "group", "short_reads_1", "short_reads_2", "long_reads", "short_reads_platform",
            "long_reads_platform"]
    if not len(short):
        cols = ["sample", "run", "group", "long_reads", "long_reads_platform"]
    params = {"single_end": True} if len(short) and (short["fastq_2"] == "").all() else {}
    return rows[cols].sort_values(["sample", "run"]).reset_index(drop=True), params


LONG_READ_SKIPPED = {"bracken", "ganon", "kmcp"}   # taxprofiler 2.0 skips these for long reads


def _long_read_databases(db: pd.DataFrame) -> tuple[pd.DataFrame, str]:
    """The sheet for a long-read run: taxprofiler skips Bracken (and ganon, KMCP) on long reads, and with a Bracken row
    Kraken2 does not run either (ST-032 N1). A Bracken row becomes a Kraken2 row on the same database, with the
    Kraken2 part of its parameters (before ';'), unless the sheet already has Kraken2 on that database."""
    db = db.copy()
    tool = db["tool"].str.lower()
    k2_names = set(db.loc[tool == "kraken2", "db_name"])
    br = db[tool == "bracken"]
    conv = br[~br["db_name"].isin(k2_names)].copy()
    conv["tool"] = "kraken2"
    conv["db_params"] = conv["db_params"].fillna("").astype(str).str.split(";").str[0]
    other = sorted(set(tool[tool.isin(LONG_READ_SKIPPED - {"bracken"})]))
    out = pd.concat([db[~tool.isin(LONG_READ_SKIPPED)], conv], ignore_index=True)
    msg = []
    if len(br):
        msg.append("Bracken does not run on long reads, so Kraken2 is used on the same database"
                   + (f" ({', '.join(conv['db_name'])})" if len(conv) else ""))
    if other:
        msg.append(f"{', '.join(other)} do not run on long reads (taxprofiler docs)")
    return out, "; ".join(msg)


def read_databases(path: str) -> pd.DataFrame:
    """The taxprofiler databases sheet as given (tool,db_name,db_params[,db_type],db_path)."""
    d = pd.read_csv(path, dtype=str, keep_default_na=False)
    need = {"tool", "db_name", "db_params", "db_path"}
    if not need <= set(d.columns):
        raise ReadsError(f"databases sheet needs the columns tool,db_name,db_params,db_path (got {','.join(d.columns)})")
    return d


def _yaml(params: dict) -> str:
    lines = []
    for k, v in params.items():
        if isinstance(v, bool):
            lines.append(f"{k}: {str(v).lower()}")
        else:
            needs_quotes = re.search(r"[:#{}\[\],&*?|<>=!%@` ]", str(v))
            lines.append(f"{k}: {shlex.quote(str(v)) if needs_quotes else v}")
    return "\n".join(lines) + "\n"


def _run_sh(pipeline: str, samples_rel: str) -> str:
    return f"""#!/usr/bin/env bash
# Runs nf-core/{pipeline} {VERSIONS[pipeline]} and imports its results into an OmiWeave project (written by omiweave prepare).
# Profile: PROFILE=docker (default), singularity, conda; extra Nextflow options are passed through, e.g. -c my.config
set -euo pipefail
cd "$(dirname "$0")"
nextflow run nf-core/{pipeline} -r {VERSIONS[pipeline]} -profile "${{PROFILE:-docker}}" \\
    -params-file params.yaml -work-dir "${{OMIWEAVE_NF_WORK:-work}}" -resume \\
    -ansi-log false -with-trace "trace_$(date +%Y%m%d_%H%M%S).txt" "$@"   # plain log + trace: progress in the app
omiweave scan results -s {samples_rel} -w project
echo "Project file: $(pwd)/project/omiweave.yaml  ->  omiweave run project/omiweave.yaml -o project/results"
"""


def prepare(reads: str, outdir: str, samples: str | None = None, databases: str | None = None,
            primer_fwd: str | None = None, primer_rev: str | None = None, skip_cutadapt: bool = False,
            amplicon_db: str | None = None, taxonomy_dir: str | None = None,
            pipelines: list[str] | None = None, sylph_taxonomy: str | None = None) -> list[str]:
    """Write one run folder per pipeline under `outdir`; returns notes (what was written, what was left out)."""
    t = read_reads(reads)
    os.makedirs(outdir, exist_ok=True)
    notes: list[str] = []
    want = set(pipelines or ["ampliseq", "taxprofiler", "mag"])
    st = None
    if samples:
        st = pd.read_csv(samples, sep="," if samples.lower().endswith(".csv") else "\t", dtype=str,
                         keep_default_na=False, encoding="utf-8")
        missing = sorted(set(t["sample"]) - set(st.iloc[:, 0]))
        if missing:
            raise ReadsError(f"samples in the reads table but not in the first column of the sample table: {', '.join(missing)}")
        st_out = os.path.join(outdir, "samples.tsv")
        st.to_csv(st_out, sep="\t", index=False)
    else:
        st_out = os.path.join(outdir, "samples.tsv")
        pd.DataFrame({"sample_id": sorted(t["sample"].unique())}).to_csv(st_out, sep="\t", index=False)
        notes.append(f"no sample table given: {st_out} lists the samples only; add groups and measurements before 'omiweave run'")

    def folder(name):
        d = os.path.join(outdir, name)
        os.makedirs(d, exist_ok=True)
        return d

    def write(d, sheet, params, pipeline):
        sheet.to_csv(os.path.join(d, "samplesheet.csv"), index=False)
        params = {"input": os.path.abspath(os.path.join(d, "samplesheet.csv")), "outdir": "results", **params}
        with open(os.path.join(d, "params.yaml"), "w", encoding="utf-8") as fh:
            fh.write(_yaml(params))
        run_st = os.path.join(d, "samples.tsv")      # only this run's samples (ST-022 I4)
        full = pd.read_csv(st_out, sep="\t", dtype=str, keep_default_na=False)
        full[full.iloc[:, 0].isin(set(sheet["sample"]))].to_csv(run_st, sep="\t", index=False)
        with open(os.path.join(d, "run.sh"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(_run_sh(pipeline, "samples.tsv"))
        os.chmod(os.path.join(d, "run.sh"), 0o755)
        notes.append(f"{os.path.relpath(d, outdir)}: nf-core/{pipeline} {VERSIONS[pipeline]}, "
                     f"{sheet['sample'].nunique()} samples, {len(sheet)} rows -> bash {os.path.join(d, 'run.sh')}")

    if "ampliseq" in want and (t["data"] == "amplicon").any():
        sheet, params = ampliseq_sheet(t)
        if skip_cutadapt:
            params["skip_cutadapt"] = True
        elif primer_fwd and primer_rev:
            params.update(primer_fwd=primer_fwd, primer_rev=primer_rev)
        else:
            raise ReadsError("ampliseq needs the PCR primers (--primer-fwd and --primer-rev), "
                             "or --skip-cutadapt for reads without primers")
        if amplicon_db:
            params["dada_ref_taxonomy"] = amplicon_db
        d = folder("ampliseq")
        if st is not None:
            meta = st[st.iloc[:, 0].isin(sheet["sample"])].rename(columns={st.columns[0]: "ID"})
            cat = [c for c in meta.columns[1:] if 1 < meta[c].nunique() < len(meta)
                   and pd.to_numeric(meta[c], errors="coerce").isna().all()]
            if cat:                      # ampliseq needs one non-numeric column with repeated values
                meta.to_csv(os.path.join(d, "metadata.tsv"), sep="\t", index=False)
                params["metadata"] = os.path.abspath(os.path.join(d, "metadata.tsv"))
            else:
                notes.append("ampliseq: no --metadata (the sample table has no non-numeric column with repeated values)")
        write(d, sheet, params, "ampliseq")

    if "taxprofiler" in want and (t["data"] == "metagenome").any():
        if not databases:
            notes.append("taxprofiler left out: give the databases sheet (--databases, columns tool,db_name,db_params,db_path)")
        else:
            db = read_databases(databases)
            tools = sorted(set(db["tool"].str.lower()))
            for kind, sheet in taxprofiler_sheets(t).items():
                d = folder(f"taxprofiler_{kind}")
                dbk = db
                if "db_type" in db.columns:
                    dbk = db[db["db_type"].str.contains(kind) | (db["db_type"] == "")]
                if kind == "long":
                    dbk, msg = _long_read_databases(dbk)
                    if msg:
                        notes.append(f"taxprofiler_long: {msg}")
                    if dbk.empty:
                        notes.append("taxprofiler_long left out: no database in the sheet runs on long reads")
                        if not os.listdir(d):
                            os.rmdir(d)
                        continue
                dbk.to_csv(os.path.join(d, "databases.csv"), index=False)
                tools_k = set(dbk["tool"].str.lower())
                if "bracken" in tools_k:          # Bracken works on Kraken2's output: taxprofiler needs both (ST-029 G3)
                    tools_k.add("kraken2")
                params = {"databases": os.path.abspath(os.path.join(d, "databases.csv")),
                          **{f"run_{x}": True for x in sorted(tools_k)},
                          "run_profile_standardisation": True,
                          "perform_runmerging": True}       # one profile per sample, not per run (ST-022)
                if params.get("run_sylph"):
                    if sylph_taxonomy:
                        params["sylph_taxonomy"] = sylph_taxonomy
                    else:                 # sylph-tax needs its taxonomy metadata (ST-022)
                        params["run_sylph"] = False
                        notes.append(f"taxprofiler_{kind}: sylph left out: give its taxonomy metadata (--sylph-taxonomy)")
                if taxonomy_dir:
                    with open(os.path.join(d, "nextflow.config"), "w", encoding="utf-8") as fh:   # read by Nextflow
                        fh.write("// written by omiweave prepare: taxpasta with the full NCBI taxonomy needs ~2 GB "
                                 "(ST-029 G5)\nprocess { withName: 'TAXPASTA_MERGE|TAXPASTA_STANDARDISE' "
                                 "{ memory = 4.GB } }\n")
                    params.update(taxpasta_taxonomy_dir=os.path.abspath(taxonomy_dir), taxpasta_add_name=True,
                                  taxpasta_add_rank=True, taxpasta_add_lineage=True, taxpasta_add_ranklineage=True)
                write(d, sheet, params, "taxprofiler")
            if not taxonomy_dir:
                notes.append("taxprofiler: no --taxonomy-dir (NCBI taxdump), so taxpasta tables will have taxonomy IDs only; "
                             "Bracken and MetaPhlAn are still read with names")
            if not tools:
                notes.append("taxprofiler: the databases sheet is empty")

    if "mag" in want and (t["data"] == "metagenome").any():
        sheet, params = mag_sheet(t)
        params["run_checkm2"] = True     # CheckM2 completeness/contamination is what OmiWeave reports (D-035)
        write(folder("mag"), sheet, params, "mag")
    if not any(n for n in notes if "->" in n):
        notes.append("nothing to run: no amplicon or metagenome rows for the chosen pipelines")
    return notes


_PAIR = re.compile(r"^(?P<s>.+?)(?:_S\d+)?(?:_L\d{3})?[._](?P<r>R?[12])(?:_001)?\.(?:fastq|fq)\.gz$")


def reads_from_folder(folder: str, data: str, platform: str) -> pd.DataFrame:
    """A reads table for every *.fastq.gz / *.fq.gz in `folder` (not recursive). Illumina-style names
    (`S1_R1_001.fastq.gz`, `S1_1.fq.gz`, `S1_S3_L001_R2_001.fastq.gz`) are paired into fastq_1/fastq_2; any other
    file, and every file of a long-read platform, is one single-read sample named after the file. Several lanes of
    one sample get run ids L001, L002, …"""
    files = sorted(f for f in os.listdir(folder) if f.endswith((".fastq.gz", ".fq.gz")))
    long_ = _PLATFORM.get(platform.lower()) in LONG
    rows: dict = {}
    for f in files:
        m = None if long_ else _PAIR.match(f)
        lane = re.search(r"_(L\d{3})[._]", f)
        if m:
            key = (m["s"], lane[1] if lane else "")
            rows.setdefault(key, {})["fastq_2" if m["r"].endswith("2") else "fastq_1"] = os.path.join(folder, f)
        else:
            key = (re.sub(r"\.(fastq|fq)\.gz$", "", f), "")
            rows.setdefault(key, {})["fastq_1"] = os.path.join(folder, f)
    out = pd.DataFrame([{"sample": s, "data": data, "platform": platform, "fastq_1": v.get("fastq_1", ""),
                         "fastq_2": v.get("fastq_2", ""), "run": lane, "group": ""} for (s, lane), v in rows.items()])
    if len(out) and out.groupby("sample")["run"].nunique().max() <= 1:
        out["run"] = ""                 # one lane per sample: no run ids needed
    return out
