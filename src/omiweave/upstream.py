"""Find OmiWeave layers in the results folder of an upstream pipeline (D-033).

`scan(folder)` looks for the documented output files of common pipelines and returns one
`Found` per layer: the data type (omiweave.catalog), the files for each slot and a note. It
reads only file names and the first lines of candidate tables; nothing is computed.

Layouts (from the pipelines' output documentation):
- nf-core/ampliseq: qiime2/abundance_tables/feature-table.tsv + qiime2/taxonomy/taxonomy.tsv +
  qiime2/phylogenetic_tree/tree.nwk, or dada2/ASV_table.tsv + dada2/ASV_tax.<db>.tsv
- nf-core/taxprofiler: bracken/<db>/bracken_<db>_combined_reports.txt,
  metaphlan/metaphlan_<db>_combined_reports.txt
- nf-core/mag: GenomeBinning/depths/bins/bin_depths_summary.tsv (or bin_refined_depths_summary.tsv),
  GenomeBinning/QC/checkm2_summary.tsv, Taxonomy/GTDB-Tk/gtdbtk_summary.tsv
- Emu / ont16s / epi2me wf-16s: emu-combined-<rank>-counts.tsv
- HUMAnN: joined *pathabundance* / *genefamilies* tables
- anything else: format detection on every table (catalog.detect)
"""
from __future__ import annotations

import glob
import os
import re
from dataclasses import dataclass, field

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


def _slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_]+", "_", text).strip("_").lower() or "layer"


def scan(folder: str) -> tuple[list[Found], list[str]]:
    """Layers found under `folder` and notes on what was seen but not used."""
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
        add(Found("nf-core/ampliseq (QIIME 2)", "amplicon_table", "amplicon",
                  {"table": q_table, "taxonomy": _one(folder, "**/qiime2/taxonomy/taxonomy.tsv"),
                   "tree": _one(folder, "**/qiime2/phylogenetic_tree/tree.nwk")},
                  "ASV table exported by QIIME 2; check marker and target."))
    else:
        d_table = _one(folder, "**/dada2/ASV_table.tsv")
        if d_table:
            taxa = [p for p in _all(folder, "**/dada2/ASV_tax.*.tsv") if "ASV_tax_species" not in p]
            add(Found("nf-core/ampliseq (DADA2)", "amplicon_table", "amplicon",
                      {"table": d_table, "taxonomy": taxa[0] if taxa else None},
                      (f"{len(taxa)} DADA2 taxonomy tables; using {os.path.basename(taxa[0])}." if len(taxa) > 1 else
                       "") + " Check marker and target."))
    # ---- nf-core/taxprofiler
    for p in _all(folder, "**/bracken/*/bracken_*_combined_reports.txt"):
        db = re.sub(r"^bracken_|_combined_reports\.txt$", "", os.path.basename(p))
        add(Found("nf-core/taxprofiler (Bracken)", "bracken", _slug(f"bracken_{db}"), {"table": p},
                  f"database {db}"))
    for p in _all(folder, "**/metaphlan/metaphlan_*_combined_reports.txt"):
        db = re.sub(r"^metaphlan_|_combined_reports\.txt$", "", os.path.basename(p))
        add(Found("nf-core/taxprofiler (MetaPhlAn)", "metaphlan", _slug(f"metaphlan_{db}"), {"table": p},
                  f"database {db}"))
    if _all(folder, "**/kraken2/*_combined_reports.txt"):
        notes.append("Kraken2 combined reports found; use the Bracken tables (abundance-corrected) instead.")
    # ---- nf-core/mag
    depths = _one(folder, "**/GenomeBinning/depths/bins/bin_refined_depths_summary.tsv",
                  "**/GenomeBinning/depths/bins/bin_depths_summary.tsv")
    if depths:
        add(Found("nf-core/mag", "mag_depths", "mags",
                  {"table": depths, "checkm2": _one(folder, "**/GenomeBinning/QC/checkm2_summary.tsv"),
                   "gtdbtk": _one(folder, "**/Taxonomy/GTDB-Tk/gtdbtk_summary.tsv")},
                  "bin depths (median coverage) from nf-core/mag; with CoverM output, prefer the 'MAGs with CoverM' type."))
    # ---- Emu (ont16s, epi2me wf-16s)
    emu = _all(folder, "**/emu-combined-*-counts.tsv")
    if emu:
        pick = next((p for p in emu if "-genus-" in p), emu[0])
        add(Found("Emu (ont16s / wf-16s)", "emu", "amplicon_ont", {"table": pick},
                  f"{len(emu)} Emu tables; using {os.path.basename(pick)} (genus rank)." if len(emu) > 1 else ""))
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
    if len(files) > MAX_FILES:
        notes.append(f"{len(files)} tables under the folder; only the first {MAX_FILES} were checked.")
        files = files[:MAX_FILES]
    names = {f.name for f in found}
    for p in sorted(files):
        if p in used:
            continue
        dtype, why = detect(p)
        if dtype is None or dtype in {"amplicon_table"} and "taxonomy" in p.lower():
            continue
        base = _slug(os.path.splitext(os.path.basename(p).replace(".gz", ""))[0])[:30]
        name, k = base, 2
        while name in names:
            name, k = f"{base}_{k}", k + 1
        names.add(name)
        add(Found("detected", dtype, name, {"table": p}, why))
    return found, notes
