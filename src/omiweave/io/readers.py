"""Readers for the output formats of common upstream tools.

Every reader returns an `Imported` object: a features x samples table of values
and a feature-annotation table. Readers never normalise; they record what kind
of values they produced (`kind`) so later steps can choose valid methods.

Supported `format` values are listed in READERS at the bottom of this file.
"""
from __future__ import annotations

import glob
import gzip
import io
import os
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from ..taxonomy import RANK_COLUMN_NAMES, RANKS, UNASSIGNED, label_at_rank, taxonomy_from_columns, taxonomy_table

# What the values mean; decides which methods are valid (CLAUDE.md §3, D-004, D-014).
KINDS = {"counts", "estimated_counts", "relative", "intensity", "coverage", "presence", "spectral_counts"}


class EmptyLayer(ValueError):
    """The file was read correctly but holds no data to analyse (e.g. every read UNCLASSIFIED,
    every sample empty). The build skips such a layer with a warning (ST-019 G1); configuration
    mistakes (no sample IDs match) still stop it."""


@dataclass
class Imported:
    values: pd.DataFrame            # features x samples
    var: pd.DataFrame               # features x annotation columns
    kind: str = "counts"            # one of KINDS
    notes: list[str] = field(default_factory=list)
    sample_info: pd.DataFrame | None = None   # samples x per-sample layer facts (e.g. CoverM mapped fraction)


def _sep_for(path: str) -> str:
    base = path[:-3] if path.endswith(".gz") else path
    return "," if base.endswith(".csv") else "\t"


def _read_table(path: str, **kw) -> pd.DataFrame:
    """Tab- or comma-separated table; gzip is detected from the name (.gz)."""
    return pd.read_csv(path, sep=_sep_for(path), comment=kw.pop("comment", None), **kw)


def _open_text(path: str):
    return gzip.open(path, "rt", encoding="utf-8") if path.endswith(".gz") else open(path, encoding="utf-8")


def _paths(spec) -> list[str]:
    """A path, a glob pattern or a list of either -> sorted list of existing files."""
    items = spec if isinstance(spec, (list, tuple)) else [spec]
    out: list[str] = []
    for it in items:
        it = str(it)
        hits = sorted(glob.glob(it)) if any(ch in it for ch in "*?[") else [it]
        out += hits
    if not out:
        raise FileNotFoundError(f"no files match {spec}")
    return out


def _concat_annotation(spec, index_col: str) -> pd.DataFrame:
    """Read one or several annotation tables (e.g. GTDB-Tk bac120 + ar53) into one,
    first occurrence of an ID wins."""
    frames = []
    for p in _paths(spec):
        t = _read_table(p)
        t = t.set_index(index_col if index_col in t.columns else t.columns[0])
        t.index = t.index.astype(str)
        frames.append(t)
    t = pd.concat(frames)
    return t[~t.index.duplicated()]


def _column_filter(first: str, keep, rename=lambda c: c):
    """usecols callable: the feature column plus the sample columns whose (renamed) name is in
    `keep`; everything when keep is None. Reading only the samples of the sample table keeps
    memory proportional to the project, not to the public table (ST-005 N8)."""
    if keep is None:
        return None
    keep = set(map(str, keep))
    return lambda c: c == first or rename(str(c)) in keep


def _numeric_columns(df: pd.DataFrame, exclude: set[str]) -> list[str]:
    return [c for c in df.columns if c not in exclude and pd.api.types.is_numeric_dtype(df[c])]


def _attach_taxonomy(var: pd.DataFrame, taxonomy: str | None) -> pd.DataFrame:
    if not taxonomy:
        return var
    t = _read_table(taxonomy)
    t = t.set_index(t.columns[0])
    t.index = t.index.astype(str)
    tax = taxonomy_table(t)
    if not len(var.index.intersection(tax.index)):
        raise ValueError(f"{taxonomy}: none of its feature IDs is in the table (first table ID: {var.index[0]}, "
                         f"first taxonomy ID: {tax.index[0] if len(tax) else '-'})")
    var = var.drop(columns=[c for c in RANKS if c in var.columns])
    return var.join(tax, how="left")


# ---------------------------------------------------------------- generic tables
def read_feature_table(table: str, taxonomy: str | None = None, kind: str = "counts",
                       feature_column: str | None = None, split_feature_id: str | None = None,
                       drop_features: list[str] | None = None, keep_samples=None, **_) -> Imported:
    """Feature table: first column = feature ID, numeric columns = samples.
    Non-numeric columns (e.g. 'taxonomy', 'Taxon', rank names) become annotation.
    Covers MetaXplore/QIIME2/DADA2/mothur exports and generic KO/gene tables.
    split_feature_id: separator between ID and description in the ID column
    (e.g. ': ' for 'K00003: homoserine dehydrogenase'); drop_features: IDs to remove
    (e.g. [UNGROUPED, UNMAPPED])."""
    # QIIME 2 / biom exports start with '# Constructed from biom file' above the '#OTU ID' header
    # (ST-018 G1): the header is the last of the leading '#' lines
    with _open_text(table) as fh:
        lead = []
        for ln in fh:
            if not ln.startswith("#"):
                break
            lead.append(ln)
    skip = max(len(lead) - 1, 0)
    usecols = None
    if keep_samples is not None:
        head = _read_table(table, comment=None, nrows=5, skiprows=skip)
        numeric = set(_numeric_columns(head, exclude=set())) - {head.columns[0]}
        keep = set(map(str, keep_samples))
        usecols = [c for c in head.columns if c not in numeric or str(c) in keep]
    df = _read_table(table, comment=None, usecols=usecols, skiprows=skip)
    if df.columns[0].startswith("#"):
        df = df.rename(columns={df.columns[0]: df.columns[0].lstrip("# ")})
    fcol = feature_column or df.columns[0]
    df[fcol] = df[fcol].astype(str)
    if split_feature_id:
        parts = df[fcol].str.split(split_feature_id, n=1, regex=False)
        df["description"] = parts.str[1]
        df[fcol] = parts.str[0].str.strip()
    if drop_features:
        df = df[~df[fcol].isin([str(x) for x in drop_features])]
    df = df.set_index(fcol)
    samples = _numeric_columns(df, exclude=set())
    values = df[samples].astype(float)
    var = df[[c for c in df.columns if c not in samples]].copy()
    tax = taxonomy_from_columns(var)
    if tax is None:
        for c in ["taxonomy", "Taxon", "Taxonomy", "lineage"]:
            if c in var.columns:
                tax = taxonomy_table(var[c])
                break
    if tax is not None:
        var = var.drop(columns=[c for c in var.columns if c.lower() in set(RANKS) | {"kingdom"}], errors="ignore")
        var = var.join(tax)
    var = _attach_taxonomy(var, taxonomy)
    return Imported(values, var, kind)


def read_emu(table: str, min_count: float = 1.0, **_) -> Imported:
    """ont16s / Emu `emu-combined-<rank>[-counts].tsv`: rank columns + sample columns.
    Features are named at the table's deepest rank; rows without a name at that rank
    become '<deepest assigned taxon> (<rank>) unclassified' (D-013).
    `-counts` tables hold EM *estimated* read counts (non-integer): kind
    'estimated_counts', values < min_count set to 0 (D-014)."""
    df = _read_table(table)
    tax = taxonomy_from_columns(df)
    if tax is None:
        raise ValueError(f"Emu table without rank columns: {table}")
    rank_cols = {c for c in df.columns if c.lower() in RANK_COLUMN_NAMES}
    samples = [c for c in _numeric_columns(df, exclude={"tax_id"} | rank_cols)]
    deepest = [r for r in RANKS if tax[r].notna().any()]
    labels = label_at_rank(tax, deepest[-1]) if deepest else pd.Series(UNASSIGNED, index=df.index)
    values = df[samples].fillna(0).astype(float)
    values.index = pd.Index(labels.values, name=None)
    values = values.groupby(level=0).sum()
    tax.index = pd.Index(labels.values, name=None)
    tax = tax[~tax.index.duplicated()].loc[values.index]
    tax.loc[tax.index == UNASSIGNED, :] = None
    notes = []
    if "counts" in os.path.basename(table):
        kind = "estimated_counts"
        small = int(((values > 0) & (values < min_count)).to_numpy().sum())
        values = values.where(values >= min_count, 0.0)
        notes.append(f"Emu estimated counts (EM, non-integer): {small} non-zero values < {min_count} set to 0.")
    else:
        kind = "relative"
    values.columns = [str(c) for c in values.columns]
    return Imported(values, tax, kind, notes)


def read_bracken(table, sample_pattern: str = r"(_bracken.*)?(\.(tsv|txt|bracken))?(\.gz)?$", **_) -> Imported:
    """Bracken output. Either the `combine_bracken_outputs.py` table (name, taxonomy_id,
    taxonomy_lvl, <s>.bracken_num, <s>.bracken_frac) or one/several per-sample Bracken
    files (name, taxonomy_id, taxonomy_lvl, ..., new_est_reads, fraction_total_reads);
    for per-sample files the sample name is the file name minus `sample_pattern`.
    Uses read numbers."""
    cols, lvl, ids = {}, "S", {}
    for path in _paths(table):
        df = _read_table(path)
        df.index = df["name"].astype(str).str.strip()
        lvl = str(df["taxonomy_lvl"].iloc[0]).upper() if "taxonomy_lvl" in df.columns and len(df) else lvl
        if "taxonomy_id" in df.columns:
            ids.update(df["taxonomy_id"].to_dict())
        num = [c for c in df.columns if c.endswith("_num")]
        if num:
            for c in num:
                cols[re.sub(r"\.bracken_num$|_num$", "", c)] = df[c].astype(float)
        elif "new_est_reads" in df.columns:
            cols[re.sub(sample_pattern, "", os.path.basename(path))] = df["new_est_reads"].astype(float)
        else:
            raise ValueError(f"{path}: not a Bracken table (no *_num or new_est_reads columns)")
    values = pd.DataFrame(cols).fillna(0)
    values = values.groupby(level=0).sum()
    rank = {"S": "species", "G": "genus", "F": "family", "O": "order", "C": "class", "P": "phylum"}.get(lvl[:1], "species")
    tax = pd.DataFrame(index=values.index, columns=RANKS, dtype=object)
    tax[rank] = values.index
    if rank == "species":
        tax["genus"] = [n.split()[0] if " " in n else None for n in values.index]
    var = tax.copy()
    var["taxonomy_id"] = [ids.get(i) for i in values.index]
    return Imported(values, var, "counts",
                    ["Bracken table carries only one rank; higher ranks are missing unless a taxonomy file is given."])


def read_metaphlan(table: str, level: str = "species", keep_samples=None, **_) -> Imported:
    """MetaPhlAn (2-4) merged abundance table, plain or .gz. Keeps rows that end at `level`.
    Header line: 'clade_name' (MetaPhlAn 3/4), '#SampleID' or 'ID' (MetaPhlAn 2 merge)."""
    with _open_text(table) as fh:
        lines = fh.readlines()
    hdr = re.compile(r"^#?\s*(clade_name|sampleid|id|sample_id)\t", re.IGNORECASE)
    start = next((i for i, ln in enumerate(lines) if hdr.match(ln)), None)
    if start is None:
        start = next((i for i, ln in enumerate(lines) if not ln.startswith("#")), None)
    if start is None:
        raise ValueError(f"{table}: no MetaPhlAn header line (clade_name / #SampleID / ID) found")
    letter = {"species": "s", "genus": "g", "family": "f", "order": "o", "class": "c", "phylum": "p"}[level]
    body = [ln for ln in lines[start + 1:] if ln.split("\t", 1)[0].split("|")[-1].startswith(f"{letter}__")]
    text = lines[start].lstrip("#")
    del lines
    first = text.split("\t", 1)[0].strip()
    df = pd.read_csv(io.StringIO(text + "".join(body)), sep="\t", usecols=_column_filter(first, keep_samples))
    del body
    if df.empty:
        raise EmptyLayer(f"{table}: no rows at level {level} (e.g. all reads UNCLASSIFIED); nothing to analyse")
    cc = df.columns[0]
    last = df[cc].astype(str).str.split("|").str[-1]
    df = df[last.str.startswith(f"{letter}__")]
    df.index = df[cc].astype(str)
    samples = _numeric_columns(df, exclude={"NCBI_tax_id", "clade_taxid"})
    tax = taxonomy_table(pd.Series(df.index, index=df.index))
    # D-013 labels: 's__Alistipes_unclassified' -> 'Alistipes (genus) unclassified' (kept, not dropped; ST-005 N2)
    new_index = pd.Index(label_at_rank(tax, level).values, name=None)
    values = df[samples].astype(float)
    values.index = new_index
    tax.index = new_index
    return Imported(values.groupby(level=0, dropna=False).sum(), tax[~tax.index.duplicated()], "relative")


_GENOME_EXT = re.compile(r"(\.(fa|fasta|fna|fas))?(\.gz)?$", re.I)


def genome_key(name) -> str:
    """Genome names without a FASTA extension: 'bin.12.fa' and 'bin.12' are one genome
    (binners, CheckM and GTDB-Tk differ in whether they keep it)."""
    return _GENOME_EXT.sub("", str(name).strip())


def _annotate_genomes(values: pd.DataFrame, checkm2, gtdbtk, notes: list[str], busco=None) -> pd.DataFrame:
    var = pd.DataFrame(index=values.index)
    keys = pd.Index([genome_key(g) for g in values.index])
    if busco:
        # nf-core/mag's default bin QC (ST-018 G13): BUSCO percentages; no contamination estimate
        b = _concat_annotation(busco, "Input_file")
        b.index = [genome_key(i) for i in b.index]
        b = b[~b.index.duplicated()]
        for col in ["Complete", "Single", "Duplicated", "Fragmented", "Missing"]:
            if col in b.columns:
                var[f"BUSCO_{col}"] = pd.to_numeric(b.reindex(keys)[col].astype(str).str.rstrip("%"),
                                                    errors="coerce").to_numpy()
        if "Dataset" in b.columns:
            var["BUSCO_dataset"] = b.reindex(keys)["Dataset"].to_numpy()
        notes.append("Bin quality from BUSCO (complete/duplicated single-copy genes); BUSCO gives no contamination "
                     "estimate comparable to CheckM2.")
    if checkm2:
        q = _concat_annotation(checkm2, "Name")
        q.index = [genome_key(i) for i in q.index]
        q = q[~q.index.duplicated()]
        cols = [c for c in ["Completeness", "Contamination", "Genome_Size", "GC_Content"] if c in q.columns]
        var[cols] = q.reindex(keys)[cols].to_numpy()
        miss = [g for g, k in zip(values.index, keys) if k not in q.index]
        if miss:
            notes.append(f"{len(miss)} genome(s) without CheckM2 quality: {miss[:5]}")
    if gtdbtk:
        g = _concat_annotation(gtdbtk, "user_genome")
        g.index = [genome_key(i) for i in g.index]
        g = g[~g.index.duplicated()]
        tax = taxonomy_table(g["classification"]).reindex(keys)
        tax.index = values.index
        var = var.join(tax)
        miss = [x for x, k in zip(values.index, keys) if k not in g.index]
        if miss:
            notes.append(f"{len(miss)} genome(s) without GTDB-Tk taxonomy: {miss[:5]}")
    return var


_PSEUDO_BIN = re.compile(r"(\.|_)(unbinned|noclass|lowDepth|tooShort)(\.|_|$)", re.I)


def read_mag_depths(table, checkm2=None, gtdbtk=None, busco=None, keep_samples=None, keep_unbinned: bool = False,
                    binning_set: str | list[str] | None = None, **_) -> Imported:
    """Per-sample depth of each bin, e.g. nf-core/mag `GenomeBinning/depths/bins/bin_depths_summary.tsv`
    (first column the bin, then one column per sample, optionally named 'Depth <sample>').
    Depth is coverage, not a read share: profiles are relative to the summed depth of the bins
    in each sample."""
    frames = []
    for p in _paths(table):
        d = _read_table(p)
        frames.append(d.set_index(d.columns[0]))
    df = pd.concat(frames, axis=1)
    df.index = df.index.astype(str)
    df.columns = [re.sub(r"^Depth\s+", "", str(c)) for c in df.columns]
    cols = _numeric_columns(df, exclude=set())
    if keep_samples is not None:
        cols = [c for c in cols if c in set(map(str, keep_samples))]
    values = df[cols].astype(float).fillna(0)
    notes = ["MAG depths (median coverage per bin): profiles are shares of the summed bin depth per sample, "
             "not of the reads; unbinned reads are not counted."]
    pseudo = [g for g in values.index if _PSEUDO_BIN.search(str(g))]
    if pseudo and not keep_unbinned:
        values = values.drop(index=pseudo)
        notes.append(f"{len(pseudo)} unbinned/noclass contig sets removed (not genomes; keep with keep_unbinned: true).")
    def bin_set(g):
        m = re.match(r"^([A-Za-z0-9]+-[A-Za-z0-9]+)-", str(g))
        return m.group(1) if m else None
    sets = sorted({s for s in map(bin_set, values.index) if s})
    if binning_set:
        want = [binning_set] if isinstance(binning_set, str) else list(binning_set)
        unknown = [w for w in want if w not in sets]
        if unknown:
            raise ValueError(f"{table}: binning_set {unknown} not in the table (sets: {', '.join(sets)})")
        values = values.loc[[bin_set(g) in want for g in values.index]]
        notes.append(f"bins of {', '.join(want)} only (binning_set); other sets: "
                     f"{', '.join(s for s in sets if s not in want) or 'none'}.")
    elif len(sets) > 1:
        counts = pd.Series([bin_set(g) for g in values.index]).value_counts()
        notes.append(f"WARNING: {len(sets)} assembler-binner sets in one table ({', '.join(f'{s} {n}' for s, n in counts.items())} "
                     f"bins): the same genome can appear once per set, which inflates richness and shares. Choose one "
                     f"with the layer option binning_set (e.g. binning_set: {counts.index[0]}), or use refined (DAS Tool) bins.")
    var = _annotate_genomes(values, checkm2, gtdbtk, notes, busco)
    return Imported(values, var, "coverage", notes)


_NCBI_RANK = {"superkingdom": "domain", "domain": "domain", "realm": "domain", "phylum": "phylum", "class": "class",
              "order": "order", "family": "family", "genus": "genus", "species": "species"}


def read_taxpasta(table, level: str = "species", keep_samples=None, **_) -> Imported:
    """taxpasta standardised profile (nf-core/taxprofiler `taxpasta/<tool>_<db>.tsv`): `taxonomy_id`
    plus one count column per sample, optionally `name`, `rank`, `lineage`, `id_lineage`, `rank_lineage`
    (taxprofiler --taxpasta_add_name / _rank / _lineage / _ranklineage with --taxpasta_taxonomy_dir).
    With `rank`, only rows at `level` are kept (profilers such as Kraken2 report every rank, so
    rows of different ranks would count the same reads twice). With `lineage` + `rank_lineage`
    the features get a full taxonomy; with `name` only, the name; otherwise 'taxid <id>' (D-037)."""
    head = _read_table(table, nrows=0)
    meta_cols = [c for c in head.columns if c in {"taxonomy_id", "name", "rank", "lineage", "id_lineage", "rank_lineage"}]
    usecols = None
    if keep_samples is not None:
        keep = set(map(str, keep_samples))
        usecols = meta_cols + [c for c in head.columns if c not in meta_cols and str(c) in keep]
    df = _read_table(table, usecols=usecols, dtype={c: str for c in meta_cols})
    notes = []
    if "taxonomy_id" not in df.columns:
        raise ValueError(f"{table}: no taxonomy_id column; not a taxpasta table")
    unclassified = df["taxonomy_id"].astype(str).str.strip() == "0"   # taxpasta: 0 = unclassified (ST-021 G3)
    if unclassified.any():
        sc = [c for c in df.columns if c not in meta_cols]
        v = df[sc].apply(pd.to_numeric, errors="coerce").fillna(0)
        tot = v.sum()
        share = (v[unclassified.values].sum() / tot.where(tot > 0)).dropna()
        df = df[~unclassified]
        notes.append("Unclassified reads (taxonomy ID 0) removed" + (f": {share.median():.0%} of reads per sample "
                     f"(median; range {share.min():.0%}–{share.max():.0%})" if len(share) else "")
                     + "; relative abundances are of the classified reads.")
        if df.empty:
            raise EmptyLayer(f"{table}: only unclassified reads")
    if "rank" in df.columns:
        n0 = len(df)
        df = df[df["rank"].astype(str).str.lower() == level]
        notes.append(f"{len(df)} of {n0} taxa at rank {level} kept (other ranks hold the same reads again).")
        if df.empty:
            raise EmptyLayer(f"{table}: no taxa at rank {level}")
    else:
        notes.append("No 'rank' column (taxprofiler --taxpasta_add_rank): rows of different ranks are kept; for "
                     "profilers that report every rank (Kraken2, Centrifuge) reads can be counted more than once.")
    samples = [c for c in df.columns if c not in meta_cols]
    values = df[samples].apply(pd.to_numeric, errors="coerce").fillna(0)
    tid = df["taxonomy_id"].astype(str)
    if "lineage" in df.columns and "rank_lineage" in df.columns:
        rows = []
        for lin, rl in zip(df["lineage"].fillna(""), df["rank_lineage"].fillna("")):
            names, ranks = str(lin).split(";"), str(rl).split(";")
            row = dict.fromkeys(RANKS)
            for nm, rk in zip(names, ranks):
                r = _NCBI_RANK.get(rk.strip().lower())
                if r and nm.strip():
                    row[r] = nm.strip()
            rows.append(row)
        tax = pd.DataFrame(rows, columns=RANKS)
        tax.index = tid.values
        values.index = tid.values
        labels = label_at_rank(tax, level)
        values.index = labels.values
        tax.index = labels.values
        values = values.groupby(level=0).sum()
        tax = tax[~tax.index.duplicated()]
    else:
        names = df["name"].astype(str) if "name" in df.columns else "taxid " + tid
        values.index = names.values
        values = values.groupby(level=0).sum()
        tax = pd.DataFrame(index=values.index, columns=RANKS)
        if "name" in df.columns and "rank" in df.columns and level in RANKS:
            tax[level] = values.index
        if "name" not in df.columns:
            notes.append("Taxa are NCBI taxonomy IDs only, so no rank filter: counts at different ranks are mixed. Run taxprofiler with --taxpasta_add_name and "
                         "--taxpasta_add_lineage (needs --taxpasta_taxonomy_dir) for names and ranks.")
    return Imported(values, tax, "counts", notes)


def read_coverm(table, method: str | None = None, checkm2=None, gtdbtk=None, **_) -> Imported:
    """CoverM `genome` output (Genome, '<sample> <Method>' columns); `table` may be a list
    or glob of per-sample files. Annotates MAGs with CheckM2 quality and GTDB-Tk
    taxonomy (each may be a list, e.g. bac120 + ar53 summaries). The 'unmapped' row is
    removed from the features but kept as the per-sample mapped fraction."""
    frames = []
    for p in _paths(table):
        d = _read_table(p)
        frames.append(d.set_index(d.columns[0]))
    df = pd.concat(frames, axis=1)
    df.index = df.index.astype(str)
    methods = sorted({c.split(" ", 1)[1] for c in df.columns if " " in c})
    if method is None:
        for m in ["Relative Abundance (%)", "TPM", "Mean", "Trimmed Mean", "Read Count"]:
            if m in methods:
                method = m
                break
    cols = [c for c in df.columns if c.endswith(" " + method)] if method else list(df.columns)
    allv = df[cols].apply(pd.to_numeric, errors="coerce")
    allv.columns = [c[: -len(method) - 1] if method else c for c in cols]
    notes = [f"CoverM method used: {method}"]
    sample_info = None
    if "unmapped" in allv.index and method == "Relative Abundance (%)":
        mapped = (100 - allv.loc["unmapped"].astype(float)) / 100
        sample_info = pd.DataFrame({"mapped_fraction": mapped})
    values = allv.drop(index=["unmapped"], errors="ignore").fillna(0).astype(float)
    var = _annotate_genomes(values, checkm2, gtdbtk, notes)
    kind = {"Read Count": "counts", "Relative Abundance (%)": "relative"}.get(method or "", "coverage")
    return Imported(values, var, kind, notes, sample_info)


def read_featurecounts(table: str, **_) -> Imported:
    """featureCounts output: Geneid, Chr, Start, End, Strand, Length, <bam>..."""
    df = pd.read_csv(table, sep="\t", comment="#")
    df = df.set_index("Geneid")
    df.index = df.index.astype(str)
    meta = ["Chr", "Start", "End", "Strand", "Length"]
    samples = [c for c in df.columns if c not in meta]
    values = df[samples].astype(float)
    values.columns = [re.sub(r"(\.sorted)?(\.bam)?$", "", os.path.basename(c)) for c in samples]
    return Imported(values, df[[c for c in meta if c in df.columns]], "counts")


def read_salmon(table: str, **_) -> Imported:
    """Salmon: a glob or directory containing <sample>/quant.sf. Uses NumReads."""
    paths = sorted(glob.glob(os.path.join(table, "*", "quant.sf"))) if os.path.isdir(table) else sorted(glob.glob(table))
    if not paths:
        raise FileNotFoundError(f"no quant.sf found under {table}")
    cols, length = {}, None
    for p in paths:
        q = pd.read_csv(p, sep="\t", index_col=0)
        cols[os.path.basename(os.path.dirname(p))] = q["NumReads"]
        length = q["Length"]
    values = pd.DataFrame(cols).fillna(0)
    values.index = values.index.astype(str)
    return Imported(values, pd.DataFrame({"Length": length}), "counts")


def read_maxquant(table: str, intensity: str = "LFQ intensity", **_) -> Imported:
    """MaxQuant proteinGroups.txt. Drops reverse hits, contaminants and
    'only identified by site'. Zero intensities become missing (not detected)."""
    df = pd.read_csv(table, sep="\t", low_memory=False)
    for flag in ["Reverse", "Potential contaminant", "Only identified by site"]:
        if flag in df.columns:
            df = df[df[flag].astype(str) != "+"]
    df.index = df["Protein IDs"].astype(str).str.split(";").str[0] if "Protein IDs" in df.columns else df.index.astype(str)
    cols = [c for c in df.columns if c.startswith(intensity + " ")]
    if not cols:
        cols = [c for c in df.columns if c.startswith("Intensity ")]
        intensity = "Intensity"
    values = df[cols].astype(float).replace(0, np.nan)
    values.columns = [c[len(intensity) + 1:] for c in cols]
    keep = [c for c in ["Protein names", "Gene names", "Fasta headers", "Peptides"] if c in df.columns]
    return Imported(values, df[keep].copy(), "intensity", ["MaxQuant zeros treated as not detected (NaN)."])


def read_fragpipe(table: str, **_) -> Imported:
    """FragPipe combined_protein.tsv, '<sample> MaxLFQ Intensity' columns."""
    df = pd.read_csv(table, sep="\t")
    df.index = df["Protein"].astype(str) if "Protein" in df.columns else df.iloc[:, 0].astype(str)
    cols = [c for c in df.columns if c.endswith(" MaxLFQ Intensity")] or [c for c in df.columns if c.endswith(" Intensity")]
    values = df[cols].astype(float).replace(0, np.nan)
    values.columns = [re.sub(r" (MaxLFQ )?Intensity$", "", c) for c in cols]
    keep = [c for c in ["Gene", "Description", "Organism"] if c in df.columns]
    return Imported(values, df[keep].copy(), "intensity")


def _humann_sample(c: str) -> str:
    return re.sub(r"_(Abundance|Abundance-RPKs|Abundance-CPM).*$", "", c)


def read_humann(table: str, stratified: bool = False, keep_samples=None, **_) -> Imported:
    """HUMAnN joined genefamilies/pathabundance (optionally regrouped to KO/EC), plain or
    .gz. Stratified rows ('|') are dropped while reading unless stratified=True; with
    keep_samples only those sample columns are read."""
    first = pd.read_csv(table, sep="\t", nrows=0).columns[0]
    parts = []
    for chunk in pd.read_csv(table, sep="\t", chunksize=20000, dtype={first: str},
                             usecols=_column_filter(first, keep_samples, _humann_sample)):
        fcol = chunk.columns[0]
        chunk[fcol] = chunk[fcol].astype(str)
        parts.append(chunk if stratified else chunk[~chunk[fcol].str.contains("|", regex=False)])
    df = pd.concat(parts)
    fcol = df.columns[0]
    df = df[~df[fcol].isin(["UNMAPPED", "UNINTEGRATED", "UNGROUPED"])]
    df = df.set_index(fcol)
    values = df.astype(float)
    values.columns = [_humann_sample(c) for c in values.columns]
    var = pd.DataFrame(index=values.index)
    var["description"] = [i.split(": ", 1)[1] if ": " in i else "" for i in values.index]
    values.index = [i.split(": ", 1)[0] for i in values.index]
    var.index = values.index
    return Imported(values, var, "relative")


_FASTA_EXT = re.compile(r"\.(fa|fna|fasta|fas)(\.gz)?$")


def genome_name(name: object) -> str:
    return _FASTA_EXT.sub("", str(name))


def read_dram_genomes(table: str, **_) -> pd.DataFrame:
    """Genome x KO copy-number table from either a DRAM annotations.tsv (long: one row per
    gene with 'fasta'/'bin' and 'ko_id'/'kegg_id') or a wide KO x genome matrix
    (e.g. a KOfam summary: first column KO, optional description columns, one numeric
    column per genome)."""
    df = _read_table(table, low_memory=False)
    gcol = "fasta" if "fasta" in df.columns else ("bin" if "bin" in df.columns else None)
    kcol = next((c for c in ["ko_id", "kegg_id"] if c in df.columns), None)
    if gcol and kcol:
        sub = df[[gcol, kcol]].dropna()
        sub = sub.assign(**{kcol: sub[kcol].astype(str).str.split(",")}).explode(kcol)
        sub[kcol] = sub[kcol].str.strip()
        out = sub.groupby([gcol, kcol]).size().unstack(fill_value=0).astype(float)
    else:
        fcol = df.columns[0]
        df[fcol] = df[fcol].astype(str)
        df = df.set_index(fcol)
        num = _numeric_columns(df, exclude=set())
        if not num:
            raise ValueError(f"{table}: neither DRAM annotations (fasta/bin + ko_id) nor a KO x genome matrix")
        out = df[num].fillna(0).astype(float).T
    out.index = [genome_name(i) for i in out.index]
    out.columns = out.columns.astype(str)
    return out


def read_melon(table, db: str | None = None, keep_samples=None, **_) -> Imported:
    """nf-core/taxprofiler melon output: one table per sample in melon/<db>/<sample>_<db>/<file>.tsv with rank columns
    (superkingdom … species), `copy` (estimated genome copies), `abundance` (relative) and `identity`. The sample is the
    folder name without `_<db>`. Values: relative abundance (melon estimates genome copies from marker genes)."""
    files = [table] if isinstance(table, str) else list(table)
    cols, tax_rows = {}, {}
    for f in files:
        smp = os.path.basename(os.path.dirname(f))
        if db and smp.endswith(f"_{db}"):
            smp = smp[: -len(db) - 1]
        if keep_samples is not None and smp not in keep_samples:
            continue
        df = _read_table(f)
        if "abundance" not in df.columns:
            raise ValueError(f"{f}: no 'abundance' column; not a melon profile")
        tax = taxonomy_from_columns(df)
        if tax is None:
            raise ValueError(f"{f}: no rank columns; not a melon profile")
        deepest = [r for r in RANKS if tax[r].notna().any()]
        labels = label_at_rank(tax, deepest[-1]) if deepest else pd.Series(UNASSIGNED, index=df.index)
        v = pd.to_numeric(df["abundance"], errors="coerce").fillna(0)
        v.index = labels.values
        v = v.groupby(level=0).sum()
        cols[smp] = cols[smp].add(v, fill_value=0) if smp in cols else v
        tax.index = labels.values
        for k, row in tax[~tax.index.duplicated()].iterrows():
            tax_rows.setdefault(k, row)
    if not cols:
        raise EmptyLayer("melon: no per-sample tables for the samples of the sample table")
    values = pd.DataFrame(cols).fillna(0.0)
    if values.empty or not (values.to_numpy() > 0).any():
        raise EmptyLayer("melon: no classified reads in any sample")
    var = pd.DataFrame(tax_rows).T.reindex(values.index)
    var.loc[var.index == UNASSIGNED, :] = None
    return Imported(values, var, "relative", [f"melon: {len(cols)} per-sample tables combined; relative abundances."])


COG_CATEGORIES = {
    "J": "Translation, ribosomal structure and biogenesis", "A": "RNA processing and modification",
    "K": "Transcription", "L": "Replication, recombination and repair", "B": "Chromatin structure and dynamics",
    "D": "Cell cycle control, cell division, chromosome partitioning", "Y": "Nuclear structure",
    "V": "Defense mechanisms", "T": "Signal transduction mechanisms", "M": "Cell wall/membrane/envelope biogenesis",
    "N": "Cell motility", "Z": "Cytoskeleton", "W": "Extracellular structures",
    "U": "Intracellular trafficking, secretion, and vesicular transport",
    "O": "Posttranslational modification, protein turnover, chaperones", "X": "Mobilome: prophages, transposons",
    "C": "Energy production and conversion", "G": "Carbohydrate transport and metabolism",
    "E": "Amino acid transport and metabolism", "F": "Nucleotide transport and metabolism",
    "H": "Coenzyme transport and metabolism", "I": "Lipid transport and metabolism",
    "P": "Inorganic ion transport and metabolism", "Q": "Secondary metabolites biosynthesis, transport and catabolism",
    "R": "General function prediction only", "S": "Function unknown",
}


def orf_functions(annotation: str, function: str, kofam: str = "threshold", min_tools: int = 2) -> tuple[pd.DataFrame, list[str]]:
    """ORF → function map from a metatdenovo annotation summary (D-048): columns orf, function, weight (the share of
    the ORF's reads given to that function; an ORF's weights sum to 1), description.
    - ko (`*.kofamscan.tsv.gz`): KofamScan's own assignment rule, score ≥ the KO's threshold; KOs without a threshold
      are not assigned; an ORF with several significant KOs gets the highest-scoring one. kofam='best' instead takes
      the top hit whatever its score (`*.kofamscan-uniq.tsv.gz`, metatdenovo's n_kofamscan).
    - cazy (`*.dbcan.tsv.gz`): families in 'Recommend Results' supported by ≥ `min_tools` of dbCAN's tools, eCAMI
      suffix `_eN` removed; several families share the ORF's reads equally.
    - cog (`*.emapper.tsv.gz`): COG_category letters; several letters share the ORF's reads equally."""
    t = _read_table(annotation, dtype=str)
    notes = []
    if "orf" not in t.columns:
        raise ValueError(f"{annotation}: no 'orf' column; not a metatdenovo annotation summary")
    if function == "ko":
        need = {"ko", "thrshld", "score"}
        if not need <= set(t.columns):
            raise ValueError(f"{annotation}: needs the columns ko, thrshld, score (KofamScan summary)")
        t["score"] = pd.to_numeric(t["score"], errors="coerce")
        thr = pd.to_numeric(t["thrshld"], errors="coerce")
        if kofam == "best":
            t = t.sort_values("score", ascending=False).drop_duplicates("orf")
            notes.append("KO = top KofamScan hit per ORF without its threshold (as metatdenovo's n_kofamscan): "
                         "many such hits are below the KO's calibrated threshold.")
        else:
            n_hits = len(t)
            t = t[thr.notna() & (t["score"] >= thr)].sort_values("score", ascending=False).drop_duplicates("orf")
            notes.append(f"KO = KofamScan hits with score ≥ the KO's threshold ({len(t)} ORFs of {n_hits} hit rows); "
                         "KOs without a threshold are not assigned; one KO per ORF (highest score).")
        m = pd.DataFrame({"orf": t["orf"], "function": t["ko"], "weight": 1.0,
                          "description": t.get("ko_definition", "")})
    elif function == "cazy":
        col = "Recommend Results"
        if col not in t.columns:
            raise ValueError(f"{annotation}: no '{col}' column (dbCAN summary)")
        tools = pd.to_numeric(t.get("#ofTools"), errors="coerce").fillna(0)
        t = t[(tools >= min_tools) & t[col].notna() & (t[col] != "-")]
        rows = []
        for orf, rec in zip(t["orf"], t[col]):
            fams = sorted({re.sub(r"_e\d+$", "", f.strip()) for f in str(rec).split("|") if f.strip() and f.strip() != "-"})
            rows += [(orf, f, 1 / len(fams), "") for f in fams]
        m = pd.DataFrame(rows, columns=["orf", "function", "weight", "description"])
        notes.append(f"CAZy families supported by at least {min_tools} dbCAN tools (eCAMI suffixes removed); several "
                     "families share an ORF's reads equally.")
    elif function == "cog":
        if "COG_category" not in t.columns:
            raise ValueError(f"{annotation}: no 'COG_category' column (eggNOG-mapper summary)")
        rows = []
        for orf, cat in zip(t["orf"], t["COG_category"]):
            letters = [c for c in str(cat) if c in COG_CATEGORIES]
            rows += [(orf, c, 1 / len(letters), COG_CATEGORIES[c]) for c in letters]
        m = pd.DataFrame(rows, columns=["orf", "function", "weight", "description"])
        notes.append("COG functional categories from eggNOG-mapper; an ORF with several letters shares its reads "
                     "equally.")
    else:
        raise ValueError(f"unknown function '{function}' (ko, cazy or cog)")
    return m, notes


def read_metatdenovo(table: str, stats: str | None = None, keep_samples=None, annotation: str | None = None,
                     function: str | None = None, kofam: str = "threshold", min_tools: int = 2, **_) -> Imported:
    """nf-core/metatdenovo summary counts `summary_tables/<assembly>.<set>.counts.tsv.gz` (set = ORF caller,
    locus_consolidate or protein_consolidate_<id>). The table is long (orf, sample, count, tpm; zeros omitted) and is
    pivoted to ORF × sample on `count`, missing = 0 (ST-024 M2). `stats` = `<assembly>.<set>.overall_stats.tsv.gz`
    gives per-sample reads after trimming and the reads assigned to ORFs."""
    df = _read_table(table, dtype={"orf": str, "sample": str})
    need = {"orf", "sample", "count"}
    if not need <= set(df.columns):
        raise ValueError(f"{table}: needs the columns orf, sample, count (metatdenovo summary counts)")
    notes_pre = []
    if keep_samples is not None:
        # metatdenovo names a sample merged from several runs '<sample>_1' (ST-024 M8, ST-025 G3)
        merged = {x: re.sub(r"_\d+$", "", x) for x in df["sample"].unique()
                  if x not in keep_samples and re.sub(r"_\d+$", "", x) in keep_samples}
        if merged:
            df = df.assign(sample=df["sample"].replace(merged))
            notes_pre.append("Samples merged from several runs renamed: "
                             + ", ".join(f"{k} → {v}" for k, v in sorted(merged.items())))
        missing = sorted(set(df["sample"]) - set(keep_samples))
        if missing:
            notes_pre.append(f"Not in the sample table, left out: {', '.join(missing[:5])}"
                             + (f" and {len(missing) - 5} more" if len(missing) > 5 else ""))
        df = df[df["sample"].isin(keep_samples)]
    if df.empty:
        raise EmptyLayer(f"{table}: no counts for the samples of the sample table")
    values = df.pivot_table(index="orf", columns="sample", values="count", aggfunc="sum", fill_value=0).astype(float)
    values.columns = [str(c) for c in values.columns]
    values.columns.name = None
    ann = [c for c in ["chr", "length", "callers", "n_loci"] if c in df.columns]
    var = df.drop_duplicates("orf").set_index("orf")[ann].reindex(values.index)
    var = var.rename(columns={"chr": "contig"})
    notes = [f"metatdenovo counts ({os.path.basename(table)}): long table pivoted to {values.shape[0]} ORFs × "
             f"{values.shape[1]} samples; ORFs without reads in a sample are 0."
             + ("" if function else " Features are ORFs: without a function annotation they are not comparable "
                                    "across assemblies.")] + notes_pre
    if function:                     # sum the ORFs' reads per function (D-048)
        fmap, fnotes = orf_functions(annotation, function, kofam, min_tools)
        shared = values.index.intersection(fmap["orf"].unique())
        if not len(shared):
            raise ValueError(f"{annotation}: none of its ORF IDs is in {os.path.basename(table)} (first ORF in the "
                             f"counts: {values.index[0]}, in the annotation: {fmap['orf'].iloc[0] if len(fmap) else '-'})")
        w = fmap[fmap["orf"].isin(shared)]
        long = values.loc[w["orf"]].mul(w["weight"].to_numpy(), axis=0)
        long.index = w["function"].to_numpy()
        fvalues = long.groupby(level=0).sum()
        share = (fvalues.sum() / values.sum()).replace([np.inf], np.nan).dropna()
        notes += fnotes + [f"{len(shared)} of {len(values)} ORFs have a {function.upper()} assignment; they carry "
                           f"{share.median():.0%} of the reads per sample (median; range {share.min():.0%}–"
                           f"{share.max():.0%}). Values are reads on assigned ORFs: shares are of assigned reads."]
        desc = w.drop_duplicates("function").set_index("function")["description"].replace("", np.nan)
        var = pd.DataFrame({"description": desc.reindex(fvalues.index)}, index=fvalues.index)
        values = fvalues
        if (values.to_numpy() <= 0).all():
            raise EmptyLayer(f"{annotation}: no {function} assignment with reads")
    info = None
    if stats:
        st = _read_table(stats, dtype={"sample": str}).set_index("sample")
        last = st.columns[-1]                    # named after the feature set: reads assigned to ORFs (ST-024 M3)
        cols = {c: c for c in ["n_post_trimming", "n_non_contaminated", "idxs_n_mapped"] if c in st.columns}
        info = st[list(cols)].assign(reads_assigned=st[last]).reindex(values.columns)
        if "n_post_trimming" in info:
            share = (info["reads_assigned"] / info["n_post_trimming"]).dropna()
            if len(share):
                notes.append(f"Reads assigned to ORFs: {share.median():.0%} of trimmed reads per sample (median; "
                             f"range {share.min():.0%}–{share.max():.0%}).")
    return Imported(values, var, "estimated_counts" if function else "counts", notes, info)


def _mztab_sections(path: str) -> tuple[dict, list[str], list[list[str]]]:
    mtd, header, rows = {}, [], []
    with _open_text(path) as fh:
        for ln in fh:
            parts = ln.rstrip("\n").split("\t")
            if parts[0] == "MTD" and len(parts) >= 3:
                mtd[parts[1]] = parts[2]
            elif parts[0] == "PRH":
                header = parts[1:]
            elif parts[0] == "PRT":
                rows.append(parts[1:])
    return mtd, header, rows


def read_mztab(table: str, design: str | None = None, keep_samples=None, **_) -> Imported:
    """Protein abundances from the PRT section of an mzTab 1.0 file (nf-core/quantms proteomicsLFQ:
    `proteomicslfq/*_openms.mzTab`). One column per assay (`protein_abundance_assay[i]`); assays are named by the
    experimental design's `Sample` (OpenMS design: Spectra_Filepath → Sample) when `design` is given, else
    `assay_<i>`. Rows `protein_details` (no abundances) and decoys are dropped; 0 and null = not quantified (missing)."""
    mtd, header, rows = _mztab_sections(table)
    if not header or not rows:
        raise ValueError(f"{table}: no protein (PRH/PRT) section; not an mzTab protein table")
    df = pd.DataFrame([r + [""] * (len(header) - len(r)) for r in rows], columns=header)
    n0 = len(df)
    notes = []
    if "opt_global_result_type" in df.columns:
        df = df[df["opt_global_result_type"] != "protein_details"]
    decoy = [c for c in df.columns if "decoy" in c.lower()]
    if decoy:
        df = df[pd.to_numeric(df[decoy[0]], errors="coerce").fillna(0) != 1]
    df = df[~df["accession"].str.contains(r"(?:^|\|)(?:DECOY_|rev_)|_rev\b", regex=True)]
    acols = sorted([c for c in df.columns if re.fullmatch(r"protein_abundance_assay\[\d+\]", c)],
                   key=lambda c: int(re.search(r"\d+", c).group()))
    if not acols:
        raise ValueError(f"{table}: no protein_abundance_assay[i] columns")
    names = {}
    if design:                                   # OpenMS experimental design: file table, blank line, sample table
        with _open_text(design) as fh:
            block = fh.read().split("\n\n")[0]
        d = pd.read_csv(io.StringIO(block), sep="\t", dtype=str)
        f2s = dict(zip(d["Spectra_Filepath"].map(lambda x: os.path.basename(str(x))), d["Sample"]))
        loc = {k.split("-")[0]: os.path.basename(v.replace("file://", "")) for k, v in mtd.items()
               if k.endswith("-location") and k.startswith("ms_run")}
        for c in acols:
            i = re.search(r"\d+", c).group()
            runs = [r.strip() for r in mtd.get(f"assay[{i}]-ms_run_ref", "").split(",") if r.strip()]
            smp = {f2s.get(loc.get(r)) for r in runs} - {None}
            if len(smp) == 1:
                names[c] = str(smp.pop())
    if len(names) < len(acols):
        if design:
            notes.append(f"{len(acols) - len(names)} assay(s) not found in the design: named assay_<i>.")
        names.update({c: "assay_" + re.search(r"\d+", c).group() for c in acols if c not in names})
    df = df.drop_duplicates("accession").set_index("accession")
    values = df[acols].replace({"null": np.nan, "": np.nan}).apply(pd.to_numeric, errors="coerce")
    values = values.where(values > 0)            # 0 = not quantified (missing, not absent)
    values.columns = [names[c] for c in acols]
    values = values[values.notna().any(axis=1)]
    if keep_samples is not None:
        values = values[[c for c in values.columns if c in keep_samples]]
    if values.empty:
        raise EmptyLayer(f"{table}: no quantified proteins")
    ann = [c for c in ["description", "ambiguity_members", "opt_global_nr_found_peptides"] if c in df.columns]
    var = df.loc[values.index, ann].rename(columns={"opt_global_nr_found_peptides": "n_peptides"})
    notes.append(f"mzTab: {len(values)} quantified proteins kept of {n0} PRT rows (protein_details rows and decoys "
                 "removed); 0/null = not quantified (missing).")
    return Imported(values, var, "intensity", notes)


def _median_polish(m: np.ndarray, n_iter: int = 10) -> np.ndarray:
    """Tukey median polish of a features × columns log2 matrix (NaN = missing); returns overall + column effects,
    the protein's summary per column (MSstats' default 'TMP' summary). Columns without any value stay NaN."""
    m = m.copy()
    overall, col = 0.0, np.zeros(m.shape[1])
    for _ in range(n_iter):
        r = np.nanmedian(m, axis=1)
        r = np.where(np.isnan(r), 0, r)
        m -= r[:, None]
        c = np.nanmedian(m, axis=0)
        c = np.where(np.isnan(c), 0, c)
        m -= c[None, :]
        col += c
        d = np.nanmedian(col)
        col -= d
        overall += d
    out = overall + col
    out[np.all(np.isnan(m), axis=0)] = np.nan
    return out


def read_msstats(table: str, keep_samples=None, min_features: int = 1, **_) -> Imported:
    """The MSstats input table of nf-core/quantms (`out_msstats.csv`; LFQ and DIA: ProteinName, PeptideSequence,
    PrecursorCharge, …, Run, BioReplicate, Intensity; TMT: …, Run, Channel, Mixture, BioReplicate, Intensity).
    Per protein, log2 feature intensities (peptide × charge [× fragment]) are summarised per run (or per mixture ×
    channel for TMT) by Tukey median polish, as MSstats does by default; fractions of one TMT mixture are polished
    together. Runs or channels of the same BioReplicate are averaged on the log2 scale. Samples = BioReplicate.
    Not done here (see caveats): MSstats' between-run normalisation, imputation of censored values and, for TMT,
    normalisation across mixtures with reference channels."""
    df = pd.read_csv(table, sep=_sep_for(table), low_memory=False)
    need = {"ProteinName", "PeptideSequence", "BioReplicate", "Intensity"}
    if need - set(df.columns):
        raise ValueError(f"{table}: not an MSstats table (missing {', '.join(sorted(need - set(df.columns)))})")
    tmt = "Channel" in df.columns
    notes = []
    df = df[~df["ProteinName"].astype(str).str.contains(r"(?:^|;|\|)(?:DECOY_|rev_)", regex=True)]
    df["Intensity"] = pd.to_numeric(df["Intensity"], errors="coerce")
    df = df[df["Intensity"] > 0]
    df["BioReplicate"] = df["BioReplicate"].astype(str)
    if keep_samples is not None:
        df = df[df["BioReplicate"].isin(set(keep_samples))]
    if df.empty:
        raise EmptyLayer(f"{table}: no quantified features")
    charge = "PrecursorCharge" if "PrecursorCharge" in df.columns else "Charge" if "Charge" in df.columns else None
    fcols = ["PeptideSequence"] + ([charge] if charge else []) + [c for c in ("FragmentIon", "ProductCharge")
                                                                    if c in df.columns]
    df["_feature"] = df[fcols].fillna("").astype(str).agg("|".join, axis=1)
    if tmt:
        mix = "Mixture" if "Mixture" in df.columns else "Run"
        tech = ["TechRepMixture"] if "TechRepMixture" in df.columns else []
        df["_col"] = df[[mix] + tech + ["Channel"]].fillna("").astype(str).agg("|".join, axis=1)
        df["_block"] = df[[mix] + tech].fillna("").astype(str).agg("|".join, axis=1)
        # fractions: one feature measured in several runs of a mixture → keep its largest intensity per channel
        df = df.groupby(["ProteinName", "_block", "_col", "_feature", "BioReplicate"], as_index=False)["Intensity"].max()
    else:
        df["_col"] = df["Run"].astype(str) if "Run" in df.columns else df["BioReplicate"]
        df["_block"] = "all"
        df = df.groupby(["ProteinName", "_block", "_col", "_feature", "BioReplicate"], as_index=False)["Intensity"].sum()
    df["log2"] = np.log2(df["Intensity"])
    col2rep = df.drop_duplicates("_col").set_index("_col")["BioReplicate"]
    rows, n_feat = {}, {}
    for (prot, _blk), g in df.groupby(["ProteinName", "_block"], sort=False):
        w = g.pivot_table(index="_feature", columns="_col", values="log2", aggfunc="max")
        if len(w) < min_features:
            continue
        est = _median_polish(w.to_numpy(dtype=float))
        rows.setdefault(prot, {}).update(dict(zip(w.columns, est)))
        n_feat[prot] = max(n_feat.get(prot, 0), len(w))
    if not rows:
        raise EmptyLayer(f"{table}: no protein with ≥ {min_features} feature(s)")
    per_col = pd.DataFrame(rows).T                       # proteins × runs/channels (log2)
    log2 = per_col.T.groupby(col2rep.reindex(per_col.columns).to_numpy()).mean().T
    values = np.power(2.0, log2)
    values = values[values.notna().any(axis=1)]
    var = pd.DataFrame({"n_features": pd.Series(n_feat)}).reindex(values.index)
    var["n_proteins_in_group"] = [len(str(p).split(";")) for p in values.index]
    n_cols = per_col.shape[1]
    notes.append(f"MSstats {'TMT' if tmt else 'LFQ/DIA'} table: {len(values)} proteins, {values.shape[1]} samples "
                 f"(BioReplicate) from {n_cols} {'mixture × channel columns' if tmt else 'runs'}; per protein, log2 "
                 "feature intensities summarised by Tukey median polish (MSstats' default). No between-run "
                 "normalisation or imputation here; missing = not quantified.")
    if tmt and df["_block"].nunique() > 1:
        notes.append(f"TMT: {df['_block'].nunique()} mixtures; samples in different mixtures are compared without "
                     "reference-channel normalisation (MSstatsTMT does this). Prefer comparisons within a mixture, or "
                     "use the msstats/out_msstats.mzTab result if MSstats was run.")
    if (var["n_proteins_in_group"] > 1).any():
        notes.append(f"{int((var['n_proteins_in_group'] > 1).sum())} protein groups (IDs joined by ';'): their "
                     "peptides do not tell the member proteins apart.")
    return Imported(values, var, "intensity", notes)


def read_diann_matrix(table: str, design: str | None = None, keep_samples=None, **_) -> Imported:
    """DIA-NN protein-group matrix (`*.pg_matrix.tsv`: Protein.Group, Protein.Ids, Protein.Names, Genes,
    First.Protein.Description, then one column per run, named by its file path). DIA-NN's MaxLFQ quantities are
    normalised across runs by DIA-NN. Runs are named by the file stem, or by `Sample` via an OpenMS design /
    SDRF (`comment[data file]` → `source name`)."""
    df = pd.read_csv(table, sep="\t", low_memory=False)
    if "Protein.Group" not in df.columns:
        raise ValueError(f"{table}: no Protein.Group column; not a DIA-NN pg_matrix")
    ann_cols = [c for c in ("Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description",
                            "N.Sequences", "N.Proteotypic.Sequences") if c in df.columns]
    runs = [c for c in df.columns if c not in ann_cols]
    df = df[~df["Protein.Group"].astype(str).str.contains(r"(?:^|;)(?:DECOY_|rev_)", regex=True)]
    df = df.drop_duplicates("Protein.Group").set_index("Protein.Group")

    def stem(x: str) -> str:
        b = os.path.basename(str(x).replace("\\", "/"))
        return re.sub(r"\.(raw|mzml|d|wiff|dia)(\.gz)?$", "", b, flags=re.I)
    names = {r: stem(r) for r in runs}
    notes = []
    if design:
        d = pd.read_csv(design, sep="\t", dtype=str)
        low = {c.lower(): c for c in d.columns}
        f, smp = (low.get("comment[data file]"), low.get("source name")) if "comment[data file]" in low else \
                 (low.get("spectra_filepath"), low.get("sample"))
        if f and smp:
            f2s = {stem(a): str(b) for a, b in zip(d[f], d[smp])}
            names = {r: f2s.get(stem(r), stem(r)) for r in runs}
            notes.append(f"runs named by the design: {sum(stem(r) in f2s for r in runs)} of {len(runs)} found")
    values = df[runs].apply(pd.to_numeric, errors="coerce")
    values = values.where(values > 0)
    values.columns = [names[r] for r in runs]
    if values.columns.duplicated().any():           # several runs of one sample: mean on the log2 scale
        values = np.power(2.0, np.log2(values).T.groupby(level=0).mean().T)
        notes.append("several runs per sample averaged on the log2 scale")
    if keep_samples is not None:
        values = values[[c for c in values.columns if c in keep_samples]]
    values = values[values.notna().any(axis=1)]
    if values.empty:
        raise EmptyLayer(f"{table}: no quantified protein groups")
    var = df.loc[values.index, [c for c in ann_cols if c != "Protein.Group"]]
    notes.append(f"DIA-NN pg_matrix: {len(values)} protein groups × {values.shape[1]} samples (DIA-NN MaxLFQ, "
                 "normalised by DIA-NN); missing = not quantified.")
    return Imported(values, var, "intensity", notes)


READERS = {
    "feature_table": read_feature_table,
    "otu_table": read_feature_table,
    "ko_table": read_feature_table,
    "gene_table": read_feature_table,
    "metabolite_table": read_feature_table,
    "emu": read_emu,
    "melon": read_melon,
    "metatdenovo": read_metatdenovo,
    "mztab": read_mztab,
    "msstats": read_msstats,
    "diann": read_diann_matrix,
    "ont16s": read_emu,
    "bracken": read_bracken,
    "metaphlan": read_metaphlan,
    "coverm": read_coverm,
    "mag_depths": read_mag_depths,
    "taxpasta": read_taxpasta,
    "featurecounts": read_featurecounts,
    "salmon": read_salmon,
    "maxquant": read_maxquant,
    "fragpipe": read_fragpipe,
    "humann": read_humann,
}


def read_layer(fmt: str, **kwargs) -> Imported:
    if fmt not in READERS:
        raise ValueError(f"unknown format '{fmt}'. Known: {sorted(READERS)}")
    return READERS[fmt](**kwargs)
