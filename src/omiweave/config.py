"""Project configuration (YAML) loading and validation.

A project = one sample table + any number of omics layers + optional isolate
table + analysis settings. Paths are resolved relative to the YAML file.
See examples/ and docs/configuration.md.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field

import yaml

from .io.readers import KINDS, READERS

OMICS = {"DNA", "RNA", "protein", "metabolite"}
ASSAYS = {"amplicon", "metagenome", "mag", "metatranscriptome", "transcriptome",
          "metaproteome", "proteome", "metabolome", "other"}
FEATURE_TYPES = {"taxon", "function", "gene", "protein", "genome", "metabolite"}
PLATFORMS = {"ONT", "Illumina", "PacBio", "hybrid", "MS", "other"}
READ_TYPES = {"long", "short", "hybrid", "none"}

DEFAULT_ANALYSIS = {
    "rank": "genus",
    "min_prevalence": 0.1,
    "min_abundance": 0.0,
    "top_n": 15,
    "beta_metrics": ["braycurtis", "jaccard", "aitchison"],
    "permutations": 999,
    "core_prevalence": 0.8,
    "core_abundance": 0.001,
    "lefse_lda": 2.0,
    "alpha": 0.05,
    "network_top_features": 50,
    "network_min_abs_r": 0.6,
    "mofa_factors": 5,
    "seed": 42,
}

PATH_KEYS = {"table", "taxonomy", "tree", "sample_map", "feature_annotation", "checkm2", "gtdbtk", "dram",
             "genome_functions", "feature_map", "busco", "stats", "design", "annotation", "protein_taxonomy"}
# Values that may be a list of files (or glob patterns): per-sample outputs, GTDB-Tk bac120 + ar53, ...
LIST_KEYS = {"table", "checkm2", "gtdbtk"}


@dataclass
class LayerConfig:
    name: str
    format: str
    table: str
    omic: str = "DNA"
    assay: str = "other"
    feature_type: str = "taxon"
    platform: str = "other"
    read_type: str = "none"
    taxonomy: str | None = None
    tree: str | None = None
    sample_map: str | None = None
    feature_annotation: str | None = None
    aggregate_by: str | None = None
    checkm2: str | list | None = None
    gtdbtk: str | list | None = None
    dram: str | None = None                  # genome x function annotation (DRAM annotations or KO x genome matrix)
    genome_functions: str | None = None      # preferred name for `dram`
    feature_map: str | None = None           # two columns: feature ID in the table -> ID to use (e.g. MAG crosswalk)
    kind: str | None = None                  # override the reader's value kind (one of io.readers.KINDS)
    marker: str | None = None                # 16S, 18S, ITS, shotgun, ... (gates method_comparison, D-016)
    target: str | None = None                # Bacteria, Archaea, Fungi, Prokaryotes, ...
    exclude_taxa: list | None = None         # remove features assigned to these names at any rank (Chloroplast, Mitochondria)
    protein_taxonomy: str | None = None      # protein-db's protein_taxonomy.tsv: proteins → MAG → GTDB lineage (D-051)
    options: dict = field(default_factory=dict)


@dataclass
class ProjectConfig:
    project: str
    samples: str
    base_dir: str
    layers: list[LayerConfig]
    groups: list[str] = field(default_factory=list)
    environment: list[str] | None = None
    isolates: str | None = None
    analysis: dict = field(default_factory=dict)
    samples_options: dict = field(default_factory=dict)   # id, where, join (see _sample_spec)


def _abs(base: str, p):
    if p is None:
        return None
    if isinstance(p, (list, tuple)):
        return [_abs(base, x) for x in p]
    p = os.path.expanduser(str(p))
    return p if os.path.isabs(p) else os.path.normpath(os.path.join(base, p))


def _sample_spec(base: str, raw) -> tuple[str | None, dict]:
    """`samples:` is a path, or a mapping
        samples:
          table: metadata.csv
          id: "External ID"                   # ID column (default: sample_id or first column)
          where: {data_type: metagenomics}    # keep rows matching all conditions
          join:                               # add columns from tables keyed by a sample column
            - {table: site_chemistry.tsv, by: site}
    """
    if raw is None:
        return None, {}
    if isinstance(raw, dict):
        opts = {k: v for k, v in raw.items() if k != "table"}
        joins = []
        for j in opts.get("join") or []:
            j = {("on" if k is True else k): v for k, v in dict(j).items()}   # YAML 1.1 reads a bare `on:` key as True
            if "by" in j and "on" not in j:
                j["on"] = j.pop("by")
            joins.append(dict(j, table=_abs(base, j["table"])))
        opts["join"] = joins
        return _abs(base, raw.get("table")), opts
    return _abs(base, raw), {}


def load_config(path: str) -> ProjectConfig:
    with open(path, encoding="utf-8") as fh:
        raw = yaml.safe_load(fh) or {}
    return config_from_dict(raw, os.path.dirname(os.path.abspath(path)))


def config_from_dict(raw: dict, base: str) -> ProjectConfig:
    """Configuration from a mapping as read from YAML; relative paths are resolved from `base`."""
    raw = dict(raw)
    layers = []
    for name, spec in (raw.get("layers") or {}).items():
        spec = dict(spec)
        for k in PATH_KEYS:
            if k in spec:
                spec[k] = _abs(base, spec[k])
        if spec.get("genome_functions") is None and spec.get("dram") is not None:
            spec["genome_functions"] = spec["dram"]
        known = set(LayerConfig.__dataclass_fields__) - {"name"}
        opts = {k: v for k, v in spec.items() if k not in known}
        spec = {k: v for k, v in spec.items() if k in known}
        spec.setdefault("options", {}).update(opts)
        layers.append(LayerConfig(name=name, **spec))
    analysis = dict(DEFAULT_ANALYSIS)
    analysis.update(raw.get("analysis") or {})
    samples, sopts = _sample_spec(base, raw.get("samples"))
    from .model import safe_name   # environment/group names written with '/' match the stored columns
    return ProjectConfig(
        project=raw.get("project", "omiweave_project"),
        samples=samples,
        samples_options=sopts,
        base_dir=base,
        layers=layers,
        groups=[safe_name(g) for g in raw.get("groups") or []],
        environment=[safe_name(e) for e in raw["environment"]] if raw.get("environment") is not None else None,
        isolates=_abs(base, raw.get("isolates")),
        analysis=analysis,
    )


def validate_config(cfg: ProjectConfig) -> tuple[list[str], list[str]]:
    """Return (errors, warnings). Errors stop the build."""
    errors, warnings = [], []
    if not cfg.samples:
        errors.append("'samples' (sample table) is required")
    elif not os.path.exists(cfg.samples):
        errors.append(f"sample table not found: {cfg.samples}")
    if not cfg.layers:
        errors.append("at least one layer is required under 'layers'")
    names = [lay.name for lay in cfg.layers]
    if len(names) != len(set(names)):
        errors.append("layer names must be unique")
    for lay in cfg.layers:
        tag = f"layer '{lay.name}'"
        if lay.format not in READERS:
            errors.append(f"{tag}: unknown format '{lay.format}' (known: {', '.join(sorted(READERS))})")
        for k in PATH_KEYS:
            p = getattr(lay, k, None)
            for q in (p if isinstance(p, list) else [p]):
                if q and not (os.path.exists(q) or any(ch in q for ch in "*?[")):
                    errors.append(f"{tag}: {k} not found: {q}")
            if isinstance(p, list) and k not in LIST_KEYS:
                errors.append(f"{tag}: {k} must be a single file")
        if lay.kind is not None and lay.kind not in KINDS:
            errors.append(f"{tag}: kind '{lay.kind}' not in {sorted(KINDS)}")
        for attr, allowed in [("omic", OMICS), ("assay", ASSAYS), ("feature_type", FEATURE_TYPES),
                              ("platform", PLATFORMS), ("read_type", READ_TYPES)]:
            if getattr(lay, attr) not in allowed:
                errors.append(f"{tag}: {attr} '{getattr(lay, attr)}' not in {sorted(allowed)}")
        if lay.feature_type == "taxon" and lay.omic != "DNA" and lay.assay != "metatranscriptome":
            warnings.append(f"{tag}: taxon features with omic={lay.omic}; check this is intended")
        if lay.aggregate_by and not lay.feature_annotation and not lay.protein_taxonomy \
                and lay.format not in {"maxquant", "fragpipe"}:
            warnings.append(f"{tag}: aggregate_by set without feature_annotation; the column must exist in the table")
    for j in cfg.samples_options.get("join", []):
        if "on" not in j:
            errors.append(f"samples.join: 'on' (sample column to join by) missing for {j.get('table')}")
        if not os.path.exists(j["table"]):
            errors.append(f"samples.join table not found: {j['table']}")
    if cfg.isolates and not os.path.exists(cfg.isolates):
        errors.append(f"isolate table not found: {cfg.isolates}")
    return errors, warnings
