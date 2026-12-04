"""Logic behind the web app's new-project wizard (no Streamlit here, so it can be tested).

The wizard collects a sample table, layers and settings, writes an ordinary `omiweave.yaml`
into a project folder and runs the same pipeline as `omiweave run`. Everything it writes can
be re-run from the command line.
"""
from __future__ import annotations

import os
import re

import pandas as pd
import yaml

from .catalog import DATA_TYPES
from .config import config_from_dict, validate_config


def read_table_preview(path: str, nrows: int | None = None) -> pd.DataFrame:
    sep = "," if re.search(r"\.csv(\.gz)?$", path) else "\t"
    return pd.read_csv(path, sep=sep, nrows=nrows, low_memory=False)


def guess_id_column(df: pd.DataFrame) -> str:
    for c in df.columns:
        if re.fullmatch(r"(?i)#?\s*(sample[_ ]?id|sample|samples|id|sample[_ ]?name)", str(c)):
            return c
    for c in df.columns:
        if df[c].astype(str).is_unique:
            return c
    return df.columns[0]


def column_roles(df: pd.DataFrame, id_col: str) -> dict:
    """Split the columns of a sample table into
    - categorical: every non-numeric column with 2 to n-1 values (offered as groups);
    - groups: the ones to preselect: few values (2-10, at most n/2) and not a block (ST-014 G4: never
      preselect participant- or barcode-like columns);
    - numeric: measured variables;
    - blocks: candidates for repeated samples (subject, site, core, plot): at least 5 values and at least
      half of the samples sharing their value with another sample; singletons are allowed (ST-014 G1),
      sorted by number of values (the most specific unit first)."""
    cats, nums, blocks, groups = [], [], [], []
    n = len(df)
    for c in df.columns:
        if c == id_col:
            continue
        s = df[c].dropna()
        k = s.nunique()
        if pd.api.types.is_numeric_dtype(s) and k > 2:
            nums.append(c)
        elif 2 <= k < n:
            cats.append(c)
            vc = s.value_counts()
            if k >= 5 and vc[vc >= 2].sum() >= 0.5 * len(s):
                blocks.append(c)
    blocks.sort(key=lambda c: -df[c].nunique())
    for c in cats:
        vc = df[c].value_counts()
        # ST-015 N1: at least two categories with two or more samples each (not 70/1/1)
        if c not in blocks and 2 <= len(vc) <= min(10, n / 2) and (vc >= 2).sum() >= 2:
            groups.append(c)
    return {"categorical": cats, "numeric": nums, "blocks": blocks, "groups": groups}


ASSAY_OMIC = {"metatranscriptome": "RNA", "transcriptome": "RNA", "metaproteome": "protein", "proteome": "protein",
              "metabolome": "metabolite"}


def _rel(path, base: str):
    if isinstance(path, (list, tuple)):
        return [_rel(p, base) for p in path]
    path = os.path.abspath(os.path.expanduser(str(path)))
    try:
        r = os.path.relpath(path, base)
    except ValueError:
        return path
    return path if r.startswith("..") else r


def layer_entry(dtype: str, files: dict, choices: dict | None = None, options: dict | None = None) -> dict:
    """YAML mapping for one layer: reader, preset descriptors, the user's choices, files."""
    dt = DATA_TYPES[dtype]
    spec = {"format": dt.format}
    spec.update({k: v for k, v in files.items() if v})
    spec.update(dt.defaults)
    spec.update({k: v for k, v in (choices or {}).items() if v not in (None, "")})
    spec.update({k: v for k, v in (options or {}).items() if v not in (None, "")})
    if spec.get("assay") in ASSAY_OMIC and "omic" not in (choices or {}):
        spec["omic"] = ASSAY_OMIC[spec["assay"]]        # ST-014 G5: a metatranscriptome is RNA
    if spec.get("assay") in {"metaproteome", "proteome", "metabolome"} and "platform" not in (choices or {}):
        spec.update(platform="MS", read_type="none")
        spec.pop("marker", None)
    return spec


def make_config(project: str, samples: str, id_col: str | None, groups: list[str], environment: list[str],
                layers: dict[str, dict], analysis: dict | None = None, base: str | None = None) -> dict:
    """Configuration mapping as written to omiweave.yaml. Paths inside `base` become relative."""
    base = os.path.abspath(base) if base else None
    rel = (lambda p: _rel(p, base)) if base else (lambda p: p)
    sample_spec = {"table": rel(samples)}
    if id_col:
        sample_spec["id"] = id_col
    lay = {}
    for name, spec in layers.items():
        spec = dict(spec)
        for k in ["table", "taxonomy", "tree", "sample_map", "feature_annotation", "checkm2", "gtdbtk",
                  "genome_functions", "feature_map", "busco", "stats", "design"]:
            if spec.get(k):
                spec[k] = rel(spec[k])
        lay[name] = spec
    cfg = {"project": project, "samples": sample_spec, "groups": list(groups), "environment": list(environment),
           "layers": lay}
    a = {k: v for k, v in (analysis or {}).items() if v not in (None, "", [])}
    if a:
        cfg["analysis"] = a
    return cfg


def to_yaml(cfg: dict) -> str:
    head = "# OmiWeave project, written by the web app. Re-run with: omiweave run omiweave.yaml -o results\n"
    return head + yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True, default_flow_style=False)


def save_config(cfg: dict, folder: str) -> str:
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "omiweave.yaml")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(to_yaml(cfg))
    return path


def check(cfg: dict, base: str) -> tuple[list[str], list[str]]:
    """Errors and warnings of a configuration mapping (paths resolved from `base`)."""
    return validate_config(config_from_dict(cfg, base))


def check_layer(name: str, spec: dict, samples: str, id_col: str | None, base: str) -> dict:
    """Read one layer exactly as the project build would and report how its samples match the
    sample table. Returns n_features, n_samples, matched, unmatched (IDs in the file that are not
    in the sample table), kind, log and error."""
    from .io.readers import read_layer
    from .model import build_project
    cfg = config_from_dict(make_config("check", samples, id_col, [], [], {name: spec}), base)
    errors, _ = validate_config(cfg)
    if errors:
        return {"error": "; ".join(errors)}
    lay = cfg.layers[0]
    try:
        kw = {"table": lay.table, "taxonomy": lay.taxonomy, "checkm2": lay.checkm2, "gtdbtk": lay.gtdbtk}
        kw.update(lay.options)
        raw = read_layer(lay.format, **kw)
        m = build_project(cfg)
    except Exception as exc:  # noqa: BLE001  shown to the user as is
        return {"error": f"{type(exc).__name__}: {exc}"}
    mods = [k for k in m.mod]
    main = m.mod[name]
    matched = list(main.obs_names)
    cols = [str(c) for c in raw.values.columns]
    from .model import _names_in_file
    st_df = read_table_preview(samples)
    idc = id_col or ("sample_id" if "sample_id" in st_df.columns else st_df.columns[0])
    known = _names_in_file(pd.Index(st_df[idc].astype(str)), lay)
    unmatched = [c for c in cols if c not in known]
    empty = [c for c in cols if c in known and c not in set(matched)] if not lay.sample_map else []
    return {"n_features": int(main.n_vars), "n_samples": len(matched), "n_columns": len(cols),
            "unmatched": unmatched, "empty": empty, "kind": main.uns.get("omiweave", {}).get("kind") if hasattr(main, "uns") else None,
            "layers": mods, "log": list(m.uns["omiweave"]["build_log"]), "error": None}


def run_project(config_path: str, outdir: str, progress=None, offline: bool = True) -> list[dict]:
    """Build, analyse and report, as `omiweave run`. Returns the results index."""
    from .config import load_config
    from .model import build_project, save_project
    from .pipeline import run_all
    from .report import build_report
    os.makedirs(outdir, exist_ok=True)
    if progress:
        progress(0, 1, "reading the layers")
    m = build_project(load_config(config_path))
    save_project(m, os.path.join(outdir, "project.h5mu"))
    idx = run_all(m, outdir, progress=progress)
    if progress:
        progress(1, 1, "writing the report")
    build_report(m, outdir, offline=offline)
    return idx
