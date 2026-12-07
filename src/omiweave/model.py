"""The shared data model.

A project is a MuData object:
  * one AnnData per layer (samples x features), with layer descriptors in
    `.uns` (omic, assay, feature_type, platform, read_type, kind, ...),
    feature annotation (taxonomy ranks, KO, MAG quality) in `.var`;
  * the sample table (groups + environmental variables) in `mdata.obs`;
  * the isolate table and build log in `mdata.uns`.

Layers may cover different subsets of samples (e.g. metaT only for some depths);
every analysis works on the samples that the layers it uses have in common.
"""
from __future__ import annotations

import io
import json
import logging
import os
import re

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd

from .config import LayerConfig, ProjectConfig, validate_config
from .io.readers import Imported, _sep_for, genome_name, read_dram_genomes, read_layer
from .taxonomy import RANKS, taxonomy_table


log = logging.getLogger("omiweave")


def _join_key(values: pd.Series) -> pd.Series:
    """Join keys compared as text, ignoring surrounding spaces and dash variants
    ('0–5' en-dash in a geochemistry table matches '0-5' in the sample table)."""
    return values.astype(str).str.strip().str.replace("[\u2010-\u2015\u2212]", "-", regex=True)


def safe_name(name: object) -> str:
    """Column name storable in h5mu: '/' is not allowed in HDF5 keys (ST-005 N3); it is
    replaced by the look-alike division slash U+2215, so 'TOC (% w/w dw)' stays readable."""
    return str(name).replace("/", "\u2215")


def _rename_unsafe(df: pd.DataFrame, report: list[str], source: str) -> None:
    bad = [c for c in df.columns if "/" in str(c)]
    if bad:
        df.columns = [safe_name(c) for c in df.columns]
        report.append(f"sample table ({source}): '/' in {len(bad)} column name(s) replaced by '\u2215' (not allowed in h5mu): "
                      + "; ".join(safe_name(c) for c in bad[:5]))


def _read_sample_table(path: str, id: str | None = None, where: dict | None = None,
                       join: list[dict] | None = None, report: list[str] | None = None) -> pd.DataFrame:
    """Sample table, optionally filtered (`where`), de-duplicated by ID and joined with
    tables of values measured per group of samples (e.g. geochemistry per depth slice)."""
    report = report if report is not None else []
    df = pd.read_csv(path, sep=_sep_for(path), low_memory=False)
    for col, val in (where or {}).items():
        if col not in df.columns:
            raise ValueError(f"samples.where: column '{col}' not in {path}")
        vals = [str(v) for v in (val if isinstance(val, list) else [val])]
        df = df[df[col].astype(str).isin(vals)]
    idcol = id or ("sample_id" if "sample_id" in df.columns else df.columns[0])
    df[idcol] = df[idcol].astype(str)
    if df[idcol].duplicated().any():
        report.append(f"sample table: {int(df[idcol].duplicated().sum())} duplicated IDs in '{idcol}'; first row kept")
        df = df[~df[idcol].duplicated()]
    df = df.set_index(idcol)
    df.index.name = "sample_id"
    _rename_unsafe(df, report, os.path.basename(path))
    for j in join or []:
        t = pd.read_csv(j["table"], sep=_sep_for(j["table"]))
        on = j["on"]
        key = j.get("key", on if on in t.columns else t.columns[0])
        t[key] = _join_key(t[key])
        t = t.drop_duplicates(key).set_index(key)
        _rename_unsafe(t, report, os.path.basename(j["table"]))
        t = t[[c for c in t.columns if c not in df.columns]]
        df = df.assign(__key=_join_key(df[on])).join(t, on="__key").drop(columns="__key")
        unmatched = int(df[on].notna().sum() - df[t.columns].notna().any(axis=1).sum()) if len(t.columns) else 0
        report.append(f"sample table: joined {len(t.columns)} column(s) from {os.path.basename(j['table'])} by '{on}'"
                      + (f"; {unmatched} sample(s) without a match" if unmatched else ""))
    return df


def _strip_suffix(name: str, suffixes) -> str:
    """Remove the first matching suffix; an item 're:<pattern>' is a regular expression
    anchored at the end (e.g. 're:_db1\\..*' for '2611_db1.kraken2.kraken2.report')."""
    import re
    for suf in suffixes or []:
        if not suf:
            continue
        if str(suf).startswith("re:"):
            new = re.sub(str(suf)[3:] + "$", "", str(name))
            if new != str(name):
                return new
        elif str(name).endswith(suf):
            return str(name)[: -len(suf)]
    return str(name)


def _apply_sample_map(values: pd.DataFrame, lay: LayerConfig, report: list[str]) -> pd.DataFrame:
    suffixes = lay.options.get("sample_suffix")
    if suffixes:
        suffixes = [suffixes] if isinstance(suffixes, str) else list(suffixes)
        new = [_strip_suffix(c, suffixes) for c in values.columns]
        n = sum(a != b for a, b in zip(values.columns, new))
        values = values.set_axis(new, axis=1)
        report.append(f"{lay.name}: removed the suffix {', '.join(map(repr, suffixes))} from {n} sample name(s)")
    rename = lay.options.get("sample_rename")
    if rename:                       # {name in file: sample ID}, e.g. read file -> sample (written by scan)
        n = sum(c in rename for c in values.columns)
        values = values.rename(columns={k: str(v) for k, v in rename.items()})
        report.append(f"{lay.name}: renamed {n} sample name(s) via sample_rename")
    if lay.sample_map:
        m = pd.read_csv(lay.sample_map, sep=None, engine="python", dtype=str)
        mapping = dict(zip(m.iloc[:, 0], m.iloc[:, 1]))
        values = values.rename(columns=mapping)
        report.append(f"{lay.name}: renamed {sum(c in mapping for c in mapping)} sample IDs via sample_map")
    if values.columns.duplicated().any():
        # several runs/chunks for one sample (e.g. ONT + Illumina of the same sample in one table
        # must instead be separate layers; chunks of one run are summed here)
        values = values.T.groupby(level=0).sum(min_count=1).T
        report.append(f"{lay.name}: summed duplicated sample columns")
    return values


def _names_in_file(sample_ids: pd.Index, lay: LayerConfig) -> set[str]:
    """Sample names as they appear in the layer's file for the samples of the sample table
    (the IDs themselves plus sample_map names that map to them)."""
    keep = set(map(str, sample_ids))
    suffixes = lay.options.get("sample_suffix")
    if suffixes:
        suf = [suffixes] if isinstance(suffixes, str) else list(suffixes)
        if any(str(s).startswith("re:") for s in suf):
            return None                                     # cannot list the names: read every sample column
        keep |= {k + s for k in list(keep) for s in suf}
    if lay.options.get("sample_rename"):
        return None                                         # names in the file are not derived from the IDs
    if lay.sample_map:
        m = pd.read_csv(lay.sample_map, sep=None, engine="python", dtype=str)
        keep |= {a for a, b in zip(m.iloc[:, 0], m.iloc[:, 1]) if b in keep}
    return keep


def _exclude_taxa(imp: Imported, names: list[str], report: list[str], lay: str) -> Imported:
    """Remove features assigned to any of `names` at any rank (e.g. Chloroplast, Mitochondria)."""
    want = {str(n).lower() for n in names}
    ranks = [r for r in RANKS if r in imp.var.columns]
    if not ranks:
        report.append(f"{lay}: exclude_taxa ignored (layer has no taxonomy)")
        return imp
    hit = imp.var[ranks].apply(lambda col: col.astype(str).str.lower().isin(want)).any(axis=1)
    hit = hit.reindex(imp.values.index).fillna(False).astype(bool)
    share = (imp.values[hit].sum() / imp.values.sum().replace(0, np.nan)).mean()
    report.append(f"{lay}: excluded {int(hit.sum())} features assigned to {', '.join(names)} "
                  f"(mean {share:.1%} of each sample)")
    return Imported(imp.values[~hit], imp.var.loc[~hit.reindex(imp.var.index).fillna(False).astype(bool)], imp.kind,
                    imp.notes, imp.sample_info)


def _link_protein_taxonomy(imp: Imported, path: str, report: list[str], lay: str) -> Imported:
    """Proteins (or protein groups 'A;B') → MAG(s) and GTDB lineage from protein-db's protein_taxonomy.tsv (D-051).
    A group takes the LCA of its members' lineages; `mag` is set only when all members come from one MAG (else
    'several MAGs'). Proteins not from the MAG data (shared proteomes, contaminants) or on unbinned contigs stay
    unassigned. With aggregate_by: mag or a rank, intensities are summed per MAG / taxon."""
    from .protdb import lca
    t = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).set_index("accession")
    rows, n_hit = {}, 0
    for feat in imp.values.index.astype(str):
        members = [m for m in re.split(r"[;,]", feat) if m]
        known = [m for m in members if m in t.index]
        n_hit += bool(known)
        lineages, mags = [], set()
        for m in known:
            mags.update(x for x in t.at[m, "mag"].split(";") if x)
            if t.at[m, "domain"]:
                lineages.append(";".join(f"{r[0]}__{t.at[m, r]}" for r in RANKS if t.at[m, r]))
        tax = lca(lineages) if lineages and len(lineages) == len(known) else {r: None for r in RANKS}
        mag = (next(iter(mags)) if len(mags) == 1 else "several MAGs" if mags else None)
        rows[feat] = {"mag": mag, **tax}
    link = pd.DataFrame.from_dict(rows, orient="index")
    var = imp.var.copy()
    var.index = var.index.astype(str)
    var = var.drop(columns=[c for c in link.columns if c in var.columns]).join(link, how="left")
    share = imp.values.loc[link["domain"].notna().to_numpy()].sum().sum() / np.nansum(imp.values.to_numpy())
    report.append(f"{lay}: {n_hit} of {len(link)} proteins found in the protein-db map; "
                  f"{int(link['domain'].notna().sum())} with a MAG lineage ({share:.1%} of the summed intensity); "
                  f"{int((link['mag'] == 'several MAGs').sum())} groups span several MAGs (lineage = their LCA)")
    imp.var = var
    return imp


def _aggregate(imp: Imported, column: str, report: list[str], lay: str) -> Imported:
    if column not in imp.var.columns:
        raise ValueError(f"layer '{lay}': aggregate_by column '{column}' not in feature annotation")
    key = imp.var[column].astype(str).str.split(r"[,;]").str[0].str.strip()
    key = key.where(imp.var[column].notna() & (key != "") & (key != "nan"))
    n_drop = int(key.isna().sum())
    vals = imp.values.loc[key.notna()]
    agg = vals.groupby(key[key.notna()]).sum(min_count=1)
    report.append(f"{lay}: aggregated {len(vals)} features to {len(agg)} '{column}' groups; "
                  f"{n_drop} features without '{column}' dropped")
    var = pd.DataFrame(index=agg.index)
    var.index.name = None
    return Imported(agg, var, imp.kind, imp.notes)


def _to_anndata(imp: Imported, lay: LayerConfig, samples: pd.Index, report: list[str]) -> ad.AnnData:
    values = _apply_sample_map(imp.values, lay, report)
    unknown = [s for s in values.columns if s not in samples]
    if unknown:
        report.append(f"{lay.name}: {len(unknown)} sample(s) not in sample table, dropped: {unknown[:10]}")
    values = values[[s for s in values.columns if s in samples]]
    if values.shape[1] == 0:
        raise ValueError(f"layer '{lay.name}': no sample IDs match the sample table")
    # a sample with no non-zero value was not measured in this layer (ST-002: a proteome
    # sample whose spectra were all UNGROUPED); keeping it creates artefacts downstream
    empty = [c for c in values.columns if not (values[c].fillna(0) != 0).any()]
    if empty:
        values = values.drop(columns=empty)
        report.append(f"{lay.name}: {len(empty)} sample(s) with no non-zero value treated as not measured: {empty[:10]}")
        if values.shape[1] == 0:
            from .io.readers import EmptyLayer
            raise EmptyLayer(f"layer '{lay.name}': all samples are empty")
    values = values.loc[values.fillna(0).abs().sum(axis=1) > 0]
    var = imp.var.reindex(values.index)
    var = var.astype({c: str for c in var.columns if var[c].dtype == object}).replace("nan", np.nan)
    var.index = pd.Index(values.index.astype(str), name=None)
    obs = pd.DataFrame(index=pd.Index(values.columns.astype(str), name=None))
    if imp.sample_info is not None:
        info = imp.sample_info.copy()
        if lay.sample_map:
            m = pd.read_csv(lay.sample_map, sep=None, engine="python", dtype=str)
            info.index = [dict(zip(m.iloc[:, 0], m.iloc[:, 1])).get(i, i) for i in info.index.astype(str)]
        obs = obs.join(info[~info.index.duplicated()])
        if "mapped_fraction" in obs.columns and obs["mapped_fraction"].notna().any():
            imp.notes.append("Mapped fraction per sample (reads assigned to these genomes): "
                             + ", ".join(f"{k} {v:.1%}" for k, v in obs["mapped_fraction"].dropna().items()))
    a = ad.AnnData(X=values.T.to_numpy(dtype=float), obs=obs, var=var)
    a.uns["omiweave"] = {
        "omic": lay.omic, "assay": lay.assay, "feature_type": lay.feature_type,
        "platform": lay.platform, "read_type": lay.read_type, "kind": imp.kind,
        "marker": lay.marker or "", "target": lay.target or "",
        "format": lay.format, "source": ", ".join(os.path.basename(t) for t in (lay.table if isinstance(lay.table, list) else [lay.table])),
        "notes": list(imp.notes),
    }
    if lay.tree:
        with open(lay.tree, encoding="utf-8") as fh:
            a.uns["tree_newick"] = fh.read().strip()
    return a


def _read_feature_map(path: str) -> dict[str, str]:
    m = pd.read_csv(path, sep=None, engine="python", dtype=str)
    return dict(zip(m.iloc[:, 0].str.strip(), m.iloc[:, 1].str.strip()))


def _mag_function_layer(mags: ad.AnnData, path: str, name: str, report: list[str],
                        feature_map: dict[str, str] | None = None) -> ad.AnnData:
    """Community-weighted function profile: MAG relative abundance x KO presence per MAG."""
    ko = read_dram_genomes(path)
    if feature_map:
        ko.index = [feature_map.get(i, i) for i in ko.index]
    ab = pd.DataFrame(mags.X, index=mags.obs_names, columns=mags.var_names)
    shared = [g for g in ab.columns if g in ko.index]
    if not shared:
        raise ValueError(f"no MAG names shared between abundance table and genome functions ({path})")
    missing = [g for g in ab.columns if g not in ko.index]
    rel = ab[shared].div(ab[shared].sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    prof = rel @ (ko.loc[shared] > 0).astype(float)
    prof = prof.loc[:, prof.sum() > 0]
    report.append(f"{name}: community-weighted KO profile from {len(shared)} MAGs x {prof.shape[1]} KOs"
                  + (f"; {len(missing)} MAG(s) without functions: {missing[:5]}" if missing else ""))
    a = ad.AnnData(X=prof.to_numpy(), obs=pd.DataFrame(index=prof.index), var=pd.DataFrame(index=prof.columns.astype(str)))
    a.uns["omiweave"] = {**mags.uns["omiweave"], "feature_type": "function", "kind": "relative",
                          "format": "derived:mag_x_functions", "source": os.path.basename(path),
                          "notes": ["Derived: sum over MAGs of relative abundance x KO presence."]}
    return a


def build_project(cfg: ProjectConfig) -> md.MuData:
    errors, warnings = validate_config(cfg)
    if errors:
        raise ValueError("configuration errors:\n  - " + "\n  - ".join(errors))
    report: list[str] = [f"warning: {w}" for w in warnings]
    so = cfg.samples_options
    samples = _read_sample_table(cfg.samples, so.get("id"), so.get("where"), so.get("join"), report)
    mods: dict[str, ad.AnnData] = {}
    for lay in cfg.layers:
        kwargs = {"table": lay.table, "taxonomy": lay.taxonomy, "checkm2": lay.checkm2, "gtdbtk": lay.gtdbtk,
                   "keep_samples": _names_in_file(samples.index, lay)}
        kwargs.update(lay.options)
        from .io.readers import EmptyLayer
        try:
            imp = read_layer(lay.format, **kwargs)
        except EmptyLayer as exc:
            report.append(f"warning: layer {lay.name} skipped: {exc}")
            continue
        if lay.kind:
            imp.notes.append(f"value kind set to '{lay.kind}' in the configuration (reader: '{imp.kind}')")
            imp.kind = lay.kind
        fmap = _read_feature_map(lay.feature_map) if lay.feature_map else None
        if fmap:
            n = sum(i in fmap for i in imp.values.index)
            imp.values.index = [fmap.get(i, i) for i in imp.values.index.astype(str)]
            imp.var.index = [fmap.get(i, i) for i in imp.var.index.astype(str)]
            report.append(f"{lay.name}: renamed {n} feature IDs via feature_map")
        if lay.feature_annotation:
            ann = pd.read_csv(lay.feature_annotation, sep=None, engine="python", dtype=str)
            ann = ann.set_index(ann.columns[0])
            imp.var = imp.var.drop(columns=[c for c in ann.columns if c in imp.var.columns]).join(ann, how="left")
            if lay.feature_type == "taxon" and any(c.lower() in RANKS for c in ann.columns):
                imp.var = imp.var.join(taxonomy_table(ann), rsuffix="_ann")
        if lay.protein_taxonomy:
            imp = _link_protein_taxonomy(imp, lay.protein_taxonomy, report, lay.name)
        if lay.exclude_taxa:
            imp = _exclude_taxa(imp, lay.exclude_taxa, report, lay.name)
        if lay.aggregate_by:
            imp = _aggregate(imp, lay.aggregate_by, report, lay.name)
        try:
            mods[lay.name] = _to_anndata(imp, lay, samples.index, report)
        except EmptyLayer as exc:
            report.append(f"warning: layer {lay.name} skipped: {exc}")
            continue
        report += [f"{lay.name}: {n}" for n in imp.notes]          # ST-019 G2: what each reader did
        report.append(f"{lay.name}: {mods[lay.name].n_obs} samples x {mods[lay.name].n_vars} features "
                      f"({lay.assay}/{lay.omic}/{lay.platform}/{imp.kind})")
        if lay.genome_functions and lay.assay == "mag":
            fname = f"{lay.name}_ko"
            mods[fname] = _mag_function_layer(mods[lay.name], lay.genome_functions, fname, report, fmap)
    if not mods:
        raise ValueError("no layer has data to analyse:\n  - " + "\n  - ".join(r for r in report if "skipped" in r))
    mdata = md.MuData(mods)
    obs = samples.reindex(mdata.obs_names)
    for c in obs.columns:
        mdata.obs[c] = obs[c].values
    missing = [s for s in samples.index if s not in set(mdata.obs_names)]
    if missing:
        report.append(f"{len(missing)} sample(s) in sample table have no data in any layer: {missing[:10]}")
    env = cfg.environment if cfg.environment is not None else [
        c for c in samples.columns if pd.api.types.is_numeric_dtype(samples[c]) and c not in cfg.groups]
    mdata.uns["omiweave"] = {
        "project": cfg.project, "groups": list(cfg.groups), "environment": list(env),
        "analysis": {k: v for k, v in cfg.analysis.items() if not isinstance(v, (dict, list)) or k in {"beta_metrics"}},
        "analysis_json": json.dumps(cfg.analysis, default=str), "build_log": report,
    }
    if cfg.isolates:
        iso = pd.read_csv(cfg.isolates, sep=None, engine="python", dtype=str)
        mdata.uns["isolates_tsv"] = iso.to_csv(sep="\t", index=False)
    return mdata


# ---------------------------------------------------------------- persistence + access
def save_project(mdata: md.MuData, path: str) -> None:
    mdata.write(path)


def load_project(path: str) -> md.MuData:
    import warnings
    with warnings.catch_warnings():
        # layers may share feature IDs (e.g. the same EC in DNA, RNA and protein layers); names are
        # unique within each layer, which is what OmiWeave uses (ST-007 M4)
        warnings.filterwarnings("ignore", message=".*var_names are not unique.*")
        m = md.read_h5mu(path)
    # projects written before the rename (D-029) keep their settings under the old key
    for holder in [m] + list(m.mod.values()):
        if "omixplore" in holder.uns and "omiweave" not in holder.uns:
            holder.uns["omiweave"] = holder.uns.pop("omixplore")
    return m


def layer_frame(mdata: md.MuData, layer: str, dropna_samples: bool = True) -> pd.DataFrame:
    """Samples x features DataFrame for one layer (only samples measured in it)."""
    a = mdata.mod[layer]
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    df = pd.DataFrame(X, index=a.obs_names.astype(str), columns=a.var_names.astype(str))
    if dropna_samples:
        df = df.loc[~df.isna().all(axis=1)]
    return df


def layer_info(mdata: md.MuData, layer: str) -> dict:
    return dict(mdata.mod[layer].uns.get("omiweave", {}))


def sample_table(mdata: md.MuData) -> pd.DataFrame:
    """Sample table with plain dtypes: numeric columns as float64 (writing h5mu can turn
    whole-number columns with missing values into nullable Int64, ST-003 B1)."""
    obs = mdata.obs.copy()
    obs = obs[[c for c in obs.columns if ":" not in c]]
    obs.index = obs.index.astype(str)
    for c in obs.columns:
        dt = obs[c].dtype
        if pd.api.types.is_bool_dtype(dt) or isinstance(dt, pd.CategoricalDtype):
            continue
        if pd.api.types.is_numeric_dtype(dt):
            obs[c] = obs[c].astype("float64")
    return obs


def isolates(mdata: md.MuData) -> pd.DataFrame | None:
    txt = mdata.uns.get("isolates_tsv")
    if txt is None:
        return None
    return pd.read_csv(io.StringIO(str(txt)), sep="\t", dtype=str)


def settings(mdata: md.MuData) -> dict:
    info = mdata.uns.get("omiweave", {})
    return {
        "groups": list(np.atleast_1d(info.get("groups", []))) if info.get("groups") is not None else [],
        "environment": list(np.atleast_1d(info.get("environment", []))) if info.get("environment") is not None else [],
        "analysis": json.loads(str(info["analysis_json"])) if "analysis_json" in info else
        {k: (v.tolist() if isinstance(v, np.ndarray) else (v.item() if isinstance(v, np.generic) else v))
         for k, v in dict(info.get("analysis", {})).items()},
        "project": str(info.get("project", "project")),
    }
