"""Filtering, aggregation and transformations shared by all analyses.

Rules that keep analyses valid across very different data types:
  * counts / relative abundances are compositional -> CLR/Aitchison for
    correlation and integration; relative abundance for plots and Bray-Curtis;
  * proteomics intensities contain missing values (not detected) -> log2 and
    leave NaN, or treat as zero only where an analysis needs presence/absence;
  * richness estimators (Chao1, ACE) are only meaningful on integer counts.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .model import layer_frame, layer_info
from .taxonomy import RANKS, UNASSIGNED, label_at_rank


def filter_features(df: pd.DataFrame, min_prevalence: float = 0.0, min_abundance: float = 0.0) -> pd.DataFrame:
    """Keep features present in >= min_prevalence of samples and with mean
    relative abundance >= min_abundance."""
    pres = (df.fillna(0) > 0).mean(axis=0)
    rel = relative(df).mean(axis=0)
    keep = (pres >= min_prevalence) & (rel >= min_abundance)
    return df.loc[:, keep]


def relative(df: pd.DataFrame) -> pd.DataFrame:
    d = df.fillna(0).clip(lower=0)
    return d.div(d.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)


def clr(df: pd.DataFrame, pseudocount: float | None = None) -> pd.DataFrame:
    """Centred log-ratio. Zeros replaced by half the smallest non-zero value of
    each sample (after closure), a simple and transparent multiplicative-style
    replacement."""
    rel = relative(df)
    arr = rel.to_numpy(copy=True)
    for i in range(arr.shape[0]):
        nz = arr[i][arr[i] > 0]
        rep = pseudocount if pseudocount is not None else (nz.min() / 2 if nz.size else 1e-6)
        arr[i][arr[i] <= 0] = rep
    lg = np.log(arr)
    return pd.DataFrame(lg - lg.mean(axis=1, keepdims=True), index=df.index, columns=df.columns)


def rclr(df: pd.DataFrame) -> pd.DataFrame:
    """Robust CLR: log of non-zero values centred on their own mean; zeros stay NaN->0."""
    d = df.fillna(0).to_numpy(float)
    out = np.zeros_like(d)
    for i in range(d.shape[0]):
        nz = d[i] > 0
        if nz.any():
            lg = np.log(d[i, nz])
            out[i, nz] = lg - lg.mean()
    return pd.DataFrame(out, index=df.index, columns=df.columns)


def log_intensity(df: pd.DataFrame) -> pd.DataFrame:
    """log2 for intensities; median-centred per sample (simple normalisation)."""
    lg = np.log2(df.where(df > 0))
    return lg.sub(lg.median(axis=1), axis=0)


def transform(df: pd.DataFrame, method: str, kind: str = "counts") -> pd.DataFrame:
    method = method.lower()
    if method == "auto":
        method = "log_intensity" if kind == "intensity" else "clr"
    if method == "relative":
        return relative(df)
    if method == "clr":
        return clr(df)
    if method == "rclr":
        return rclr(df)
    if method == "log_intensity":
        return log_intensity(df).fillna(0) if kind == "intensity" else np.log2(df.fillna(0) + 1)
    if method == "hellinger":
        return np.sqrt(relative(df))
    if method == "log1p":
        return np.log1p(df.fillna(0))
    if method in {"none", "raw"}:
        return df.fillna(0)
    raise ValueError(f"unknown transform '{method}'")


def rarefy(df: pd.DataFrame, depth: int | None = None, seed: int = 42) -> pd.DataFrame:
    """Subsample integer counts to equal depth (default: minimum sample depth)."""
    rng = np.random.default_rng(seed)
    counts = df.fillna(0).round().astype(int)
    totals = counts.sum(axis=1)
    depth = int(depth or totals.min())
    rows = {}
    for s, row in counts.iterrows():
        if totals[s] < depth:
            continue
        pool = np.repeat(np.arange(len(row)), row.to_numpy())
        pick = rng.choice(pool, depth, replace=False)
        rows[s] = np.bincount(pick, minlength=len(row))
    return pd.DataFrame.from_dict(rows, orient="index", columns=df.columns)


def aggregate(mdata, layer: str, rank: str | None) -> pd.DataFrame:
    """Layer table aggregated to a taxonomic rank (taxon/genome layers) or as-is."""
    df = layer_frame(mdata, layer)
    var = mdata.mod[layer].var
    if rank and rank != "feature" and all(r in var.columns for r in RANKS):
        labels = label_at_rank(var.loc[df.columns], rank)
        return df.T.groupby(labels.values).sum(min_count=1).T
    return df


def is_count_layer(mdata, layer: str) -> bool:
    info = layer_info(mdata, layer)
    if info.get("kind") != "counts":
        return False
    df = layer_frame(mdata, layer).fillna(0)
    return bool(np.allclose(df.to_numpy(), np.round(df.to_numpy())))


def taxon_layers(mdata) -> list[str]:
    return [n for n in mdata.mod if layer_info(mdata, n).get("feature_type") in {"taxon", "genome"}
            and all(r in mdata.mod[n].var.columns for r in RANKS)]


def function_layers(mdata) -> list[str]:
    return [n for n in mdata.mod if layer_info(mdata, n).get("feature_type") == "function"]


def drop_unassigned(df: pd.DataFrame) -> pd.DataFrame:
    """Remove the pooled 'Unassigned' feature (no assignment below domain) before tests,
    LEfSe, core and networks (D-013); lineages unclassified at the requested rank stay."""
    return df.drop(columns=[UNASSIGNED], errors="ignore")


def env_frame(meta: pd.DataFrame, env: list[str]) -> pd.DataFrame:
    """Numeric environmental variables as float64; samples with any missing value dropped;
    constant variables dropped."""
    cols = [e for e in env if e in meta.columns]
    E = meta[cols].apply(pd.to_numeric, errors="coerce").astype("float64")
    E = E.loc[:, E.notna().any()]
    if E.shape[1] == 0:
        return E.iloc[0:0]
    E = E.dropna()
    return E.loc[:, E.std() > 0] if len(E) > 1 else E


def replicate_units(meta: pd.DataFrame, E: pd.DataFrame, unit: str = "auto",
                    prefer: list[str] | None = None) -> tuple[pd.Series | None, str]:
    """Which samples are replicates of one environmental measurement (D-015)?

    Returns (unit label per sample, or None if every sample is its own unit; explanation).
    unit='samples': no grouping. unit=<column>: group by that sample-table column (env values
    are averaged within a unit if they differ). unit='auto': use the sample-table column with
    the fewest values within which every environmental variable is constant (e.g. site, plot,
    depth slice, time point); `prefer` columns (the project's groups) are tried first. Equal
    values without such a column are NOT merged: two sites can share a pH by chance."""
    if unit in {"samples", "none", None} or len(E) < 2:
        return None, "every sample treated as an independent environmental observation"
    m = meta.loc[E.index]
    if unit != "auto":
        if unit not in m.columns:
            raise ValueError(f"env_unit column '{unit}' not in the sample table")
        u = m[unit]
        if u.isna().any():
            raise ValueError(f"env_unit column '{unit}' is empty for {int(u.isna().sum())} samples")
        varies = [c for c in E.columns if (E[c].round(10).groupby(u.astype(str)).nunique() > 1).any()]
        how = f"replicate unit '{unit}' (set in analysis.env_unit)"
        if varies:
            how += f"; {', '.join(varies)} vary within a unit and are averaged"
        return u.astype(str), how
    key = E.round(10).astype(str).agg("|".join, axis=1)
    if key.nunique() == len(E):
        return None, "every sample has its own environmental values"
    cands = [c for c in (prefer or []) if c in m.columns] + \
            [c for c in m.columns if c not in (prefer or []) and c not in E.columns]
    best = None
    for c in cands:
        u = m[c]
        if u.isna().any():
            continue
        u = u.astype(str)
        n = u.nunique()
        if not (2 <= n < len(E)):
            continue
        if all((E[v].round(10).groupby(u).nunique() <= 1).all() for v in E.columns):
            if best is None or n < best[1]:
                best = (c, n, u)
    if best is None:
        return None, (f"{len(E) - key.nunique()} samples share identical environmental values with another sample, but no "
                      f"sample-table column identifies them as replicates; samples are treated as independent "
                      f"(set analysis.env_unit: <column> if they are replicates of one measurement)")
    return best[2], f"replicate unit '{best[0]}' detected (environmental values are constant within each '{best[0]}')"
