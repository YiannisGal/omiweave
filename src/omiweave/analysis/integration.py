"""Cross-layer (multi-omics) integration.

  * concordance      - do two layers order the samples the same way? (Mantel, PROTEST)
  * method_comparison- same quantity measured twice (ONT vs Illumina 16S, amplicon vs
                       metagenome reads vs MAGs) at a shared taxonomic rank
  * taxon_evidence   - per taxon, which layers / MAGs / isolates support it
  * activity         - RNA/DNA and protein/RNA ratios for shared functions (KOs)
  * network          - cross-layer correlation network on CLR values
  * mfa              - multiple factor analysis (block-weighted PCA) of all layers
  * mofa             - MOFA+ latent factors (optional, needs mofapy2)
"""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy import stats

from . import Result, Skip, bh, single_thread
from .. import plots
from ..model import isolates, layer_frame, layer_info, sample_table
from ..preprocess import (aggregate, clr, drop_unassigned, filter_features, function_layers, log_intensity, relative,
                          taxon_layers)
from ..taxonomy import RANKS, UNASSIGNED, harmonise_name, label_at_rank, strip_gtdb_suffix, taxonomy_table
from .diversity import distance_matrix, pcoa_scores


def _shared(*frames) -> list[str]:
    s = set(frames[0].index)
    for f in frames[1:]:
        s &= set(f.index)
    return sorted(s)


def _normalised(mdata, layer: str, rank: str | None = None) -> pd.DataFrame:
    """Layer values on a log-ratio-like scale suitable for correlation/integration."""
    info = layer_info(mdata, layer)
    df = aggregate(mdata, layer, rank)
    if info.get("kind") == "intensity":
        return log_intensity(df).fillna(log_intensity(df).min().min())
    return clr(filter_features(drop_unassigned(df), min_prevalence=0.2))


def _excluded_caveat(mdata, used: list[str], why: str) -> str | None:
    out = [lay for lay in mdata.mod if lay not in used]
    if not out:
        return None
    return f"Layers not included: {', '.join(out)} ({why})."


# --------------------------------------------------------------- concordance
def concordance(mdata, layers: list[str] | None = None, permutations: int = 999, seed: int = 42) -> Result:
    from scipy.spatial import procrustes
    from skbio.stats.distance import mantel
    layers = layers or list(mdata.mod)
    rng = np.random.default_rng(seed)
    res = Result("concordance", "Layer concordance (Mantel and Procrustes)", params={"layers": layers, "permutations": permutations})
    dms = {}
    for lay in layers:
        info = layer_info(mdata, lay)
        df = layer_frame(mdata, lay)
        if info.get("kind") == "intensity":
            dms[lay] = distance_matrix(log_intensity(df).fillna(0), "euclidean")
        else:
            dms[lay] = distance_matrix(df, "aitchison")
    flat = [lay for lay, dm in dms.items() if dm.shape[0] < 3 or np.ptp(dm.condensed_form()) == 0]
    if flat:                         # one feature, or identical profiles: no distances to compare (ST-021 G4)
        res.caveats.append(f"Not compared: {', '.join(flat)} (fewer than 3 samples, or all samples equally "
                           f"distant: one feature or identical profiles).")
        layers = [lay for lay in layers if lay not in flat]
    rows = []
    for a, b in itertools.combinations(layers, 2):
        ids = sorted(set(dms[a].ids) & set(dms[b].ids))
        if len(ids) < 5:
            continue
        da, db = dms[a].filter(ids), dms[b].filter(ids)
        if len(ids) < 3 or np.ptp(da.condensed_form()) == 0 or np.ptp(db.condensed_form()) == 0:
            continue                 # flat on the shared samples
        with single_thread():
            r, p, _ = mantel(da, db, method="spearman", permutations=permutations, seed=seed)
        k = min(3, len(ids) - 2)
        sa, _ = pcoa_scores(da, k)
        sb, _ = pcoa_scores(db, k)
        _, _, m2 = procrustes(sa.loc[ids].to_numpy(), sb.loc[ids].to_numpy())
        cnt = 1
        for _ in range(permutations):
            _, _, mp = procrustes(sa.loc[ids].to_numpy(), sb.loc[ids].to_numpy()[rng.permutation(len(ids))])
            cnt += mp <= m2
        rows.append({"layer_a": a, "layer_b": b, "n_shared": len(ids), "mantel_r": r, "mantel_p": p,
                     "procrustes_m2": m2, "protest_r": np.sqrt(max(0.0, 1 - m2)), "protest_p": cnt / (permutations + 1)})
    if not rows:
        raise Skip("No pair of layers shares >= 5 samples.")
    t = pd.DataFrame(rows)
    t["mantel_q"] = bh(t["mantel_p"])
    paired = set(t["layer_a"]) | set(t["layer_b"])
    c = _excluded_caveat(mdata, sorted(paired), "they share < 5 samples with every other layer")
    if c:
        res.caveats.append(c)
    res.tables["concordance"] = t
    mat = pd.DataFrame(np.eye(len(layers)), index=layers, columns=layers)
    for _, r in t.iterrows():
        mat.loc[r["layer_a"], r["layer_b"]] = mat.loc[r["layer_b"], r["layer_a"]] = r["mantel_r"]
    res.figures["concordance_heatmap"] = plots.heatmap(mat.round(2), "Mantel r between layers (Aitchison / log-intensity distances)", zmid=0)
    best = t.sort_values("mantel_r", ascending=False).iloc[0]
    worst = t.sort_values("mantel_r").iloc[0]
    res.summary.append(f"Most concordant pair: {best['layer_a']} - {best['layer_b']} (Mantel r = {best['mantel_r']:.2f}, n = {best['n_shared']}).")
    res.summary.append(f"Least concordant pair: {worst['layer_a']} - {worst['layer_b']} (Mantel r = {worst['mantel_r']:.2f}).")
    res.caveats.append("Layers measured on fewer samples are compared only on their shared samples; low n inflates uncertainty.")
    return res


# ------------------------------------------------------------ method comparison
_WHOLE = {"", "shotgun", "metagenome", "genome", "mag", "all", "community", "any"}
_TARGET_SETS = {"prokaryotes": {"bacteria", "archaea"}, "eukaryotes": {"fungi", "protists", "eukaryotes"},
                "microeukaryotes": {"fungi", "protists", "eukaryotes"}}


def _plural(rank: str, n: int) -> str:
    return rank if n == 1 else {"genus": "genera", "species": "species", "family": "families", "class": "classes",
                                "phylum": "phyla", "order": "orders", "domain": "domains"}.get(rank, rank)


def comparable(ia: dict, ib: dict) -> str | None:
    """None if two layers can measure the same community (D-016), else the reason.
    Different amplicon markers (16S vs ITS) are not comparable; shotgun/MAG layers are
    comparable with any marker. Targets must overlap (Prokaryotes covers Bacteria and Archaea)."""
    ma, mb = str(ia.get("marker") or "").lower(), str(ib.get("marker") or "").lower()
    if ma not in _WHOLE and mb not in _WHOLE and ma != mb:
        return "Different amplicon markers"
    ta, tb = str(ia.get("target") or "").lower(), str(ib.get("target") or "").lower()
    if ta in _WHOLE or tb in _WHOLE:
        return None
    sa, sb = _TARGET_SETS.get(ta, {ta}), _TARGET_SETS.get(tb, {tb})
    return None if sa & sb else "Non-overlapping targets"



def method_comparison(mdata, layer_a: str, layer_b: str, rank: str = "genus", min_shared_taxa: int = 10,
                      harmonise: bool = True) -> Result:
    """Same community measured by two methods/platforms/read types."""
    from scipy.spatial.distance import braycurtis
    ia, ib = layer_info(mdata, layer_a), layer_info(mdata, layer_b)
    why = comparable(ia, ib)
    if why:
        raise Skip(f"{why} ({layer_a}: {ia.get('marker') or '-'} / {ia.get('target') or '-'}; "
                   f"{layer_b}: {ib.get('marker') or '-'} / {ib.get('target') or '-'}): the layers do not measure the same community.")
    A = relative(aggregate(mdata, layer_a, rank))
    B = relative(aggregate(mdata, layer_b, rank))
    raw_shared = len(set(A.columns) & set(B.columns) - {UNASSIGNED})
    if harmonise:
        A = A.T.groupby([harmonise_name(c, rank) for c in A.columns]).sum().T
        B = B.T.groupby([harmonise_name(c, rank) for c in B.columns]).sum().T
    ids = _shared(A, B)
    if len(ids) < 3:
        raise Skip(f"{len(ids)} shared samples between {layer_a} and {layer_b}; need >= 3.")
    res = Result("method_comparison", f"Method comparison at {rank}: {layer_a} ({ia.get('platform')}/{ia.get('assay')}) vs "
                 f"{layer_b} ({ib.get('platform')}/{ib.get('assay')})", params={"layer_a": layer_a, "layer_b": layer_b, "rank": rank})
    if not (ia.get("marker") and ib.get("marker")):
        res.caveats.append("Set 'marker' (16S, 18S, ITS, shotgun) and 'target' (Bacteria, Archaea, Fungi, ...) for both layers "
                           "so that layers measuring different communities are not compared (D-016).")
    taxa = sorted((set(A.columns) | set(B.columns)) - {UNASSIGNED})
    both = sorted(((A.loc[ids] > 0).any()[lambda x: x].index.intersection((B.loc[ids] > 0).any()[lambda x: x].index))
                  .difference([UNASSIGNED]))
    if len(both) < min_shared_taxa:
        raise Skip(f"Only {len(both)} {_plural(rank, len(both))} detected in both layers (< {min_shared_taxa}): the layers see different parts of "
                   f"the community or name taxa from different databases, so a per-sample comparison is not informative.")
    A2, B2 = A.reindex(columns=taxa, fill_value=0).loc[ids], B.reindex(columns=taxa, fill_value=0).loc[ids]
    per_sample = pd.DataFrame({"bray_curtis": [braycurtis(A2.loc[s], B2.loc[s]) for s in ids],
                               "spearman_rho": [stats.spearmanr(A2.loc[s], B2.loc[s])[0] for s in ids]}, index=ids)
    res.tables["per_sample_agreement"] = per_sample
    det_a, det_b = (A2 > 0).any(), (B2 > 0).any()
    per_taxon = pd.DataFrame({"mean_" + layer_a: A2.mean(), "mean_" + layer_b: B2.mean(),
                              "detected_in": np.where(det_a & det_b, "both", np.where(det_a, f"only {layer_a}", f"only {layer_b}"))})
    per_taxon["log2_ratio_b_over_a"] = np.log2((per_taxon["mean_" + layer_b] + 1e-5) / (per_taxon["mean_" + layer_a] + 1e-5))
    per_taxon = per_taxon.sort_values("mean_" + layer_a, ascending=False)
    res.tables["per_taxon"] = per_taxon
    import plotly.express as px
    sc = per_taxon.reset_index(names="taxon")
    sc = sc[(sc["mean_" + layer_a] > 0) & (sc["mean_" + layer_b] > 0)]
    fig = px.scatter(sc, x="mean_" + layer_a, y="mean_" + layer_b, hover_name="taxon", log_x=True, log_y=True)
    lo = min(sc["mean_" + layer_a].min(), sc["mean_" + layer_b].min()) if len(sc) else 1e-5
    fig.add_shape(type="line", x0=lo, y0=lo, x1=1, y1=1, line=dict(dash="dash", color="#888"))
    res.figures["mean_abundance_scatter"] = plots._style(fig, f"Mean relative abundance per {rank}: {layer_a} vs {layer_b}")
    biased = per_taxon[(per_taxon["detected_in"] == "both")].sort_values("log2_ratio_b_over_a")
    res.summary.append(f"Median per-sample Bray-Curtis between methods: {per_sample['bray_curtis'].median():.2f}; "
                       f"median Spearman rho: {per_sample['spearman_rho'].median():.2f} (n = {len(ids)}).")
    res.summary.append(f"{int((per_taxon['detected_in'] == 'both').sum())} {rank} detected by both, "
                       f"{int((per_taxon['detected_in'] == f'only {layer_a}').sum())} only by {layer_a}, "
                       f"{int((per_taxon['detected_in'] == f'only {layer_b}').sum())} only by {layer_b}.")
    if len(biased) >= 2:
        res.summary.append(f"Strongest under-representation in {layer_b} relative to {layer_a}: {biased.index[0]} "
                           f"(log2 ratio {biased.iloc[0]['log2_ratio_b_over_a']:.1f}); strongest over-representation: "
                           f"{biased.index[-1]} ({biased.iloc[-1]['log2_ratio_b_over_a']:.1f}).")
    if harmonise:
        res.summary.append(f"Names harmonised across databases (SILVA/NCBI/GTDB spelling, numbered clusters, Candidatus, "
                           f"GTDB suffixes): {raw_shared} {rank} names shared before, "
                           f"{len(set(A.columns) & set(B.columns) - {UNASSIGNED})} after.")
    res.caveats.append("Differences mix primer/marker bias, gene-copy number, database and read-length effects; this table "
                       "shows where methods disagree, not which is correct.")
    return res


# -------------------------------------------------------------- taxon evidence
def taxon_evidence(mdata, rank: str = "genus", merge_gtdb_suffixes: bool = True) -> Result:
    """Per taxon: prevalence and mean relative abundance in every taxonomic layer, and the
    cultured isolates assigned to it. Names are harmonised across databases by default
    (taxonomy.harmonise_name: GTDB suffixes, SILVA numbered clusters, Candidatus, spelling) so
    GTDB-classified MAGs/isolates match SILVA/NCBI amplicon names."""
    res = Result("taxon_evidence", f"Taxon evidence across layers ({rank})", params={"rank": rank, "merge_gtdb_suffixes": merge_gtdb_suffixes})
    tl = taxon_layers(mdata)
    iso = isolates(mdata)
    has_iso = iso is not None and "taxonomy" in iso.columns
    if len(tl) + int(has_iso) < 2:
        raise Skip("Needs >= 2 taxonomic layers (or one layer plus an isolate table).")
    norm = (lambda x: harmonise_name(x, rank)) if merge_gtdb_suffixes else (lambda x: x)
    cols = {}
    for lay in tl:
        rel = relative(aggregate(mdata, lay, rank))
        rel = rel.T.groupby([norm(c) for c in rel.columns]).sum().T
        cols[(lay, "prevalence")] = (rel > 0).mean()
        cols[(lay, "mean_rel")] = rel.mean()
    ev = pd.DataFrame(cols).fillna(0)
    ev.columns = [f"{a}:{b}" for a, b in ev.columns]
    if has_iso:
        it = taxonomy_table(iso.set_index("isolate_id")["taxonomy"])
        lab = label_at_rank(it, rank).map(norm)
        ev = ev.reindex(ev.index.union(lab.unique())).fillna(0)
        counts = lab.value_counts()
        ev["isolates"] = counts.reindex(ev.index).fillna(0).astype(int)
        ev["isolate_ids"] = [", ".join(lab[lab == t].index) for t in ev.index]
    layers = [c.split(":")[0] for c in ev.columns if c.endswith(":prevalence")]
    ev["n_layers_detected"] = sum((ev[f"{lay}:prevalence"] > 0).astype(int) for lay in layers)
    ev = ev.drop(index=[UNASSIGNED], errors="ignore")
    ev = ev.sort_values(["n_layers_detected"] + [f"{layers[0]}:mean_rel"], ascending=False)
    res.tables["taxon_evidence"] = ev
    show = ev.head(40)[[f"{lay}:mean_rel" for lay in layers]] * 100
    show.columns = layers
    res.figures["evidence_heatmap"] = plots.heatmap(show.round(2), f"Mean relative abundance (%) of the 40 best-supported {rank} in each layer",
                                                    colorscale="YlGnBu")
    full = ev[ev["n_layers_detected"] == len(layers)]
    res.summary.append(f"{len(full)} of {len(ev)} {rank} are detected in all {len(layers)} taxonomic layers.")
    if has_iso:
        res.summary.append(f"{int((ev['isolates'] > 0).sum())} {rank} have a cultured isolate.")
    res.caveats.append("Names are matched as text after harmonising spelling across databases (SILVA, NCBI, GTDB, UNITE). "
                       "'Detected only in one layer' can still reflect different taxonomic resolution or classification "
                       "between databases, not only absence; compare at a higher rank (family, order) to check.")
    return res


# -------------------------------------------------------------------- activity
def activity(mdata, rank: str | None = None) -> Result:
    """For function layers that share feature IDs (e.g. KOs): RNA/DNA (transcriptional
    activity), protein/RNA and protein/DNA ratios of relative abundances per sample."""
    res = Result("activity", "Functional activity (RNA/DNA, protein/RNA, protein/DNA)")
    fl = function_layers(mdata)
    by = {}
    for lay in fl:
        by.setdefault(layer_info(mdata, lay)["omic"], []).append(lay)
    pairs = [("RNA", "DNA"), ("protein", "RNA"), ("protein", "DNA")]
    meta = sample_table(mdata)
    done = 0
    for num, den in pairs:
        for ln in by.get(num, []):
            for ld in by.get(den, []):
                N, D = relative(layer_frame(mdata, ln)), relative(layer_frame(mdata, ld))
                ids = _shared(N, D)
                feats = sorted(set(N.columns) & set(D.columns))
                if len(ids) < 2 or len(feats) < 2:
                    continue
                eps = 1e-6
                N2, D2 = N.loc[ids, feats], D.loc[ids, feats]
                ratio = np.log2((N2 + eps) / (D2 + eps)).where((N2 > 0) | (D2 > 0))
                key = f"{num}_over_{den}"
                res.tables[f"{key}_{ln}_vs_{ld}"] = ratio.T
                summ = pd.DataFrame({"median_log2_ratio": ratio.median(), "frac_samples_gt0": (ratio > 0).mean(),
                                     f"mean_rel_{den}": D2.mean(), f"mean_rel_{num}": N2.mean()})
                env = [e for e in meta.columns if pd.api.types.is_numeric_dtype(meta[e])]
                for e in env[:6]:
                    rhos = []
                    for f in feats:
                        ok = ratio[f].notna()
                        rhos.append(stats.spearmanr(ratio.loc[ok, f], meta.loc[ratio.index[ok], e])[0] if ok.sum() >= 4 else np.nan)
                    summ[f"rho_{e}"] = rhos
                summ = summ.sort_values("median_log2_ratio", ascending=False)
                res.tables[f"{key}_summary_{ln}_vs_{ld}"] = summ
                res.figures[f"{key}_{ln}_vs_{ld}"] = plots.heatmap(ratio.T.loc[summ.index[:40]].round(2),
                                                                   f"log2({num}/{den}) per sample: {ln} / {ld}", zmid=0, text=False)
                top = summ.head(3).index.tolist()
                res.summary.append(f"{num}/{den} ({ln}/{ld}, n = {len(ids)} samples, {len(feats)} shared functions): highest median "
                                   f"log2 ratio for {', '.join(top)}.")
                done += 1
    if not done:
        raise Skip("Needs function layers of different omic types (DNA, RNA, protein) with shared feature IDs and >= 2 shared samples.")
    else:
        res.caveats.append("Ratios of relative abundances: a high RNA/DNA ratio means a larger share of the transcript pool than of the "
                           "gene pool, not absolute expression per cell.")
    return res


# --------------------------------------------------------------------- network
from .network import network  # noqa: E402,F401  (moved to analysis/network.py; kept here for old imports)


# -------------------------------------------------------------------------- MFA
def mfa(mdata, layers: list[str] | None = None, n_components: int = 5, rank: str | None = "genus", group: str | None = None) -> Result:
    """Multiple factor analysis: each layer normalised, centred and divided by its
    first singular value so no layer dominates; PCA of the concatenation."""
    if layers is not None and len(layers) < 2:
        raise Skip("No two layers share >= 8 samples.")
    layers = layers or list(mdata.mod)
    res = Result("mfa", "Multiple factor analysis (all layers)", params={"layers": layers, "n_components": n_components})
    blocks = {}
    for lay in layers:
        r = rank if layer_info(mdata, lay).get("feature_type") in {"taxon", "genome"} else None
        blocks[lay] = _normalised(mdata, lay, r)
    ids = _shared(*blocks.values())
    if len(ids) < 4:
        raise Skip(f"Only {len(ids)} samples shared by all layers; need >= 4.")
    c = _excluded_caveat(mdata, layers, "too few samples shared with the other layers")
    if c:
        res.caveats.append(c)
    W = []
    for lay, b in blocks.items():
        x = b.loc[ids].to_numpy(float)
        x = x - x.mean(axis=0)
        s1 = np.linalg.svd(x, compute_uv=False)[0] or 1.0
        W.append(x / s1)
    Xall = np.hstack(W)
    u, s, vt = np.linalg.svd(Xall, full_matrices=False)
    k = min(n_components, len(s))
    scores = pd.DataFrame(u[:, :k] * s[:k], index=ids, columns=[f"F{i + 1}" for i in range(k)])
    res.tables["mfa_scores"] = scores
    ve = []
    for (lay, b), x in zip(blocks.items(), W):
        tot = (x ** 2).sum()
        for i in range(k):
            proj = np.outer(u[:, i], u[:, i] @ x)
            ve.append({"layer": lay, "factor": f"F{i + 1}", "var_explained": (proj ** 2).sum() / tot if tot > 0 else np.nan})
    ve = pd.DataFrame(ve)
    res.tables["mfa_variance_explained"] = ve
    res.figures["mfa_variance"] = plots.heatmap(ve.pivot(index="layer", columns="factor", values="var_explained").round(3),
                                                "Variance of each layer explained by each MFA factor", colorscale="YlGnBu")
    meta = sample_table(mdata)
    colour = meta.loc[ids, group] if group else None
    res.figures["mfa_scores"] = plots.ordination(scores, colour, f"MFA sample scores (n = {len(ids)})",
                                                 labels=(f"F1 ({s[0]**2/(s**2).sum():.1%})", f"F2 ({s[1]**2/(s**2).sum():.1%})"))
    load = []
    off = 0
    for lay, b in blocks.items():
        n = b.shape[1]
        for i in range(min(2, k)):
            v = pd.Series(vt[i, off:off + n], index=b.columns)
            for f in v.abs().sort_values(ascending=False).index[:10]:
                load.append({"factor": f"F{i + 1}", "layer": lay, "feature": f, "loading": v[f]})
        off += n
    res.tables["mfa_top_loadings"] = pd.DataFrame(load)
    env = [e for e in meta.columns if pd.api.types.is_numeric_dtype(meta[e]) and meta.loc[ids, e].notna().sum() >= 4
           and meta.loc[ids, e].nunique() > 1]
    if env:
        cr = pd.DataFrame({e: [stats.spearmanr(scores[f], meta.loc[ids, e], nan_policy="omit")[0] for f in scores.columns] for e in env},
                          index=scores.columns)
        res.tables["mfa_factor_env_correlation"] = cr
        f1 = cr.loc["F1"].abs().sort_values(ascending=False)
        res.summary.append(f"F1 ({s[0]**2/(s**2).sum():.1%} of total) correlates most with {f1.index[0]} (rho = {cr.loc['F1', f1.index[0]]:.2f}).")
    res.caveats.append(f"Uses only the {len(ids)} samples present in every layer; drop sparse layers to use more samples.")
    return res


# ------------------------------------------------------------------------- MOFA
def _connected_views(mdata, layers: list[str], min_shared: int) -> list[str]:
    """Largest group of layers connected by sharing >= min_shared samples (C9: views
    without any common sample would be linked arbitrarily by a joint factor)."""
    obs = {lay: set(mdata.mod[lay].obs_names) for lay in layers}
    adj = {a: {b for b in layers if b != a and len(obs[a] & obs[b]) >= min_shared} for a in layers}
    seen, best = set(), []
    for start in layers:
        if start in seen:
            continue
        comp, stack = [], [start]
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            comp.append(x)
            stack += list(adj[x] - seen)
        if len(comp) > len(best) or (len(comp) == len(best) and
                                     len(set().union(*[obs[c] for c in comp])) > len(set().union(*[obs[c] for c in best]))):
            best = comp
    return [lay for lay in layers if lay in best] if len(best) >= 2 else []


def mofa(mdata, layers: list[str] | None = None, n_factors: int = 5, rank: str | None = "genus", seed: int = 42,
         min_shared: int = 10) -> Result:
    """MOFA+ (mofapy2). Unlike MFA, tolerates samples missing from some layers, but only
    layers connected through >= min_shared common samples are used."""
    res = Result("mofa", "MOFA+ latent factors", params={"layers": layers, "n_factors": n_factors})
    try:
        from mofapy2.run.entry_point import entry_point
    except ImportError:
        res.caveats.append("mofapy2 not installed (pip install omiweave[mofa]).")
        return res
    import contextlib
    import io as _io
    import os
    import tempfile
    layers = _connected_views(mdata, layers or list(mdata.mod), min_shared)
    if len(layers) < 2:
        raise Skip(f"No two layers share >= {min_shared} samples; MOFA would link views through no common sample.")
    c = _excluded_caveat(mdata, layers, f"they share < {min_shared} samples with the other views")
    if c:
        res.caveats.append(c)
    res.params["layers"] = layers
    blocks = {}
    for lay in layers:
        r = rank if layer_info(mdata, lay).get("feature_type") in {"taxon", "genome"} else None
        b = _normalised(mdata, lay, r)
        b = b[b.var().sort_values(ascending=False).index[:300]]
        blocks[lay] = (b - b.mean()) / b.std().replace(0, 1)
    allids = sorted(set().union(*[set(b.index) for b in blocks.values()]))
    data = [[blocks[lay].reindex(allids).to_numpy()] for lay in layers]
    out = tempfile.NamedTemporaryFile(suffix=".hdf5", delete=False).name
    with contextlib.redirect_stdout(_io.StringIO()):
        ent = entry_point()
        ent.set_data_options(scale_views=True)
        ent.set_data_matrix(data, views_names=layers, samples_names=[allids],
                            features_names=[[f"{lay}|{c}" for c in blocks[lay].columns] for lay in layers])
        ent.set_model_options(factors=n_factors)
        ent.set_train_options(iter=500, convergence_mode="fast", seed=seed, verbose=False)
        ent.build()
        ent.run()
        ent.save(out)
    import h5py
    with h5py.File(out, "r") as f:
        Z = f["expectations"]["Z"]["group0"][()].T
        r2 = {v: f["variance_explained"]["r2_per_factor"]["group0"][()][i] for i, v in enumerate(f["views"]["views"][()].astype(str))}
    os.unlink(out)
    k = Z.shape[1]
    res.tables["mofa_factors"] = pd.DataFrame(Z, index=allids, columns=[f"Factor{i + 1}" for i in range(k)])
    ve = pd.DataFrame({v: np.asarray(r2[v]).ravel()[:k] for v in r2}, index=[f"Factor{i + 1}" for i in range(k)]).T / 100
    res.tables["mofa_variance_explained"] = ve
    res.figures["mofa_variance"] = plots.heatmap(ve.round(3), "MOFA: variance explained per layer and factor", colorscale="YlGnBu")
    res.summary.append(f"MOFA fitted {k} factors on {len(allids)} samples (missing layers allowed).")
    return res
