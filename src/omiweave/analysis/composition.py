"""Taxonomic/functional composition, differential abundance, core features,
LEfSe-style biomarkers (MetaXplore equivalents, extended with ANCOM-BC and CLR tests)."""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy import stats

from . import Result, Skip, bh, many_groups_caveat
from .. import plots
from ..model import layer_info, sample_table
from ..plots import natural_sorted
from ..preprocess import aggregate, clr, drop_unassigned, filter_features, relative
from ..taxonomy import UNASSIGNED, is_resolved


def _group_series(mdata, idx, group: str) -> pd.Series:
    g = sample_table(mdata).loc[idx, group]
    g = g[g.notna()].astype(str)
    return g[g != "nan"]


def _groups_or_skip(mdata, idx, group: str, min_per_group: int = 2) -> tuple[pd.Series, list[str]]:
    """Group labels of the samples, restricted to groups with >= min_per_group samples;
    Skip if fewer than two such groups."""
    if group not in sample_table(mdata).columns:
        raise Skip(f"group column '{group}' not in the sample table")
    g = _group_series(mdata, idx, group)
    size = g.value_counts()
    keep = size[size >= min_per_group].index
    g = g[g.isin(keep)]
    levels = natural_sorted(g.unique())
    if len(levels) < 2:
        raise Skip(f"'{group}' has fewer than two groups with >= {min_per_group} samples in this layer "
                   f"({len(idx)} samples).")
    return g, levels


def _per_block(mdata, df: pd.DataFrame, g: pd.Series, group: str, strata: str | None, res: Result):
    """Repeated samples (several per subject, site, plot, ...: `strata`) are not independent.
    If the group is constant within every block, the block is the replicate: samples are
    averaged per block (relative abundances) and the blocks are tested. If the group varies
    within blocks (e.g. time points per subject), the samples are tested and the caveat says
    that the p-values treat repeated samples as independent.

    Returns (df, g, blocks): blocks is the block of every sample when the group varies within
    blocks (the caller then tests within blocks, D-031), otherwise None."""
    if not strata:
        return df, g, None
    st = sample_table(mdata)
    if strata not in st.columns:
        res.caveats.append(f"strata column '{strata}' not in the sample table; samples tested as independent.")
        return df, g, None
    b = st.loc[g.index, strata].astype(str)
    if b.nunique() == len(b):
        return df, g, None
    if g.groupby(b).nunique().max() == 1:
        rel = relative(df.loc[g.index])
        out = rel.groupby(b).mean()
        gb = g.groupby(b).first().loc[out.index]
        res.caveats.append(f"Several samples per {strata}: tested on {len(out)} {strata} means "
                           f"({len(g)} samples), because the {strata}s, not the samples, are the replicates.")
        res.params["tested_unit"] = strata
        return out, gb, None
    res.params["tested_unit"] = f"within {strata}"
    return df, g, b


# ------------------------------------------------------------------ composition
def composition(mdata, layer: str, rank: str | None = "genus", top_n: int = 15, group: str | None = None) -> Result:
    df = aggregate(mdata, layer, rank)
    rel = relative(df)
    top = rel.mean().sort_values(ascending=False)
    keep = [t for t in top.index if t != UNASSIGNED][:top_n]
    shown = rel[keep].copy()
    if UNASSIGNED in rel.columns:
        shown[UNASSIGNED] = rel[UNASSIGNED]
    shown["Other"] = (1 - shown.sum(axis=1)).clip(lower=0)
    res = Result("composition", f"Composition: {layer} ({rank or 'feature'})", params={"layer": layer, "rank": rank, "top_n": top_n})
    res.tables["relative_abundance"] = rel.T
    meta = sample_table(mdata)
    res.figures["stacked_bar"] = plots.stacked_bar(shown, meta[group] if group else None,
                                                   f"{layer}: top {top_n} {rank or 'features'}")
    if rank:
        res_frac = rel[[c for c in rel.columns if is_resolved(c)]].sum(axis=1)
        res.tables["resolved_fraction"] = pd.DataFrame({f"fraction_resolved_to_{rank}": res_frac,
                                                        "fraction_unassigned": rel.get(UNASSIGNED, pd.Series(0.0, index=rel.index))})
        res.summary.append(f"On average {res_frac.mean():.1%} of each sample is resolved to {rank}; the rest is labelled by "
                           f"its deepest assigned rank ('<taxon> (<rank>) unclassified') or 'Unassigned'.")
    mf = mdata.mod[layer].obs.get("mapped_fraction")
    if mf is not None and mf.notna().any():
        res.caveats.append("Profiles are relative to the reads assigned to these genomes only; the genomes recruit "
                           + ", ".join(f"{k} {v:.1%}" for k, v in mf.dropna().items()) + " of the reads.")
    if group:
        g = _group_series(mdata, rel.index, group)
        order = natural_sorted(g.unique())
        mean = rel.loc[g.index].groupby(g).mean().T[order]
        se = rel.loc[g.index].groupby(g).sem().T[order]
        res.tables["group_mean"] = mean
        res.tables["group_se"] = se
        res.figures["group_heatmap"] = plots.heatmap((mean.loc[keep] * 100).round(2), f"{layer}: mean relative abundance (%) by {group}",
                                                     colorscale="YlGnBu")
    dom = keep[0] if keep else top.index[0]
    res.summary.append(f"Most abundant {rank or 'feature'}: {dom} (mean {top[dom]:.1%}); top {len(keep)} cover "
                       f"{rel[keep].sum(axis=1).mean():.1%} of each sample on average.")
    if UNASSIGNED in rel.columns:
        res.summary.append(f"Unassigned (no assignment below domain): mean {rel[UNASSIGNED].mean():.1%}.")
    return res


# -------------------------------------------------------- differential abundance
def _differential_within(df, g, blocks, levels, group, strata, method, rank, alpha, permutations, seed, res,
                         min_prevalence=0.1):
    """Differential abundance for a group that changes within blocks (D-031): per feature, a
    permutation test within blocks on block-centred values; pairwise the same on two levels.
    Only the samples of blocks with two or more levels are used, and features are filtered by
    prevalence again on those samples (ST-016 G2); group means are of those samples (G3)."""
    from . import informative_blocks, permutations_for, within_block_test
    inf = informative_blocks(g.loc[df.index].to_numpy(), blocks.loc[df.index].to_numpy())
    if not inf.any():
        raise Skip(f"no {strata} has samples in two or more {group} groups")
    df = df.loc[inf]
    df = df.loc[:, (df > 0).mean() >= max(min_prevalence, 1e-12)]
    rel = relative(df)
    data = clr(df) if method == "clr" else rel
    keep = data.columns[data.nunique() > 1]
    data, gv, bv = data[keep], g.loc[data.index], blocks.loc[data.index]
    n_perm = permutations_for(len(keep), permutations, alpha)
    out = within_block_test(data.to_numpy(), gv.to_numpy(), bv.to_numpy(), n_perm, seed)
    res.params["permutations_used"] = n_perm
    mu = out["means"]
    tab = pd.DataFrame({"feature": keep, "pseudo_F": out["F"], "p": out["p"],
                        "enriched_in": [str(mu[j].idxmax()) for j in range(len(keep))]})
    for lv in out["levels"]:
        tab[f"within_{strata}_difference_{lv}"] = mu.loc[lv].to_numpy()
        tab[f"mean_{lv}"] = rel.loc[gv.index[gv == lv], keep].mean().to_numpy()   # tested samples only
    tab = tab.dropna(subset=["p"])
    tab["q_bh"] = bh(tab["p"])
    # ST-017 G1: permutation p-values carry Monte-Carlo error; where it could move a feature across the BH line,
    # say so instead of letting the seed decide silently
    se = np.sqrt(tab["p"] * (1 - tab["p"]) / (n_perm + 1))
    q_lo = pd.Series(bh((tab["p"] - 2 * se).clip(lower=1 / (n_perm + 1))), index=tab.index)
    q_hi = pd.Series(bh((tab["p"] + 2 * se).clip(upper=1)), index=tab.index)
    tab["near_threshold"] = (q_lo < alpha) & (q_hi >= alpha)
    tab = tab.sort_values("p")
    res.tables["within_block"] = tab
    sig = list(tab.loc[tab["q_bh"] < alpha, "feature"])
    pair = []
    for a, b in itertools.combinations(out["levels"], 2):
        if not sig:
            break
        m = gv.isin([a, b])
        po = within_block_test(data.loc[m, sig].to_numpy(), gv[m].to_numpy(), bv[m].to_numpy(),
                               permutations_for(len(sig), permutations, alpha), seed)
        if po["n_blocks"] == 0:
            continue
        for j, f in enumerate(sig):
            pair.append({"feature": f, "comparison": f"{a} vs {b}", "n_blocks": po["n_blocks"],
                         "within_difference": po["means"].loc[b, j] - po["means"].loc[a, j], "p": po["p"][j]})
    if pair:
        pt = pd.DataFrame(pair)
        pt["q_bh"] = bh(pt["p"])
        res.tables["pairwise"] = pt
    scale = "CLR" if method == "clr" else "relative abundance"
    n_near = int(tab.loc[tab["q_bh"] < alpha, "near_threshold"].sum()) if len(sig) else 0
    res.summary.append(f"{len(sig)} of {len(tab)} {rank or 'features'} change between {group} groups within {strata} "
                       f"({out['n_blocks']} {strata}s with samples in two or more groups, {out['n_samples']} samples; "
                       f"permutation test within {strata} on {scale}, BH q < {alpha}).")
    if n_near or tab["near_threshold"].any():
        res.summary.append(f"{int(tab['near_threshold'].sum())} feature(s) lie within the permutation error of the q < {alpha} "
                           f"line ('near_threshold'): whether they pass can change with the random seed.")
    if sig:
        top = tab.head(5)
        res.summary.append("Strongest: " + ", ".join(f"{r.feature} (higher in {r.enriched_in})" for r in top.itertuples()) + ".")
    res.caveats.append(f"Each {strata} is compared with itself: differences between {strata}s do not enter, and {strata}s "
                       f"sampled in only one {group} group are not used. 'within_{strata}_difference_<group>' is the mean "
                       f"deviation of that group from the {strata}'s own average.")
    res.caveats.append(f"{n_perm} permutations (raised from {permutations} when needed so that the smallest possible "
                       f"p-value can pass the correction for {len(keep)} tests); with few {strata}s the number of distinct "
                       f"permutations may be smaller. Features are those present in ≥ {min_prevalence:.0%} of the tested "
                       f"samples; group means are of the tested samples.")
    res.caveats.append("Features that co-vary (e.g. pathways of the same taxa) pass or fail together, so significant "
                       "features are not independent findings.")
    return res


def differential(mdata, layer: str, group: str, rank: str | None = "genus", method: str = "kruskal",
                 min_prevalence: float = 0.1, alpha: float = 0.05, strata: str | None = None,
                 permutations: int = 999, seed: int = 42) -> Result:
    """method: 'kruskal' (KW + pairwise Wilcoxon on relative abundance, as MetaXplore/microeco),
    'clr' (same tests on CLR values; compositionally aware), 'ancombc' (scikit-bio ANCOM-BC)."""
    df = filter_features(drop_unassigned(aggregate(mdata, layer, rank)), min_prevalence=min_prevalence)
    g, levels = _groups_or_skip(mdata, df.index, group)
    df = df.loc[g.index]
    res = Result("differential", f"Differential abundance: {layer} by {group} ({method})",
                 params={"layer": layer, "group": group, "rank": rank, "method": method, "min_prevalence": min_prevalence})
    c = many_groups_caveat(len(levels), group)
    if c:
        res.caveats.append(c)
    df, g, blocks = _per_block(mdata, df, g, group, strata, res)
    if blocks is not None and method != "ancombc":
        return _differential_within(df, g, blocks, levels, group, strata, method, rank, alpha, permutations, seed, res,
                                    min_prevalence)
    if blocks is not None:
        res.caveats.append(f"'{group}' varies within {strata}; ANCOM-BC treats repeated samples as independent, so "
                           f"p-values are too small. Use the kruskal or clr method, which test within {strata}.")
    if method == "ancombc":
        from skbio.stats.composition import ancombc
        counts = df.fillna(0).clip(lower=0) + 1
        meta = pd.DataFrame({group: g.values}, index=df.index)
        out = ancombc(counts, meta, group, grouping=group if len(levels) >= 3 else None, p_adjust="bh", alpha=alpha)
        tab = out.result if hasattr(out, "result") else out
        tab = tab.reset_index() if not isinstance(tab.index, pd.RangeIndex) else tab
        res.tables["ancombc"] = tab
        if len(levels) >= 3 and hasattr(out, "global_test"):
            try:
                gt = out.global_test()
                res.tables["ancombc_global"] = gt.reset_index() if not isinstance(gt.index, pd.RangeIndex) else gt
            except Exception as exc:  # noqa: BLE001
                res.caveats.append(f"ANCOM-BC global test failed: {exc}")
        res.caveats.append("ANCOM-BC run with pseudocount 1; log fold changes are relative to the reference (first) group.")
        terms = tab[tab.get("Covariate", pd.Series("", index=tab.index)) != "Intercept"]
        if "Signif" in terms.columns:
            nsig = terms.loc[terms["Signif"].astype(bool), "FeatureID"].nunique()
            res.summary.append(f"ANCOM-BC: {nsig} of {terms['FeatureID'].nunique()} {rank or 'features'} differ from the reference "
                               f"group ({levels[0]}) in at least one comparison (q < {alpha}).")
        return res
    rel = relative(df)
    data = clr(df) if method == "clr" else rel
    gv = g.loc[data.index].to_numpy()
    masks = {lv: gv == lv for lv in levels}
    means = pd.DataFrame({f"mean_{lv}": rel.to_numpy()[masks[lv]].mean(axis=0) for lv in levels}, index=rel.columns)
    D = data.to_numpy()
    rows = []
    for j, f in enumerate(data.columns):
        col = D[:, j]
        if np.unique(col).size <= 1:
            continue
        try:
            st, p = stats.kruskal(*[col[masks[lv]] for lv in levels])
        except ValueError:
            continue
        m = means.loc[f]
        rows.append({"feature": f, "H": st, "p": p, "enriched_in": str(m.idxmax()).replace("mean_", ""), **m.to_dict()})
    tab = pd.DataFrame(rows)
    if tab.empty:
        res.caveats.append("No testable features.")
        return res
    tab["q_bh"] = bh(tab["p"])
    tab = tab.sort_values("p")
    pair = []
    sig_feats = list(tab.loc[tab["q_bh"] < alpha, "feature"])
    cols = {f: k for k, f in enumerate(data.columns)}
    for a, b in itertools.combinations(levels, 2):
        if not sig_feats:
            break
        ia, ib = masks[a], masks[b]
        mw = stats.mannwhitneyu(D[ia][:, [cols[f] for f in sig_feats]], D[ib][:, [cols[f] for f in sig_feats]], axis=0)
        ma, mb = means.loc[sig_feats, f"mean_{a}"].to_numpy(), means.loc[sig_feats, f"mean_{b}"].to_numpy()
        lfc = np.log2((mb + 1e-6) / (ma + 1e-6))
        for k, f in enumerate(sig_feats):
            pair.append({"feature": f, "comparison": f"{a} vs {b}", "U": mw.statistic[k], "p": mw.pvalue[k], "log2FC": lfc[k]})
    if pair:
        pt = pd.DataFrame(pair)
        pt["q_bh"] = bh(pt["p"])
        res.tables["pairwise"] = pt
    res.tables["kruskal"] = tab
    sig = tab[tab["q_bh"] < alpha]
    res.summary.append(f"{len(sig)} of {len(tab)} {rank or 'features'} differ between {group} groups (Kruskal-Wallis, BH q < {alpha}).")
    if len(sig):
        show = sig.head(30)
        hm = rel[show["feature"]].groupby(g).mean().T[levels] * 100
        res.figures["significant_heatmap"] = plots.heatmap(hm.round(2), f"{layer}: significant {rank or 'features'} (mean %)", colorscale="YlGnBu")
    if method == "kruskal":
        res.caveats.append("Tests on relative abundances ignore compositionality; confirm key results with method 'clr' or 'ancombc'.")
    return res


# --------------------------------------------------------------------------- core
def core(mdata, layer: str, group: str | None = None, rank: str | None = "genus",
         prevalence: float = 0.8, abundance: float = 0.001) -> Result:
    rel = relative(drop_unassigned(aggregate(mdata, layer, rank)))
    if len(rel) < 3:
        raise Skip(f"{len(rel)} sample(s) in this layer; a core needs >= 3.")
    res = Result("core", f"Core {rank or 'features'}: {layer}", params={"layer": layer, "rank": rank, "prevalence": prevalence, "abundance": abundance})
    sets = {"all samples": rel.columns[((rel >= abundance).mean() >= prevalence)]}
    if group:
        g = _group_series(mdata, rel.index, group)
        for lv in natural_sorted(g.unique()):
            sub = rel.loc[g[g == lv].index]
            sets[lv] = sub.columns[((sub >= abundance).mean() >= prevalence)]
    allf = sorted(set().union(*[set(s) for s in sets.values()]))
    member = pd.DataFrame({k: [f in set(v) for f in allf] for k, v in sets.items()}, index=allf)
    member["mean_relative_abundance"] = rel[allf].mean() if allf else []
    res.tables["core_membership"] = member
    if group and len(sets) > 2:
        grp_cols = [k for k in sets if k != "all samples"]
        combos = member[grp_cols].apply(lambda r: " & ".join([c for c in grp_cols if r[c]]) or "none", axis=1)
        up = combos.value_counts().rename_axis("groups").reset_index(name="n_features")
        res.tables["core_intersections"] = up
        res.figures["core_upset"] = plots.bar(up, "n_features", "groups", None, f"{layer}: core {rank} shared between {group} groups")
    res.summary.append(f"{len(sets['all samples'])} {rank or 'features'} are core across all samples "
                       f"(>= {abundance:.2%} in >= {prevalence:.0%} of samples).")
    return res


# ------------------------------------------------------------------ biomarkers
def lefse(mdata, layer: str, group: str, rank: str | None = "genus", lda_threshold: float = 2.0,
          alpha: float = 0.05, min_prevalence: float = 0.1, strata: str | None = None) -> Result:
    """LEfSe-style biomarkers: Kruskal-Wallis across classes, pairwise Wilcoxon
    consistency, then an LDA effect size on relative abundances scaled to 1e6
    (log10 score as in Segata et al. 2011). No subclass step, no bootstrap."""
    from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
    df = filter_features(drop_unassigned(aggregate(mdata, layer, rank)), min_prevalence=min_prevalence)
    g, levels = _groups_or_skip(mdata, df.index, group)
    res = Result("lefse", f"LEfSe-style biomarkers: {layer} by {group}",
                 params={"layer": layer, "group": group, "rank": rank, "lda_threshold": lda_threshold})
    df, g, blocks = _per_block(mdata, df.loc[g.index], g, group, strata, res)
    if blocks is not None:
        res.caveats.append(f"'{group}' varies within {strata}; LEfSe treats repeated samples as independent, so its "
                           f"p-values are too small. Differential abundance tests within {strata} (D-031).")
    rel = relative(df) * 1e6
    cand = []
    for f in rel.columns:
        vals = [rel.loc[g == lv, f] for lv in levels]
        try:
            p = stats.kruskal(*vals).pvalue
        except ValueError:
            continue
        if p >= alpha:
            continue
        means = {lv: rel.loc[g == lv, f].mean() for lv in levels}
        top = max(means, key=means.get)
        ok = all(stats.mannwhitneyu(rel.loc[g == top, f], rel.loc[g == o, f]).pvalue < alpha for o in levels if o != top)
        if ok:
            cand.append((f, top, p))
    if not cand:
        res.summary.append("No biomarkers passed the Kruskal-Wallis and Wilcoxon filters.")
        return res
    feats = [c[0] for c in cand]
    X = np.log10(rel[feats] + 1)
    lda = LinearDiscriminantAnalysis(n_components=1)
    try:
        lda.fit(X, g)
        w = np.abs(lda.scalings_[:, 0])
        w = w / (np.sqrt((w ** 2).sum()) or 1)
    except Exception:  # noqa: BLE001  singular data: fall back to effect size only
        w = np.ones(len(feats))
    rows = []
    for (f, top, p), wi in zip(cand, w):
        means = rel.groupby(g)[f].mean()
        eff = max(abs(means[a] - means[b]) for a, b in itertools.combinations(levels, 2))
        score = np.log10(1 + (wi * eff + eff) / 2)
        rows.append({"feature": f, "class": top, "LDA_score": score, "p_kw": p})
    tab = pd.DataFrame(rows)
    tab = tab[tab["LDA_score"] >= lda_threshold].sort_values(["class", "LDA_score"], ascending=[True, False])
    res.tables["lefse"] = tab
    if len(tab):
        res.figures["lefse_lda"] = plots.bar(tab.sort_values("LDA_score"), "LDA_score", "feature", "class",
                                             f"{layer}: LDA scores (log10) by {group}")
    res.summary.append(f"{len(tab)} biomarker {rank or 'features'} with LDA >= {lda_threshold}.")
    res.caveats.append("LEfSe-style re-implementation; scores are comparable within this run, not to published LEfSe output.")
    return res
