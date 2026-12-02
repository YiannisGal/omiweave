"""Alpha and beta diversity (MetaXplore equivalents, extended)."""
from __future__ import annotations

import io
import itertools

import numpy as np
import pandas as pd
from scipy import stats

from . import Result, Skip, bh, many_groups_caveat, single_thread
from .. import plots
from ..model import layer_info, sample_table
from ..plots import natural_sorted
from ..preprocess import aggregate, clr, env_frame, is_count_layer, replicate_units, relative

ALPHA_METRICS = ["observed", "shannon", "simpson", "pielou_e", "chao1", "ace", "faith_pd"]


# ------------------------------------------------------------------------ alpha
def alpha_table(df: pd.DataFrame, counts: bool, tree_newick: str | None = None) -> pd.DataFrame:
    d = df.fillna(0).clip(lower=0)
    rel = relative(d)
    out = pd.DataFrame(index=d.index)
    out["observed"] = (d > 0).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        out["shannon"] = -(rel * np.log(rel.where(rel > 0))).sum(axis=1)
    out["simpson"] = 1 - (rel ** 2).sum(axis=1)
    out["pielou_e"] = out["shannon"] / np.log(out["observed"].where(out["observed"] > 1))
    if counts:
        from skbio.diversity import alpha_diversity
        ints = d.round().astype(int)
        for m in ["chao1", "ace"]:
            try:
                out[m] = alpha_diversity(m, ints.to_numpy(), ids=list(ints.index)).values
            except Exception:  # ACE fails with no rare taxa
                out[m] = np.nan
        if tree_newick:
            from skbio import TreeNode
            tree = TreeNode.read(io.StringIO(tree_newick))
            tips = {t.name for t in tree.tips()}
            cols = [c for c in ints.columns if c in tips]
            if cols:
                out["faith_pd"] = alpha_diversity("faith_pd", ints[cols].to_numpy(), ids=list(ints.index),
                                                  taxa=cols, tree=tree.shear(cols)).values
    return out


def group_tests(values: pd.DataFrame, groups: pd.Series) -> pd.DataFrame:
    """Kruskal-Wallis (and one-way ANOVA) per metric, then pairwise Mann-Whitney (BH)."""
    rows = []
    g = groups.loc[values.index].astype(str)
    levels = [lv for lv in natural_sorted(g) if (g == lv).sum() >= 2]
    for metric in values.columns:
        vals = [values.loc[g == lv, metric].dropna() for lv in levels]
        if len(vals) < 2 or any(len(v) < 2 for v in vals):
            continue
        if pd.concat(vals).nunique() <= 1:     # constant metric: no test (scipy < 1.16 raises here)
            continue
        kw = stats.kruskal(*vals)
        an = stats.f_oneway(*vals)
        rows.append({"metric": metric, "comparison": "all groups", "test": "Kruskal-Wallis", "statistic": kw.statistic, "p": kw.pvalue})
        rows.append({"metric": metric, "comparison": "all groups", "test": "ANOVA", "statistic": an.statistic, "p": an.pvalue})
        pair = []
        for a, b in itertools.combinations(levels, 2):
            mw = stats.mannwhitneyu(values.loc[g == a, metric].dropna(), values.loc[g == b, metric].dropna())
            pair.append({"metric": metric, "comparison": f"{a} vs {b}", "test": "Mann-Whitney", "statistic": mw.statistic, "p": mw.pvalue})
        q = bh([p["p"] for p in pair])
        for p, qq in zip(pair, q):
            p["q_bh"] = qq
        rows += pair
    return pd.DataFrame(rows)


def _alpha_within(tab: pd.DataFrame, g: pd.Series, blocks: pd.Series, strata: str, permutations: int = 999):
    from . import within_block_test
    cols = [c for c in tab.columns if tab[c].notna().all() and tab[c].nunique() > 1]
    if not cols:
        return None
    out = within_block_test(tab[cols].to_numpy(), g.loc[tab.index].to_numpy(), blocks.loc[tab.index].to_numpy(),
                            permutations)
    if out["n_blocks"] == 0:
        return None
    t = pd.DataFrame({"metric": cols, "test": f"permutation within {strata}", "pseudo_F": out["F"], "p": out["p"],
                      f"n_{strata}": out["n_blocks"], "n_samples": out["n_samples"]})
    for lv in out["levels"]:
        t[f"within_difference_{lv}"] = out["means"].loc[lv].to_numpy()
    return t


def alpha(mdata, layer: str, group: str | None = None, env: list[str] | None = None, rank: str | None = None,
          env_unit: str = "auto", strata: str | None = None) -> Result:
    df = aggregate(mdata, layer, rank)
    counts = is_count_layer(mdata, layer) and not rank
    tree = mdata.mod[layer].uns.get("tree_newick") if not rank else None
    tab = alpha_table(df, counts, tree).dropna(axis=1, how="all")
    meta = sample_table(mdata).loc[tab.index]
    res = Result("alpha", f"Alpha diversity: {layer}", params={"layer": layer, "group": group, "rank": rank or "feature"})
    res.tables["alpha_diversity"] = tab.join(meta)
    if not counts:
        kind = layer_info(mdata, layer).get("kind")
        why = {"estimated_counts": " (Emu estimated counts are not integer read counts)",
               "spectral_counts": " (spectral counts are not sequencing reads)"}.get(kind, "")
        res.caveats.append(f"Chao1/ACE/Faith PD need integer read counts on unaggregated features; not computed for this layer{why}.")
    if layer_info(mdata, layer).get("kind") == "intensity":
        res.caveats.append("Diversity of proteomic intensities reflects detected proteins, not organisms.")
    if group:
        c = many_groups_caveat(meta[group].dropna().nunique(), group)
        if c:
            res.caveats.append(c)
        ttab, tg = tab, meta[group]
        if strata and strata in meta.columns and meta[strata].nunique() < len(meta):
            b = meta[strata].astype(str)
            if tg.groupby(b).nunique().max() <= 1:
                ttab, tg = tab.groupby(b).mean(), tg.groupby(b).first()
                res.caveats.append(f"Several samples per {strata}: group tests use the {len(ttab)} {strata} means of each "
                                   f"metric ({len(tab)} samples), because the {strata}s are the replicates.")
            else:
                within = _alpha_within(tab, tg, meta[strata], strata)
                if within is not None:
                    res.tables["within_block_tests"] = within
                    res.caveats.append(f"'{group}' varies within {strata}: 'within_block_tests' compares each {strata} with "
                                       f"itself (permutation within {strata}, D-031); the Kruskal-Wallis table treats "
                                       f"repeated samples as independent and is shown for reference only.")
        tests = group_tests(ttab, tg)
        res.tables["alpha_group_tests"] = tests
        long = tab.join(meta[[group]]).melt(id_vars=group, var_name="metric", value_name="value")
        res.figures["alpha_by_group"] = plots.boxplot(long, group, "value", f"{layer}: alpha diversity by {group}", facet="metric")
        kw = tests[(tests["test"] == "Kruskal-Wallis")] if len(tests) else tests
        for _, r in kw.iterrows():
            verdict = "differs" if r["p"] < 0.05 else "does not differ detectably"
            res.summary.append(f"{r['metric']}: {verdict} between {group} groups (Kruskal-Wallis p = {r['p']:.3g}).")
    if env:
        E = env_frame(meta, env)
        if len(E) >= 4:
            vals = tab.loc[E.index]
            units, how = replicate_units(meta, E, env_unit, prefer=[group] if group else None)
            if units is not None:
                vals, E = vals.groupby(units).mean(), E.groupby(units).mean()
                res.caveats.append(f"Alpha vs environment: {how}; correlations use the {len(E)} per-unit means of each "
                                   f"metric, because replicates are not independent observations of the environment (D-015).")
            elif "identical" in how:
                res.caveats.append("Alpha vs environment: " + how + ".")
            rows = []
            for e in E.columns:
                for m in vals.columns:
                    ok = vals[m].notna()
                    if ok.sum() >= 4:
                        rho, p = stats.spearmanr(vals.loc[ok, m], E.loc[ok.index[ok], e])
                        rows.append({"metric": m, "variable": e, "spearman_rho": rho, "p": p, "n": int(ok.sum())})
            if rows:
                cor = pd.DataFrame(rows)
                cor["q_bh"] = bh(cor["p"])
                res.tables["alpha_env_correlation"] = cor
                res.figures["alpha_env_heatmap"] = plots.heatmap(cor.pivot(index="metric", columns="variable", values="spearman_rho"),
                                                                 f"{layer}: Spearman rho, alpha vs environment (n = {len(E)})", zmid=0)
    return res


# ------------------------------------------------------------------------- beta
def distance_matrix(df: pd.DataFrame, metric: str, tree_newick: str | None = None, kind: str = "counts"):
    from skbio import DistanceMatrix
    from scipy.spatial.distance import pdist, squareform
    if metric == "euclidean":
        d = df.fillna(0)
        m = squareform(pdist(d.to_numpy(), "euclidean"))
        return DistanceMatrix((m + m.T) / 2, list(d.index))
    d = df.fillna(0).clip(lower=0)
    d = d.loc[d.sum(axis=1) > 0]
    ids = list(d.index)
    if metric == "braycurtis":
        m = squareform(pdist(relative(d).to_numpy(), "braycurtis"))
    elif metric == "jaccard":
        m = squareform(pdist((d > 0).to_numpy(), "jaccard"))
    elif metric == "aitchison":
        m = squareform(pdist(clr(d).to_numpy(), "euclidean"))
    elif metric in {"weighted_unifrac", "unweighted_unifrac"}:
        from skbio import TreeNode
        from skbio.diversity import beta_diversity
        if not tree_newick:
            raise ValueError("UniFrac needs a tree for this layer")
        tree = TreeNode.read(io.StringIO(tree_newick))
        tips = {t.name for t in tree.tips()}
        cols = [c for c in d.columns if c in tips]
        ints = d[cols] if kind == "counts" else relative(d[cols]) * 1e6
        dm = beta_diversity(metric, ints.round().astype(int).to_numpy(), ids=ids, taxa=cols, tree=tree.shear(cols))
        return dm
    else:
        raise ValueError(f"unknown beta metric '{metric}'")
    m = np.nan_to_num(m)
    return DistanceMatrix((m + m.T) / 2, ids)


def pcoa_scores(dm, n: int = 3):
    from skbio.stats.ordination import pcoa
    o = pcoa(dm, dimensions=n)
    sc = o.samples.copy()
    sc.index = list(dm.ids)
    expl = o.proportion_explained.to_numpy()[:n]
    return sc, expl


def nmds_scores(dm, seed: int = 42):
    from sklearn.manifold import MDS
    m = MDS(n_components=2, metric=False, dissimilarity="precomputed", random_state=seed, n_init=4, normalized_stress="auto")
    sc = m.fit_transform(dm.data)
    return pd.DataFrame(sc, index=list(dm.ids), columns=["NMDS1", "NMDS2"]), float(m.stress_)


def beta(mdata, layer: str, metrics: list[str] | None = None, group: str | None = None,
         permutations: int = 999, rank: str | None = None, seed: int = 42, strata: str | None = None) -> Result:
    info = layer_info(mdata, layer)
    df = aggregate(mdata, layer, rank)
    tree = mdata.mod[layer].uns.get("tree_newick") if not rank else None
    metrics = list(metrics or ["braycurtis", "jaccard", "aitchison"])
    if tree and not rank:
        metrics += [m for m in ["weighted_unifrac", "unweighted_unifrac"] if m not in metrics]
    meta = sample_table(mdata)
    if len(df) < 3:
        raise Skip(f"{len(df)} sample(s) in this layer; ordination and PERMANOVA need >= 3.")
    res = Result("beta", f"Beta diversity: {layer}", params={"layer": layer, "metrics": metrics, "group": group,
                                                            "permutations": permutations, "rank": rank or "feature"})
    if group:
        c = many_groups_caveat(meta.loc[df.index, group].dropna().nunique(), group)
        if c:
            res.caveats.append(c)
    intensity = info.get("kind") == "intensity"
    if intensity:
        metrics = ["euclidean" if m == "aitchison" else m for m in metrics]
        res.caveats.append("Proteomic intensities: 'euclidean' = Euclidean distance on median-centred log2 intensities (missing = 0).")
    tests = []
    for metric in metrics:
        try:
            data = df
            if intensity and metric == "euclidean":
                from ..preprocess import log_intensity
                data = log_intensity(df).fillna(0)
            dm = distance_matrix(data, metric, tree, info.get("kind", "counts"))
            dm = dm.filter(sorted(dm.ids))   # canonical order: seeded permutations reproducible across projects (ST-003 D5)
        except Exception as exc:  # noqa: BLE001
            res.caveats.append(f"{metric}: not computed ({exc})")
            continue
        res.tables[f"distance_{metric}"] = pd.DataFrame(dm.data, index=dm.ids, columns=dm.ids)
        sc, expl = pcoa_scores(dm)
        sc.columns = [f"PC{i + 1}" for i in range(sc.shape[1])]
        res.tables[f"pcoa_{metric}"] = sc
        colour = meta.loc[sc.index, group] if group else None
        res.figures[f"pcoa_{metric}"] = plots.ordination(sc, colour, f"{layer}: PCoA ({metric})",
                                                         labels=(f"PC1 ({expl[0]:.1%})", f"PC2 ({expl[1]:.1%})"))
        if group:
            g = meta.loc[list(dm.ids), group].astype(str)
            ok = g.groupby(g).transform("size") >= 2
            if g[ok].nunique() >= 2:
                dms = dm.filter(list(g[ok].index))
                stv = meta.loc[list(dms.ids), strata].astype(str).to_numpy() if strata else None
                pm = permanova_test(dms, g[ok].to_numpy(), permutations=permutations, seed=seed, strata=stv)
                try:
                    pdp = permdisp_test(dms, g[ok].to_numpy(), permutations=permutations, seed=seed, strata=stv,
                                        dimensions=max(1, min(10, len(dms.ids) - 2)))
                except Exception:  # noqa: BLE001
                    pdp = {"p": float("nan")}
                tests.append({"metric": metric, "comparison": "all groups", "pseudo_F": pm["F"],
                              "R2": pm["R2"], "p_permanova": pm["p"], "p_permdisp": pdp["p"],
                              "distinct_splits": pm["distinct_splits"], "permutation": pm["permutation"],
                              "n_blocks": pm["n_blocks"], "informative_blocks": pm["informative_blocks"]})
                pair = []
                for a, b in itertools.combinations(natural_sorted(g[ok].unique()), 2):
                    ids = list(g[ok][g[ok].isin([a, b])].index)
                    sub = dm.filter(ids)
                    pp = permanova_test(sub, g[ids].to_numpy(), permutations=permutations, seed=seed,
                                        strata=meta.loc[ids, strata].astype(str).to_numpy() if strata else None)
                    pair.append({"metric": metric, "comparison": f"{a} vs {b}", "pseudo_F": pp["F"],
                                 "R2": pp["R2"], "p_permanova": pp["p"], "distinct_splits": pp["distinct_splits"],
                                 "permutation": pp["permutation"], "n_blocks": pp["n_blocks"],
                                 "informative_blocks": pp["informative_blocks"]})
                for p, q in zip(pair, bh([p["p_permanova"] for p in pair])):
                    p["q_bh"] = q
                tests += pair
    if strata:
        if strata not in meta.columns:
            raise ValueError(f"strata column '{strata}' not in the sample table")
        res.params["strata"] = strata
    if tests:
        t = pd.DataFrame(tests)
        res.tables["permanova"] = t
        if strata:
            top = t[t["comparison"] == "all groups"]
            whole = (top["permutation"] == "whole strata").any()
            msg = (f"Samples are blocked by '{strata}': PERMANOVA and PERMDISP permute "
                   + ("whole blocks (the group is constant within a block, so the blocks are the replicates)." if whole else
                      "labels within blocks."))
            if not whole and len(top) and (top["informative_blocks"] < 0.5 * top["n_blocks"]).any():
                ib, nb = int(top["informative_blocks"].min()), int(top["n_blocks"].max())
                msg += f" Only {ib} of {nb} blocks contain more than one group, so the test rests on those {ib} blocks."
            res.caveats.append(msg)
        few = t[t["distinct_splits"].notna() & (t["distinct_splits"] < permutations + 1)]
        if len(few):
            k = int(few["distinct_splits"].min())
            res.caveats.append(f"Small groups: some comparisons have only {k} distinct ways to split the samples, so their "
                               f"permutation p-value cannot fall below about {1 / k:.3f} whatever the number of permutations "
                               f"(column distinct_splits).")
        for _, r in t[t["comparison"] == "all groups"].iterrows():
            disp = " Group dispersions also differ (PERMDISP p < 0.05), so part of the effect may be spread rather than location." if r["p_permdisp"] < 0.05 else ""
            res.summary.append(f"{r['metric']}: {group} explains {r['R2']:.1%} of variation (PERMANOVA F = {r['pseudo_F']:.2f}, p = {r['p_permanova']:.3g}).{disp}")
    if "braycurtis" in metrics and len(df) >= 4:
        try:
            dm = distance_matrix(df, "braycurtis")
            sc, stress = nmds_scores(dm, seed)
            res.tables["nmds_braycurtis"] = sc
            res.figures["nmds_braycurtis"] = plots.ordination(sc, meta.loc[sc.index, group] if group else None,
                                                              f"{layer}: NMDS (Bray-Curtis), stress = {stress:.3f}", labels=("NMDS1", "NMDS2"))
        except Exception as exc:  # noqa: BLE001
            res.caveats.append(f"NMDS failed: {exc}")
    return res


def _n_distinct_splits(grouping) -> float:
    """Number of distinct partitions of the samples into groups of the observed sizes
    (relabelling groups of equal size gives the same partition and the same pseudo-F)."""
    from collections import Counter
    from math import factorial, lgamma, exp
    sizes = list(Counter(grouping).values())
    logn = lgamma(sum(sizes) + 1) - sum(lgamma(s + 1) for s in sizes) - sum(lgamma(c + 1) for c in Counter(sizes).values())
    return float(round(exp(logn))) if logn < 28 else float("nan")   # NaN = more than ~1e12 (not limiting)


def _strata_scheme(codes: np.ndarray, strata: np.ndarray | None) -> str:
    if strata is None:
        return "free"
    const = all(len(set(codes[strata == b])) == 1 for b in np.unique(strata))
    return "whole strata" if const else "within strata"


def _permute(codes: np.ndarray, strata: np.ndarray | None, scheme: str, rng) -> np.ndarray:
    if scheme == "free":
        return rng.permutation(codes)
    out = codes.copy()
    blocks = np.unique(strata)
    if scheme == "whole strata":                      # each block keeps one label; labels shuffled between blocks
        lab = np.array([codes[strata == b][0] for b in blocks])
        new = dict(zip(blocks, rng.permutation(lab)))
        return np.array([new[b] for b in strata])
    for b in blocks:                                  # labels shuffled inside each block
        idx = np.where(strata == b)[0]
        out[idx] = codes[idx][rng.permutation(len(idx))]
    return out


def permanova_test(dm, grouping, permutations: int = 999, seed: int = 42, strata=None) -> dict:
    """PERMANOVA (Anderson 2001) on a distance matrix: pseudo-F, R², permutation p.
    Deterministic for a given seed and sample order, independent of thread count: a
    permuted pseudo-F counts as >= the observed one within a relative tolerance of 1e-9, so
    exact ties are always counted (ST-005 N1). Without strata it matches scikit-bio's
    single-threaded p-value.
    strata: block label per sample (subject, core, site) for repeated or nested samples. If the
    grouping is constant within every block, labels are permuted between whole blocks (the
    blocks are the replicates); otherwise they are permuted within blocks."""
    d2 = np.asarray(dm.data, dtype=float) ** 2
    labels = np.asarray(grouping)
    _, codes = np.unique(labels, return_inverse=True)
    st = None if strata is None else np.asarray(strata).astype(str)
    scheme = _strata_scheme(codes, st)
    n, k = len(codes), int(codes.max()) + 1
    sst = d2.sum() / (2 * n)

    def ssw(c):
        G = np.zeros((n, k))
        G[np.arange(n), c] = 1.0
        within = np.einsum("ig,ij,jg->g", G, d2, G)          # sum of d² within each group (both triangles)
        return float((within / (2 * G.sum(axis=0))).sum())

    def fstat(w):
        return ((sst - w) / (k - 1)) / (w / (n - k)) if w > 0 else np.inf

    w_obs = ssw(codes)
    f_obs = fstat(w_obs)
    rng = np.random.default_rng(seed)
    ge = 1
    for _ in range(permutations):
        ge += fstat(ssw(_permute(codes, st, scheme, rng))) >= f_obs * (1 - 1e-9)
    if scheme == "whole strata":
        splits = _n_distinct_splits([labels[st == b][0] for b in np.unique(st)])
    elif scheme == "within strata":
        from math import exp, lgamma
        logn = sum(lgamma((st == b).sum() + 1) - sum(lgamma(c + 1) for c in np.unique(labels[st == b], return_counts=True)[1])
                   for b in np.unique(st))
        splits = float(round(exp(logn))) if logn < 28 else float("nan")
    else:
        splits = _n_distinct_splits(labels)
    if st is None:
        nb = ib = n
    else:
        blocks = np.unique(st)
        nb = len(blocks)
        ib = nb if scheme == "whole strata" else int(sum(len(set(codes[st == b])) > 1 for b in blocks))
    return {"F": float(f_obs), "R2": float(1 - w_obs / sst) if sst > 0 else float("nan"),
            "p": ge / (permutations + 1), "distinct_splits": splits, "permutation": scheme,
            "n_blocks": int(nb), "informative_blocks": int(ib)}


def _spatial_median(P: np.ndarray, iters: int = 200, tol: float = 1e-9) -> np.ndarray:
    """Weiszfeld algorithm: point minimising the sum of Euclidean distances."""
    y = P.mean(0)
    for _ in range(iters):
        d = np.linalg.norm(P - y, axis=1)
        if (d < tol).any():
            return y
        w = 1 / d
        y_new = (P * w[:, None]).sum(0) / w.sum()
        if np.linalg.norm(y_new - y) < tol:
            return y_new
        y = y_new
    return y


def permdisp_test(dm, grouping, permutations: int = 999, seed: int = 42, strata=None, dimensions: int = 10) -> dict:
    """PERMDISP (Anderson 2006): distances of samples to their group's spatial median in PCoA space
    (first `dimensions` positive axes), compared between groups with an ANOVA F; permutation p with
    the same block scheme as permanova_test (deterministic, thread-independent)."""
    from skbio.stats.ordination import pcoa
    labels = np.asarray(grouping)
    _, codes = np.unique(labels, return_inverse=True)
    k = int(codes.max()) + 1
    o = pcoa(dm)
    keep = np.where(o.eigvals.to_numpy() > 1e-10)[0][:dimensions]
    P = o.samples.to_numpy()[:, keep]
    z = np.zeros(len(codes))
    for g in range(k):
        idx = codes == g
        z[idx] = np.linalg.norm(P[idx] - _spatial_median(P[idx]), axis=1)

    def fstat(c):
        n = len(c)
        mean = z.mean()
        ssb = sum((c == g).sum() * (z[c == g].mean() - mean) ** 2 for g in range(k) if (c == g).any())
        ssw = sum(((z[c == g] - z[c == g].mean()) ** 2).sum() for g in range(k) if (c == g).any())
        return (ssb / (k - 1)) / (ssw / (n - k)) if ssw > 0 else np.inf
    st = None if strata is None else np.asarray(strata).astype(str)
    scheme = _strata_scheme(codes, st)
    f_obs = fstat(codes)
    rng = np.random.default_rng(seed)
    ge = 1 + sum(fstat(_permute(codes, st, scheme, rng)) >= f_obs * (1 - 1e-9) for _ in range(permutations))
    return {"F": float(f_obs), "p": ge / (permutations + 1), "permutation": scheme}


def _permanova_r2(dm, grouping) -> float:
    return permanova_test(dm, grouping, permutations=0)["R2"]


# ------------------------------------------------------------- reference distance
def _reference_mask(meta: pd.DataFrame, reference: dict) -> tuple[pd.Series, str]:
    """reference: {column: value or [values], ...} (all conditions must hold); keys 'name',
    'subject', 'metric', 'percentile' are options, not conditions."""
    opts = {"name", "subject", "metric", "percentile"}
    conds = {k: v for k, v in reference.items() if k not in opts}
    if not conds:
        raise ValueError("reference needs at least one condition, e.g. {slice: '0-5'} or {diagnosis: nonIBD}")
    mask = pd.Series(True, index=meta.index)
    for col, val in conds.items():
        if col not in meta.columns:
            raise ValueError(f"reference column '{col}' not in the sample table")
        vals = [str(v) for v in (val if isinstance(val, list) else [val])]
        mask &= meta[col].astype(str).isin(vals)
    desc = " and ".join(f"{c} = {', '.join(map(str, v if isinstance(v, list) else [v]))}" for c, v in conds.items())
    return mask, desc


def reference_distance(mdata, layer: str, reference: dict, rank: str | None = "genus", metric: str = "braycurtis",
                       subject: str | None = None, percentile: float = 90, group: str | None = None,
                       env: list[str] | None = None, env_unit: str = "auto") -> Result:
    """Distance of every sample to a reference state (e.g. surface sediment, unimpacted sites,
    healthy controls, time zero). Score = median distance to the reference samples, excluding the
    sample itself and samples of the same `subject` (site, participant). Samples above the
    `percentile` of the reference samples' own scores are flagged as outside the reference range.
    This is the dysbiosis score of Lloyd-Price et al. 2019 (Bray-Curtis, 90th percentile) in a
    general form."""
    from scipy.stats import spearmanr
    from ..preprocess import env_frame, replicate_units
    name = reference.get("name") or "reference"
    subject = reference.get("subject", subject)
    metric = reference.get("metric", metric)
    percentile = float(reference.get("percentile", percentile))
    df = aggregate(mdata, layer, rank)
    meta = sample_table(mdata)
    mask, desc = _reference_mask(meta.loc[df.index], reference)
    dm = distance_matrix(df, metric)
    dm = dm.filter(sorted(dm.ids))
    ids = list(dm.ids)
    ref = [i for i in ids if mask.get(i, False)]
    if len(ref) < 3:
        raise Skip(f"{len(ref)} reference samples ({desc}) in this layer; need >= 3.")
    D = pd.DataFrame(dm.data, index=ids, columns=ids)
    subj = meta.loc[ids, subject].astype(str) if subject else pd.Series(ids, index=ids)
    scores = {}
    for i in ids:
        others = [r for r in ref if r != i and subj[r] != subj[i]]
        scores[i] = float(np.median(D.loc[i, others])) if others else np.nan
    sc = pd.Series(scores, name="score")
    thr = float(np.nanpercentile(sc[ref], percentile))
    tab = pd.DataFrame({"score": sc, "is_reference": [i in ref for i in ids], "outside_reference": sc > thr})
    tab = tab.join(meta.loc[ids, [c for c in [group, subject] if c]]) if (group or subject) else tab
    res = Result("reference_distance", f"Distance to reference ({name}: {desc}): {layer}",
                 params={"layer": layer, "reference": desc, "metric": metric, "percentile": percentile, "subject": subject,
                         "threshold": thr, "n_reference": len(ref)})
    res.tables["reference_distance"] = tab
    nonref = tab[~tab["is_reference"]]
    res.summary.append(f"Score = median {metric} distance to the {len(ref)} reference samples ({desc}). Threshold "
                       f"({percentile:g}th percentile of the reference samples' scores) = {thr:.3f}; {int(nonref['outside_reference'].sum())} "
                       f"of {len(nonref)} other samples lie outside the reference range.")
    if group and group in tab.columns:
        g = tab[group].astype(str)
        st_ = tab.groupby(g).agg(n=("score", "size"), mean_score=("score", "mean"), fraction_outside=("outside_reference", "mean"))
        st_ = st_.loc[natural_sorted(st_.index)]
        res.tables["by_group"] = st_
        long = tab.assign(**{group: g}).reset_index(names="sample")
        res.figures["score_by_group"] = plots.boxplot(long, group, "score", f"{layer}: distance to {name} by {group}")
        res.figures["score_by_group"].add_hline(y=thr, line_dash="dash", line_color="#888",
                                                annotation_text=f"{percentile:g}th pct of reference")
    if env:
        E = env_frame(meta.loc[ids], env)
        if len(E) >= 4:
            s = sc.loc[E.index]
            units, how = replicate_units(meta, E, env_unit, prefer=[group] if group else None)
            if units is not None:
                s, E = s.groupby(units).mean(), E.groupby(units).mean()
                res.caveats.append(f"Score vs environment: {how}; correlations use the {len(E)} per-unit mean scores.")
            rows = [{"variable": e, "spearman_rho": spearmanr(s, E[e])[0], "p": spearmanr(s, E[e])[1], "n": len(E)}
                    for e in E.columns]
            cor = pd.DataFrame(rows)
            cor["q_bh"] = bh(cor["p"])
            res.tables["score_env_correlation"] = cor
            best = cor.sort_values("p").iloc[0]
            res.summary.append(f"Score correlates most with {best['variable']} (Spearman rho = {best['spearman_rho']:.2f}, "
                               f"q = {best['q_bh']:.3g}, n = {int(best['n'])}).")
            x = E.columns[0] if E.shape[1] else None
            if x is not None:
                import plotly.express as px
                d = pd.DataFrame({x: E[x], "score": s}).reset_index(names="unit")
                fig = px.scatter(d, x=x, y="score", hover_name="unit")
                fig.add_hline(y=thr, line_dash="dash", line_color="#888")
                res.figures["score_vs_env"] = plots._style(fig, f"{layer}: distance to {name} vs {x}")
    res.caveats.append("The score depends on the reference chosen and on the distance metric; reference samples are scored "
                       "against the other reference samples, so their spread defines 'normal'.")
    if not subject:
        res.caveats.append("No subject/site column given: samples from the same subject or site as a reference sample count "
                           "as references for it (set reference.subject when samples are repeated measures).")
    return res
