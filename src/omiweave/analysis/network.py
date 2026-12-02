"""Association (co-occurrence) networks within one layer or across layers.

Methods (`method`):
  * spearman / pearson - correlation of CLR values (log-intensity for proteomics); BH-corrected
    p-values; edges with q < alpha and |r| >= min_abs_r. The usual microbial co-occurrence network.
  * proportionality    - rho_p (Lovell et al. 2015, Erb & Notredame 2016) on CLR values: a
    compositionally valid measure of features changing in proportion; edges with rho >= min_abs_r.
  * glasso             - sparse inverse covariance of the CLR values (graphical lasso, the
    SPIEC-EASI 'glasso' approach, Kurtz et al. 2015) with StARS stability selection (Liu et al.
    2010): edges are direct associations after accounting for all other features (partial
    correlations), not indirect ones through shared partners.
`condition_on`: environmental or design variables whose linear effect is removed from every
feature before the associations are computed (partial correlation), so that two taxa that both
just follow depth, pH or time are not linked.

Topology: modules (greedy modularity), degree, betweenness, closeness, within-module degree Zi
and participation coefficient Pi with the roles of Olesen et al. 2007 (module hub Zi > 2.5,
connector Pi > 0.62, network hub both, peripheral neither), and global properties compared with
Erdős–Rényi random networks of the same size. Module eigengenes (first principal component of each
module) are correlated with the environment.
"""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy import stats

from . import Result, Skip, bh
from .. import plots
from ..model import layer_info, sample_table
from ..preprocess import (aggregate, clr, drop_unassigned, env_frame, filter_features, log_intensity, relative,
                          replicate_units)
from ..taxonomy import RANKS

METHODS = ("spearman", "pearson", "proportionality", "glasso")


# ------------------------------------------------------------------- input matrix
def _block(mdata, lay: str, rank: str | None, min_prevalence: float, top_features: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Samples x features on a log-ratio scale, and an annotation table (layer, taxonomy, mean abundance)."""
    info = layer_info(mdata, lay)
    r = rank if info.get("feature_type") in {"taxon", "genome"} else None
    df = aggregate(mdata, lay, r)
    if info.get("kind") == "intensity":
        lg = log_intensity(df)
        lg = lg.loc[:, lg.notna().mean() >= max(min_prevalence, 0.5)]
        order = lg.mean().sort_values(ascending=False).index[:top_features]
        x = lg[order].fillna(lg[order].min().min())
        abund = df[order].mean()
    else:
        df = filter_features(drop_unassigned(df), min_prevalence=min_prevalence)
        if df.shape[1] < 3:
            raise Skip(f"{lay}: {df.shape[1]} features pass the prevalence filter ({min_prevalence:.0%}); need >= 3.")
        rel = relative(df)
        x_all = clr(df)                                    # CLR over all retained features (stable denominator)
        order = rel.mean().sort_values(ascending=False).index[:top_features]
        x = x_all[order]
        abund = rel[order].mean()
    ann = pd.DataFrame({"layer": lay, "feature": list(x.columns), "mean_abundance": abund.reindex(x.columns).to_numpy()})
    var = mdata.mod[lay].var
    if r and all(c in var.columns for c in RANKS):
        from ..taxonomy import label_at_rank
        for hi in ["phylum", "class"]:
            if RANKS.index(hi) < RANKS.index(r):
                lab = label_at_rank(var, r)
                hil = var[hi].groupby(lab.values).agg(lambda s: s.dropna().mode().iat[0] if s.notna().any() else None)
                ann[hi] = hil.reindex(x.columns).to_numpy()
    x.columns = [f"{lay}|{c}" for c in x.columns]
    ann.index = x.columns
    return x, ann


def _residualise(X: pd.DataFrame, Z: pd.DataFrame) -> pd.DataFrame:
    """Remove the linear effect of covariates Z (with intercept) from every column of X."""
    A = np.c_[np.ones(len(Z)), ((Z - Z.mean()) / Z.std().replace(0, 1)).to_numpy()]
    B, *_ = np.linalg.lstsq(A, X.to_numpy(), rcond=None)
    return pd.DataFrame(X.to_numpy() - A @ B, index=X.index, columns=X.columns)


# ---------------------------------------------------------------- associations
def _corr_edges(X: pd.DataFrame, method: str, n_cov: int) -> pd.DataFrame:
    """All feature pairs with r and a t-test p-value (df = n - 2 - number of covariates)."""
    A = X.to_numpy(float)
    A = (A - A.mean(0)) / np.where(A.std(0) > 0, A.std(0), 1)
    R = np.clip((A.T @ A) / len(A), -1, 1)
    dof = len(A) - 2 - n_cov
    iu = np.triu_indices(R.shape[0], 1)
    r = R[iu]
    with np.errstate(divide="ignore", invalid="ignore"):
        t = r * np.sqrt(dof / np.maximum(1 - r ** 2, 1e-300))
    p = 2 * stats.t.sf(np.abs(t), dof) if dof > 0 else np.full_like(r, np.nan)
    cols = np.asarray(X.columns)
    return pd.DataFrame({"source": cols[iu[0]], "target": cols[iu[1]], "weight": r, "p": p})


def _proportionality_edges(X: pd.DataFrame) -> pd.DataFrame:
    A = X.to_numpy(float)
    v = A.var(0, ddof=1)
    iu = np.triu_indices(A.shape[1], 1)
    vd = np.array([np.var(A[:, i] - A[:, j], ddof=1) for i, j in zip(*iu)])
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = 1 - vd / (v[iu[0]] + v[iu[1]])
    cols = np.asarray(X.columns)
    return pd.DataFrame({"source": cols[iu[0]], "target": cols[iu[1]], "weight": rho, "p": np.nan})


def _glasso_edges(X: pd.DataFrame, seed: int, n_lambda: int = 15, n_sub: int = 20, beta: float = 0.05) -> tuple[pd.DataFrame, dict]:
    """Graphical lasso with StARS: pick the sparsest-to-densest path point whose edge
    instability (mean 2θ(1-θ) over subsamples) stays <= beta; edges = non-zero partial correlations."""
    import warnings
    from sklearn.covariance import graphical_lasso
    from sklearn.exceptions import ConvergenceWarning
    A = X.to_numpy(float)
    A = (A - A.mean(0)) / np.where(A.std(0) > 0, A.std(0), 1)
    n, p = A.shape
    S = np.corrcoef(A, rowvar=False)
    lam_max = float(np.max(np.abs(S - np.eye(p))))
    lams = lam_max * np.logspace(0, np.log10(0.05), n_lambda)          # from empty to dense
    rng = np.random.default_rng(seed)
    b = int(10 * np.sqrt(n)) if n > 144 else int(0.8 * n)          # StARS subsample size, as in SpiecEasi
    subs = [rng.choice(n, b, replace=False) for _ in range(n_sub)]
    iu = np.triu_indices(p, 1)

    def fit(C, lam):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ConvergenceWarning)
            warnings.simplefilter("ignore", RuntimeWarning)
            try:
                _, P = graphical_lasso(C + 1e-6 * np.eye(p), alpha=lam, max_iter=200, tol=1e-3)
            except (FloatingPointError, ValueError):
                return None
        return P

    chosen, freq_at, inst = lams[0], np.zeros(len(iu[0])), []
    worst = 0.0
    for lam in lams:
        hits, ok = np.zeros(len(iu[0])), 0
        for sidx in subs:
            P = fit(np.corrcoef(A[sidx], rowvar=False), lam)
            if P is not None:
                hits += np.abs(P[iu]) > 1e-8
                ok += 1
        if ok == 0:
            break
        th = hits / ok
        d = float(np.mean(2 * th * (1 - th)))
        worst = max(worst, d)                                         # monotonised instability
        inst.append({"lambda": lam, "instability": d})
        if worst > beta:
            break
        chosen, freq_at = lam, th
    P = fit(S, chosen)
    if P is None:
        raise Skip("graphical lasso did not converge for these data")
    d = np.sqrt(np.diag(P))
    pc = -P / np.outer(d, d)
    cols = np.asarray(X.columns)
    e = pd.DataFrame({"source": cols[iu[0]], "target": cols[iu[1]], "weight": pc[iu], "p": np.nan, "stability": freq_at})
    return e[np.abs(e["weight"]) > 1e-8], {"lambda": float(chosen), "lambda_max": lam_max, "stars_path": inst,
                                             "subsample_size": b, "subsamples": n_sub}


# -------------------------------------------------------------------- topology
def _roles(G, module: dict) -> pd.DataFrame:
    """Within-module degree z-score Zi and participation coefficient Pi (Guimerà & Amaral 2005)."""
    rows = []
    kin = {n: sum(1 for m in G[n] if module[m] == module[n]) for n in G}
    by_mod: dict[int, list[int]] = {}
    for n in G:
        by_mod.setdefault(module[n], []).append(kin[n])
    for n in G:
        ks = np.array(by_mod[module[n]], float)
        sd = ks.std()
        z = (kin[n] - ks.mean()) / sd if sd > 0 else 0.0
        k = G.degree(n)
        counts: dict[int, int] = {}
        for m in G[n]:
            counts[module[m]] = counts.get(module[m], 0) + 1
        pi = 1 - sum((c / k) ** 2 for c in counts.values()) if k else 0.0
        role = ("network hub" if z > 2.5 and pi > 0.62 else "module hub" if z > 2.5 else
                "connector" if pi > 0.62 else "peripheral")
        rows.append({"node": n, "Zi": z, "Pi": pi, "role": role})
    return pd.DataFrame(rows).set_index("node")


def _random_graph(G, parts: dict | None, seed: int):
    """Random graph with the same nodes and edge count: Erdős–Rényi, or, for between-layer-only
    networks, a random k-partite graph with the same number of edges per layer pair (ST-008 G7)."""
    import networkx as nx
    nodes = list(G.nodes)
    if not parts:
        R = nx.gnm_random_graph(len(nodes), G.number_of_edges(), seed=seed)
        return nx.relabel_nodes(R, dict(enumerate(nodes)))
    rng = np.random.default_rng(seed)
    by = {}
    for n in nodes:
        by.setdefault(parts[n], []).append(n)
    R = nx.Graph()
    R.add_nodes_from(nodes)
    pair_m: dict[tuple, int] = {}
    for u, v in G.edges:
        key = tuple(sorted((parts[u], parts[v])))
        pair_m[key] = pair_m.get(key, 0) + 1
    for (la, lb), m in pair_m.items():
        A, B = by[la], by[lb]
        cand = [(x, y) for x in A for y in B] if la != lb else list(itertools.combinations(A, 2))
        idx = rng.choice(len(cand), size=min(m, len(cand)), replace=False)
        R.add_edges_from(cand[i] for i in idx)
    return R


def _global(G, seed: int, n_random: int, parts: dict | None = None, comm: list | None = None) -> pd.DataFrame:
    """Global properties of an (unsigned) graph and of random graphs of the same size. Modularity
    uses topology only (the edge weights may be negative, ST-008 G1)."""
    import networkx as nx
    from networkx.algorithms.community import greedy_modularity_communities, modularity

    def props(g):
        if g.number_of_edges() == 0:
            return dict(clustering=np.nan, path_length=np.nan, modularity=np.nan)
        cc = max(nx.connected_components(g), key=len)
        sub = g.subgraph(cc)
        comm = greedy_modularity_communities(g, weight=None)
        return dict(clustering=nx.average_clustering(g),
                    path_length=nx.average_shortest_path_length(sub) if len(cc) > 1 else np.nan,
                    modularity=modularity(g, comm, weight=None))
    n, m = G.number_of_nodes(), G.number_of_edges()
    base = pd.DataFrame({"observed": [n, m, nx.density(G) if n > 1 else np.nan, 2 * m / n if n else np.nan,
                                      nx.number_connected_components(G) if n else 0]},
                        index=["nodes", "edges", "density", "mean_degree", "components"])
    if m == 0:
        return base
    obs = props(G)
    if comm is not None:                                   # Q of the partition reported in nodes.tsv (ST-009 N3)
        cs = [set(c) & set(G.nodes) for c in comm]
        obs["modularity"] = modularity(G, [c for c in cs if c], weight=None)
    rnd = pd.DataFrame([props(_random_graph(G, parts, seed + i)) for i in range(n_random)])
    out = pd.DataFrame([{"property": k, "observed": obs[k], "random_mean": rnd[k].mean(), "random_sd": rnd[k].std()}
                        for k in obs]).set_index("property")
    C, L = obs["clustering"], obs["path_length"]
    Cr, Lr = rnd["clustering"].mean(), rnd["path_length"].mean()
    ok = n >= 10 and C > 0 and Cr > 0 and pd.notna(L) and pd.notna(Lr) and Lr > 0
    out.loc["small_world_sigma"] = [(C / Cr) / (L / Lr) if ok else np.nan, np.nan, np.nan]
    return pd.concat([base, out])


def _eigengenes(X: pd.DataFrame, modules: dict[int, list[str]]) -> pd.DataFrame:
    """First principal component of each module's standardised features (sign: positive mean loading)."""
    out = {}
    for k, members in modules.items():
        if len(members) < 3:
            continue
        A = X[members].to_numpy(float)
        A = (A - A.mean(0)) / np.where(A.std(0) > 0, A.std(0), 1)
        u, s, vt = np.linalg.svd(A, full_matrices=False)
        sign = np.sign(vt[0].mean()) or 1.0
        out[f"M{k}"] = u[:, 0] * s[0] * sign
    return pd.DataFrame(out, index=X.index)


# ------------------------------------------------------------------- analysis
def _covariates(meta: pd.DataFrame, ids: list[str], cols: list[str]) -> tuple[pd.DataFrame, list[str]]:
    """Covariate matrix for conditioning: numeric columns as they are, categorical columns as
    indicator variables (first level dropped), e.g. site, treatment or a surface/subsurface zone (ST-008 G5)."""
    parts, used = [], []
    for c in cols:
        col = meta.loc[ids, c]
        if pd.api.types.is_numeric_dtype(col):
            parts.append(col.astype("float64").rename(c))
        else:
            d = pd.get_dummies(col.astype("string"), prefix=c, drop_first=True, dtype=float)
            d[col.isna().to_numpy()] = np.nan
            parts.append(d)
        used.append(c)
    Z = pd.concat(parts, axis=1).dropna()
    Z = Z.loc[:, Z.std() > 0]
    return Z, used


def _select_edges(Xa, method, n_cov, alpha, min_abs_r, min_stability, seed, between_only, exclude_same_feature):
    """Association edges passing the method's thresholds; returns (edges, glasso info, number of
    same-feature edges found between layers)."""
    extra = {}
    if method in {"spearman", "pearson"}:
        e = _corr_edges(Xa.rank() if method == "spearman" else Xa, method, n_cov)
        e["q_bh"] = bh(e["p"])
        keep = (e["q_bh"] < alpha) & (e["weight"].abs() >= min_abs_r)
    elif method == "proportionality":
        e = _proportionality_edges(Xa)
        e["q_bh"] = np.nan
        keep = e["weight"] >= min_abs_r
    else:
        e, extra = _glasso_edges(Xa, seed)
        e["q_bh"] = np.nan
        keep = e["stability"] >= min_stability
    la, lb = e["source"].str.split("|").str[0], e["target"].str.split("|").str[0]
    if between_only:
        keep &= la != lb
    from ..taxonomy import harmonise_name
    fa = e["source"].str.split("|", n=1).str[1].map(lambda v: harmonise_name(v).lower())
    fb = e["target"].str.split("|", n=1).str[1].map(lambda v: harmonise_name(v).lower())
    e["same_feature"] = (la != lb) & (fa == fb)
    n_same = int((keep & e["same_feature"]).sum())
    if exclude_same_feature:
        keep &= ~e["same_feature"]
    return e[keep].copy(), extra, n_same


def _robustness(res, e, X, meta, cols, method, alpha, min_abs_r, min_stability, seed, between_only, exclude_same):
    """Re-compute the edges under a stricter conditioning (e.g. replicate group, site, plot) and
    mark each edge of the main network that is also found there with the same sign."""
    Zr, _ = _covariates(meta, list(X.index), list(cols))
    ids = list(Zr.index)
    if len(ids) < 10 or Zr.shape[1] == 0:
        res.caveats.append(f"Robustness check with {', '.join(cols)} not possible ({len(ids)} samples with data, "
                           f"{Zr.shape[1]} usable covariates).")
        e["robust"] = np.nan
        return
    Xr = _residualise(X.loc[ids], Zr)
    Xr = Xr.loc[:, Xr.std() > 1e-12]
    er, _, _ = _select_edges(Xr, method, Zr.shape[1], alpha, min_abs_r, min_stability, seed, between_only, exclude_same)
    key = lambda d: {(min(a, b), max(a, b), np.sign(w)) for a, b, w in zip(d["source"], d["target"], d["weight"])}
    strict = key(er)
    e["robust"] = [(min(a, b), max(a, b), np.sign(w)) in strict for a, b, w in zip(e["source"], e["target"], e["weight"])]
    att, rep = e["weight"] > 0, e["weight"] < 0
    res.params["robustness_on"] = list(cols)
    res.params["robust_attraction"] = f"{int(e.loc[att, 'robust'].sum())}/{int(att.sum())}"
    res.params["robust_repulsion"] = f"{int(e.loc[rep, 'robust'].sum())}/{int(rep.sum())}"
    res.summary.append(f"Robustness (edges also found when conditioning on {', '.join(cols)}): "
                       f"{int(e.loc[att, 'robust'].sum())} of {int(att.sum())} attraction and "
                       f"{int(e.loc[rep, 'robust'].sum())} of {int(rep.sum())} repulsion edges (column 'robust').")
    res.caveats.append(f"Robustness check: conditioning on {', '.join(cols)} removes every difference between its groups, so "
                       f"the edges that survive reflect co-variation within groups (e.g. among replicates); edges that "
                       f"do not survive may still be real but cannot be separated from those group differences.")


def _layout(G, base, seed: int) -> dict:
    """Positions from the attraction network: each connected component laid out on its own and the
    components packed in rows, largest first (a spring layout alone pushes components to the
    corners). Nodes with only repulsion edges are placed beside their partners."""
    import networkx as nx
    H = base if base.number_of_nodes() else G
    comps = sorted(nx.connected_components(H), key=len, reverse=True)
    pos, x0, y0, row_h, width = {}, 0.0, 0.0, 0.0, 0.0
    total = sum(np.sqrt(len(c)) for c in comps)
    max_w = max(2.5 * np.sqrt(len(comps[0])), 0.55 * total * 1.25) if comps else 1.0
    for c in comps:
        sub = H.subgraph(c)
        size = np.sqrt(len(c))
        if len(c) == 1:
            p = {next(iter(c)): np.zeros(2)}
        else:
            p = nx.spring_layout(sub, seed=seed, weight="absw", k=1.5 / np.sqrt(len(c)))
        arr = np.array(list(p.values()))
        arr = (arr - arr.min(0)) / np.where(np.ptp(arr, 0) > 0, np.ptp(arr, 0), 1) * size
        if x0 > 0 and x0 + size > max_w:
            x0, y0, row_h = 0.0, y0 - row_h - 0.6, 0.0
        for n, xy in zip(p, arr):
            pos[n] = np.array([x0 + xy[0], y0 - xy[1]])
        x0 += size + 0.6
        row_h = max(row_h, size)
        width = max(width, x0)
    rng = np.random.default_rng(seed)
    for n in G.nodes:
        if n not in pos:
            nb = [pos[m] for m in G[n] if m in pos]
            pos[n] = (np.mean(nb, axis=0) if nb else np.zeros(2)) + rng.normal(0, 0.15, 2)
    return pos


def _sign_graph(G, sign: int):
    import networkx as nx
    H = nx.Graph()
    H.add_edges_from((u, v, d) for u, v, d in G.edges(data=True) if np.sign(d["weight"]) == sign)
    return H


def network(mdata, layers: list[str] | None = None, method: str = "spearman", condition_on: list[str] | None = None,
            rank: str | None = "genus", top_features: int = 50, min_prevalence: float = 0.2, min_abs_r: float = 0.6,
            alpha: float = 0.05, between_only: bool | None = None, env: list[str] | None = None,
            env_unit: str = "auto", seed: int = 42, n_random: int = 50, min_samples: int = 10,
            min_stability: float = 0.5, exclude_same_feature: bool = True, robustness_on: list[str] | None = None,
            exclude_same_source: bool = False,
            min_rho: float | None = None) -> Result:
    """Association network. Positive edges (co-occurrence, 'attraction') and negative edges
    (co-exclusion, 'repulsion') are also analysed as two separate networks: modules (guilds) and
    Zi–Pi roles come from the attraction network; the repulsion network shows which features and
    which guilds exclude each other."""
    import networkx as nx
    from networkx.algorithms.community import greedy_modularity_communities
    if min_rho is not None:                       # old parameter name
        min_abs_r = min_rho
    if method not in METHODS:
        raise ValueError(f"network method must be one of {METHODS}")
    layers = list(layers if layers is not None else mdata.mod)
    if not layers:
        raise Skip("No layers selected (no two layers share enough samples for a cross-layer network).")
    between_only = len(layers) > 1 if between_only is None else between_only
    cond = list(condition_on or [])
    blocks, anns = {}, []
    for lay in layers:
        x, a = _block(mdata, lay, rank, min_prevalence, top_features)
        blocks[lay] = x
        anns.append(a)
    ids = sorted(set.intersection(*[set(b.index) for b in blocks.values()]))
    n_layer = len(ids)
    meta = sample_table(mdata)
    Z = None
    if cond:
        missing = [c for c in cond if c not in meta.columns]
        if missing:
            raise ValueError(f"condition_on: {missing} not in the sample table")
        Z, _ = _covariates(meta, ids, cond)
        ids = list(Z.index)
    if len(ids) < min_samples:
        where = f"shared by {', '.join(layers)}" if len(layers) > 1 else f"in {layers[0]}"
        extra = f" ({len(ids)} of them with {', '.join(cond)})" if cond and len(ids) < n_layer else ""
        raise Skip(f"{n_layer} samples {where}{extra}; a network needs >= {min_samples}.")
    X = pd.concat([b.loc[ids] for b in blocks.values()], axis=1)
    X = X.loc[:, X.std() > 0]
    ann = pd.concat(anns).loc[X.columns]
    conditioned = Z is not None and Z.shape[1] > 0
    Xa = _residualise(X, Z) if conditioned else X
    cov_names = list(dict.fromkeys(c for c in cond)) if conditioned else []
    label = method + (f", conditioned on {', '.join(cov_names)}" if conditioned else "")
    res = Result("network", f"Network ({label}): {', '.join(layers)}",
                 params={"layers": layers, "method": method, "condition_on": cov_names, "n_samples": len(ids),
                         "n_features": X.shape[1], "min_abs_r": min_abs_r, "alpha": alpha, "between_only": between_only,
                         "min_stability": min_stability})

    # ---- associations
    e, extra, n_same = _select_edges(Xa, method, Z.shape[1] if conditioned else 0, alpha, min_abs_r, min_stability,
                                     seed, between_only, exclude_same_feature)
    if method == "glasso":
        res.params.update({k: v for k, v in extra.items() if k != "stars_path"})
        res.tables["stars_path"] = pd.DataFrame(extra["stars_path"])
    if robustness_on:
        _robustness(res, e, X, meta, robustness_on, method, alpha, min_abs_r, min_stability, seed, between_only,
                    exclude_same_feature)
    if exclude_same_source and len(layers) > 1:
        infos = {lay: layer_info(mdata, lay) for lay in layers}
        same = {frozenset((a, b)) for a, b in itertools.combinations(layers, 2)
                if all(infos[a].get(k) == infos[b].get(k) for k in ("omic", "assay", "platform"))
                and infos[a].get("assay") != "amplicon"}
        pair = [frozenset((x.split("|")[0], y.split("|")[0])) for x, y in zip(e["source"], e["target"])]
        drop = np.array([p in same for p in pair])
        if drop.any():
            res.caveats.append(f"{int(drop.sum())} edges between layer pairs derived from the same reads were removed "
                               f"(exclude_same_source).")
        e = e[~drop].copy()
    e["sign"] = np.where(e["weight"] > 0, "attraction", "repulsion")
    e = e.sort_values("weight", key=np.abs, ascending=False)
    res.tables["edges"] = e
    G = nx.Graph()
    for _, r in e.iterrows():
        G.add_edge(r["source"], r["target"], weight=float(r["weight"]), absw=float(abs(r["weight"])))
    _input_caveats(res, X, ids, conditioned, cov_names, method, extra, between_only, n_same, exclude_same_feature, mdata, layers)
    if G.number_of_edges() == 0:
        res.summary.append(f"No edges passed the thresholds ({X.shape[1]} features, n = {len(ids)}).")
        if method == "glasso":
            res.caveats.append("Graphical lasso kept no stable edge: selection was unstable across subsamples. This often "
                               "happens when a strong gradient drives most features; set condition_on to that variable, "
                               "or use a correlation method.")
        else:
            res.caveats.append("Lower min_abs_r, raise top_features, or check that the layer varies between samples.")
        return res

    # ---- attraction / repulsion
    Gp, Gn = _sign_graph(G, 1), _sign_graph(G, -1)
    parts = {n: n.split("|")[0] for n in G.nodes} if between_only else None
    base = Gp if Gp.number_of_edges() else G
    comm = sorted(greedy_modularity_communities(base, weight=None), key=len, reverse=True)
    module = {n: k + 1 for k, c in enumerate(comm) for n in c}
    for n in G.nodes:
        module.setdefault(n, 0)                                          # 0 = only repulsion edges
    nodes = ann.loc[list(G.nodes)].copy()
    nodes["degree"] = [G.degree(n) for n in nodes.index]
    nodes["degree_attraction"] = [Gp.degree(n) if n in Gp else 0 for n in nodes.index]
    nodes["degree_repulsion"] = [Gn.degree(n) if n in Gn else 0 for n in nodes.index]
    for tag, H in [("attraction", Gp), ("repulsion", Gn)]:
        btw = nx.betweenness_centrality(H) if H.number_of_edges() else {}
        nodes[f"betweenness_{tag}"] = [btw.get(n, 0.0) for n in nodes.index]
    clo = nx.closeness_centrality(base)
    nodes["closeness_attraction"] = [clo.get(n, 0.0) for n in nodes.index]
    nodes["module"] = [module[n] for n in nodes.index]
    roles = _roles(base, {n: module[n] for n in base.nodes})
    nodes = nodes.join(roles)
    nodes["role"] = nodes["role"].fillna("repulsion only")
    if "robust" in e.columns and e["robust"].notna().any():
        rob = e[e["robust"] == True]  # noqa: E712
        rd = pd.concat([rob["source"], rob["target"]]).value_counts()
        nodes["robust_degree"] = [int(rd.get(n, 0)) for n in nodes.index]
        nodes["robust_share"] = nodes["robust_degree"] / nodes["degree"].replace(0, np.nan)
    nodes = nodes.sort_values(["degree", "betweenness_attraction"], ascending=False)
    res.tables["nodes"] = nodes
    props = []
    for tag, H in [("all", G), ("attraction", Gp), ("repulsion", Gn)]:
        gp = _global(H, seed, n_random, parts, comm=comm if H is base else None)
        gp.insert(0, "network", tag)
        props.append(gp.reset_index(names="property"))
    props = pd.concat(props, ignore_index=True)
    res.tables["network_properties"] = props
    P = props.set_index(["network", "property"])
    # modules and repulsion between guilds
    members = {k + 1: list(c) for k, c in enumerate(comm)}
    mods = []
    for k, mem in members.items():
        sub = nodes.loc[mem]
        top_tax = sub["phylum"].dropna().mode().iat[0] if "phylum" in sub and sub["phylum"].notna().any() else ""
        mods.append({"module": k, "n_features": len(mem), "layers": ", ".join(sorted(sub["layer"].unique())),
                     "main_phylum": top_tax, "mean_abundance_sum": sub["mean_abundance"].sum(),
                     "repulsion_edges_inside": sum(1 for u, v in Gn.edges if module[u] == module[v] == k)})
    res.tables["modules"] = pd.DataFrame(mods).set_index("module")
    if Gn.number_of_edges():
        pairs = pd.Series([tuple(sorted((module[u], module[v]))) for u, v in Gn.edges]).value_counts()
        rep = pd.DataFrame([{"module_a": f"M{a}" if a else "none", "module_b": f"M{b}" if b else "none", "repulsion_edges": c}
                            for (a, b), c in pairs.items()])
        res.tables["repulsion_between_modules"] = rep
    eg = _eigengenes(X, members)
    res.tables["modules"]["eigengene"] = [f"M{k}" in eg.columns for k in res.tables["modules"].index]
    _module_environment(res, eg, meta, env, env_unit)

    # ---- figures
    pos = _layout(G, base, seed)
    shown = nodes.assign(module=lambda d: np.where((d["module"] >= 1) & (d["module"] <= 10), "M" + d["module"].astype(str),
                                                   np.where(d["module"] == 0, "repulsion only", "other")))
    shown["label"] = [i.split("|", 1)[1] + f" ({r}; +{p} / −{q})" for i, r, p, q in
                      zip(shown.index, shown["role"], shown["degree_attraction"], shown["degree_repulsion"])]
    colour = "layer" if len(layers) > 1 else "module"
    sub_t = f"n = {len(ids)}"
    res.figures["network"] = plots.network(shown, e, pos, f"{res.title}: {G.number_of_nodes()} nodes, "
                                                          f"{Gp.number_of_edges()} attraction + {Gn.number_of_edges()} repulsion edges, {sub_t}",
                                           colour=colour)
    if Gp.number_of_edges():
        res.figures["network_attraction"] = plots.network(shown.loc[list(Gp.nodes)], e[e["weight"] > 0], pos,
                                                          f"Attraction (co-occurrence) network: {Gp.number_of_edges()} edges, "
                                                          f"{len(comm)} modules", colour="module")
    if Gn.number_of_edges():
        res.figures["network_repulsion"] = plots.network(shown.loc[list(Gn.nodes)], e[e["weight"] < 0], pos,
                                                         f"Repulsion (co-exclusion) network: {Gn.number_of_edges()} edges; "
                                                         f"colours = attraction modules", colour="module")
    import plotly.express as px
    zp = nodes.dropna(subset=["Zi"]).reset_index(names="node").assign(feature=lambda d: d["node"].str.split("|", n=1).str[1])
    fig = px.scatter(zp, x="Pi", y="Zi", color="role", hover_name="feature",
                     color_discrete_map={"peripheral": "#B0B0B0", "connector": "#3B6E8F", "module hub": "#C8963E",
                                         "network hub": "#B5546A"})
    fig.add_hline(y=2.5, line_dash="dash", line_color="#888")
    fig.add_vline(x=0.62, line_dash="dash", line_color="#888")
    res.figures["zi_pi"] = plots._style(fig, "Node roles in the attraction network: within-module degree (Zi) vs participation (Pi)")

    # ---- summary
    def pv(net, prop, col="observed"):
        try:
            return P.loc[(net, prop), col]
        except KeyError:
            return np.nan
    res.summary.append(f"{G.number_of_nodes()} of {X.shape[1]} features linked by {Gp.number_of_edges()} attraction "
                       f"(positive) and {Gn.number_of_edges()} repulsion (negative) edges; n = {len(ids)} samples.")
    net = "attraction" if Gp.number_of_edges() else "all"
    q, qr, qsd = pv(net, "modularity"), pv(net, "modularity", "random_mean"), pv(net, "modularity", "random_sd")
    m_net = Gp.number_of_edges() if net == "attraction" else G.number_of_edges()
    above = pd.notna(qsd) and q > qr + 2 * qsd
    if m_net < 20:
        verdict = f"too few edges ({m_net}) to judge modularity against random networks"
    elif above and q >= 0.3:
        verdict = "modular (above random networks and Q >= 0.3)"
    elif above:
        verdict = "weakly modular (above random networks but Q < 0.3: close to one dense block)"
    else:
        verdict = "not more modular than random"
    res.params.update(modularity=q, modularity_random=qr, modular_vs_random=bool(above), modularity_verdict=verdict.split(" (")[0])
    nm = len(comm)
    res.summary.append(f"{'Attraction' if net == 'attraction' else 'Whole'} network: {nm} module{'s' if nm != 1 else ''} "
                       f"(guild{'s' if nm != 1 else ''}), modularity {q:.2f} vs {qr:.2f} ± {qsd:.2f} in random networks of the "
                       f"same size: {verdict}"
                       + (f"; small-world sigma {pv(net, 'small_world_sigma'):.2f}." if pd.notna(pv(net, 'small_world_sigma')) else "."))
    keys = nodes[nodes["role"].isin(["module hub", "connector", "network hub"])]
    if len(keys):
        res.summary.append("Hubs and connectors (Zi–Pi, attraction network): " + "; ".join(
            f"{i.split('|', 1)[1]} ({r})" for i, r in zip(keys.index[:8], keys["role"][:8])) + ".")
    else:
        top = nodes.sort_values("degree_attraction", ascending=False).head(5)
        res.summary.append("No module hubs or connectors by the Zi > 2.5 / Pi > 0.62 rule; most attracted: "
                           + ", ".join(f"{i.split('|', 1)[1]} ({d})" for i, d in zip(top.index, top["degree_attraction"])) + ".")
    if Gn.number_of_edges():
        between = sum(1 for u, v in Gn.edges if module[u] != module[v])
        topn = nodes.sort_values("degree_repulsion", ascending=False).head(5)
        res.summary.append(f"Repulsion network: {between} of {Gn.number_of_edges()} negative edges join different attraction "
                           f"modules; most repelled: " + ", ".join(
                               f"{i.split('|', 1)[1]} ({d})" for i, d in zip(topn.index, topn["degree_repulsion"]) if d) + ".")
    if "module_environment" in res.tables:
        me = res.tables["module_environment"]
        sig = me[me["q_bh"] < 0.05].sort_values("spearman_rho", key=np.abs, ascending=False)
        if len(sig):
            res.summary.append("Modules following the environment: " + "; ".join(
                f"{r['module']} ~ {r['variable']} (rho {r['spearman_rho']:.2f})" for _, r in sig.head(5).iterrows()) + ".")
    res.tables["graphml"] = pd.DataFrame({"graphml": ["\n".join(nx.generate_graphml(_annotated(G, nodes)))]})
    if Gp.number_of_edges():
        res.tables["graphml_attraction"] = pd.DataFrame({"graphml": ["\n".join(nx.generate_graphml(_annotated(Gp, nodes)))]})
    if Gn.number_of_edges():
        res.tables["graphml_repulsion"] = pd.DataFrame({"graphml": ["\n".join(nx.generate_graphml(_annotated(Gn, nodes)))]})
    return res


def _input_caveats(res, X, ids, conditioned, cov_names, method, extra, between_only, n_same, exclude_same, mdata, layers):
    res.caveats.append("Edges are statistical associations across samples: attraction = co-occurrence, repulsion = "
                       "co-exclusion. Neither demonstrates a biological interaction.")
    if conditioned:
        res.caveats.append(f"Associations are partial: the effect of {', '.join(cov_names)} was removed from every feature "
                           f"first (linear for numeric variables, group means for categorical ones), so features that only "
                           f"share a response to them are not linked.")
    elif method != "glasso":
        res.caveats.append("Not conditioned on any variable: along a strong gradient (depth, pH, time, disease state) many edges "
                           "reflect a shared response to it; set condition_on (analysis.network_condition_on) to remove it, "
                           "or use method 'glasso' for direct associations.")
    def pc1_of(M):
        A = M.to_numpy(float)
        A = (A - A.mean(0)) / np.where(A.std(0) > 0, A.std(0), 1)
        sv = np.linalg.svd(A, compute_uv=False)
        return float(sv[0] ** 2 / (sv ** 2).sum()) if sv.size else 0.0
    by_layer = {lay: pc1_of(X[[c for c in X.columns if c.split("|")[0] == lay]]) for lay in layers
                if any(c.split("|")[0] == lay for c in X.columns)}
    res.params["pc1_share"] = pc1_of(X)
    res.params["pc1_share_by_layer"] = by_layer
    res.params["pc1_computed_on"] = "unconditioned features"
    high = {k: v for k, v in by_layer.items() if v > 0.5}
    if high and not conditioned:
        res.caveats.append("One common factor explains most of the variation of "
                           + ", ".join(f"{k} ({v:.0%})" for k, v in high.items())
                           + " (first principal component), so most of their correlations reflect it (e.g. sequencing depth, "
                             "a dominant gradient, or functions shared by most genomes); interpret dense positive networks "
                             "with care.")
    if len(layers) > 1:
        infos = {lay: layer_info(mdata, lay) for lay in layers}
        same = [(a, b) for a, b in itertools.combinations(layers, 2)
                if all(infos[a].get(k) == infos[b].get(k) for k in ("omic", "assay", "platform"))
                and infos[a].get("assay") not in {"amplicon"}]
        if same:
            res.params["same_source_pairs"] = [f"{a} x {b}" for a, b in same]
            res.caveats.append("Layer pairs probably derived from the same reads: " + ", ".join(f"{a} × {b}" for a, b in same)
                               + "; edges between them partly restate that shared origin (see edges.tsv by layer pair).")
    if method == "proportionality":
        res.caveats.append("rho_p has no p-value here; edges are pairs with rho_p >= min_abs_r. Proportionality detects "
                           "co-variation in proportion, so it gives few or no repulsion edges by construction.")
    if method == "glasso":
        res.caveats.append(f"Graphical lasso: edge weights are partial correlations; lambda {extra['lambda']:.3f} chosen by StARS "
                           f"({extra['subsamples']} subsamples of {extra['subsample_size']}); edges kept if selected in "
                           f">= {res.params.get('min_stability', 0.5):.0%} of subsamples (column 'stability').")
    if X.shape[1] >= len(ids):
        res.caveats.append(f"{X.shape[1]} features on {len(ids)} samples: correlation estimates are noisy; prefer fewer "
                           f"features (top_features) or more samples.")
    if between_only:
        res.caveats.append("Cross-layer network: only edges between different layers are kept; random networks for comparison "
                           "keep the same number of edges between each pair of layers.")
    if n_same:
        res.caveats.append(f"{n_same} edge(s) joined the same feature name in two layers (the same taxon or function measured "
                           f"twice); " + ("removed, because they show agreement between methods, not association."
                                          if exclude_same else "kept (column same_feature)."))
    excluded = [lay for lay in mdata.mod if lay not in layers] if len(layers) > 1 else []
    if excluded:
        res.caveats.append(f"Layers not included: {', '.join(excluded)} (too few samples shared with the other layers).")


def _module_environment(res, eg, meta, env, env_unit):
    if not len(eg.columns):
        return
    res.tables["module_eigengenes"] = eg
    if res.params.get("condition_on"):
        res.caveats.append("Module eigengenes use the unconditioned abundances: they show how each guild's overall abundance "
                           "follows the environment, including the variables the edges were conditioned on.")
    envv = [v for v in (env or []) if v in meta.columns]
    E = env_frame(meta.loc[eg.index], envv) if envv else pd.DataFrame()
    if len(E) < 4 or not E.shape[1]:
        return
    egs = eg.loc[E.index]
    units, how = replicate_units(meta, E, env_unit)
    if units is not None:
        egs, E = egs.groupby(units).mean(), E.groupby(units).mean()
        res.caveats.append(f"Module–environment correlations: {how}; they use the {len(E)} per-unit means.")
    rows = []
    for mcol in egs.columns:
        for v in E.columns:
            rho, p = stats.spearmanr(egs[mcol], E[v])
            rows.append({"module": mcol, "variable": v, "spearman_rho": rho, "p": p, "n": len(E)})
    me = pd.DataFrame(rows)
    me["q_bh"] = bh(me["p"])
    res.tables["module_environment"] = me
    res.figures["module_environment"] = plots.heatmap(me.pivot(index="module", columns="variable", values="spearman_rho"),
                                                      "Attraction-module eigengene vs environment (Spearman rho)", zmid=0)


def _annotated(G, nodes: pd.DataFrame):
    """Copy of G with node attributes for Cytoscape/Gephi."""
    H = G.copy()
    for u, v, d in H.edges(data=True):
        d["sign"] = "attraction" if d["weight"] > 0 else "repulsion"
    for n in H.nodes:
        for c in ["layer", "module", "role", "degree", "degree_attraction", "degree_repulsion", "Zi", "Pi", "phylum",
                  "class", "mean_abundance"]:
            if c in nodes.columns and pd.notna(nodes.loc[n, c]):
                v = nodes.loc[n, c]
                H.nodes[n][c] = v.item() if hasattr(v, "item") else str(v)
    return H
