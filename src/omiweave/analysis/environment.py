"""Community-environment analyses: envfit, Mantel, BIO-ENV, db-RDA with
permutation tests, and feature-environment correlations."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from . import Result, Skip, bh, single_thread
from .. import plots
from ..model import sample_table
from ..preprocess import aggregate, clr, drop_unassigned, env_frame, filter_features, replicate_units, relative
from .diversity import distance_matrix, pcoa_scores


def _rda(Y: np.ndarray, X: np.ndarray):
    """Redundancy analysis core: returns R2, fitted values."""
    Yc = Y - Y.mean(axis=0)
    Xc = X - X.mean(axis=0)
    B, *_ = np.linalg.lstsq(Xc, Yc, rcond=None)
    fit = Xc @ B
    ss_tot = (Yc ** 2).sum()
    return ((fit ** 2).sum() / ss_tot if ss_tot > 0 else np.nan), fit


def _rda_test(Y, X, permutations, rng):
    n, q = X.shape
    r2, fit = _rda(Y, X)
    f_obs = (r2 / q) / ((1 - r2) / (n - q - 1)) if n - q - 1 > 0 and r2 < 1 else np.nan
    count = 1
    for _ in range(permutations):
        r2p, _ = _rda(Y[rng.permutation(n)], X)
        fp = (r2p / q) / ((1 - r2p) / (n - q - 1)) if n - q - 1 > 0 and r2p < 1 else np.nan
        count += fp >= f_obs
    adj = 1 - (1 - r2) * (n - 1) / (n - q - 1) if n - q - 1 > 0 else np.nan
    return r2, adj, f_obs, count / (permutations + 1), fit


def environment(mdata, layer: str, env: list[str], rank: str | None = "genus", metric: str = "braycurtis",
                permutations: int = 999, seed: int = 42, group: str | None = None, unit: str = "auto") -> Result:
    """Community vs environment. unit (analysis.env_unit): 'auto' | 'samples' | <sample-table
    column>. When samples are replicates of one environmental measurement (several cores per
    site, plots per treatment, subsamples of a depth slice), the tests run on one mean community
    profile per unit, because replicates are not independent observations of the environment
    (D-015, preprocess.replicate_units)."""
    from skbio.stats.distance import DistanceMatrix, bioenv, mantel
    rng = np.random.default_rng(seed)
    df = aggregate(mdata, layer, rank)
    meta = sample_table(mdata)
    E = env_frame(meta.loc[df.index], env)
    if len(E) < 5 or E.shape[1] == 0:
        raise Skip(f"{len(E)} samples of this layer have complete environmental data ({', '.join(env)}); need >= 5.")
    E = E.sort_index()                  # canonical order: seeded permutations reproducible (ST-003 D5)
    df = df.loc[E.index]
    n_samples = len(E)
    units, how = replicate_units(meta, E, unit, prefer=[group] if group else None)
    collapsed = units is not None
    if collapsed:
        df = relative(df).groupby(units).mean()
        E = E.groupby(units).mean().loc[df.index]
        if len(E) < 5:
            raise Skip(f"Only {len(E)} independent environmental observations ({how}); need >= 5.")
        colour = pd.Series(df.index, index=df.index, name="unit")
    else:
        colour = meta.loc[E.index, group].rename(group) if group else None
    res = Result("environment", f"Community vs environment: {layer}",
                 params={"layer": layer, "env": list(E.columns), "metric": metric, "permutations": permutations,
                         "unit": how, "n": len(E)})
    if collapsed:
        res.caveats.append(f"{n_samples} samples are replicates of {len(E)} environmental observations: {how}. All tests use "
                           f"the {len(E)} per-unit mean community profiles, because replicates are not independent "
                           f"observations of the environment (analysis.env_unit: samples overrides this).")
    elif "identical" in how:
        res.caveats.append(how[0].upper() + how[1:] + ".")
    dm = distance_matrix(df, metric)
    E = E.loc[list(dm.ids)]
    df = df.loc[E.index]
    if colour is not None:
        colour = colour.loc[E.index]
    Z = (E - E.mean()) / E.std()

    # Mantel: community distance vs each variable and all variables (Euclidean on z-scores)
    from scipy.spatial.distance import pdist, squareform
    rows = []
    for c in list(E.columns) + ["ALL"]:
        X = Z.to_numpy() if c == "ALL" else Z[[c]].to_numpy()
        edm = DistanceMatrix(squareform(pdist(X)), list(E.index))
        with single_thread():
            r, p, _ = mantel(dm, edm, method="spearman", permutations=permutations, seed=seed)
        rows.append({"variable": c, "mantel_r": r, "p": p})
    mt = pd.DataFrame(rows)
    mt["q_bh"] = bh(mt["p"])
    res.tables["mantel"] = mt

    # envfit on PCoA axes 1-2
    sc, expl = pcoa_scores(dm, 2)
    A = sc.iloc[:, :2].to_numpy()
    ef = []
    for c in E.columns:
        y = Z[c].to_numpy()
        beta, *_ = np.linalg.lstsq(np.c_[np.ones(len(A)), A], y, rcond=None)
        r2 = 1 - ((y - np.c_[np.ones(len(A)), A] @ beta) ** 2).sum() / (y ** 2).sum()
        cnt = 1
        for _ in range(permutations):
            yp = rng.permutation(y)
            bp, *_ = np.linalg.lstsq(np.c_[np.ones(len(A)), A], yp, rcond=None)
            cnt += 1 - ((yp - np.c_[np.ones(len(A)), A] @ bp) ** 2).sum() / (yp ** 2).sum() >= r2
        vec = beta[1:] / (np.linalg.norm(beta[1:]) or 1)
        ef.append({"variable": c, "PC1": vec[0], "PC2": vec[1], "r2": r2, "p": cnt / (permutations + 1)})
    ef = pd.DataFrame(ef).set_index("variable")
    ef["q_bh"] = bh(ef["p"])
    res.tables["envfit"] = ef.reset_index()
    sig = ef[ef["p"] < 0.05]
    arrows = sig[["PC1", "PC2"]].mul(np.sqrt(sig["r2"]), axis=0)
    if colour is None:
        colour = Z.iloc[:, 0].rename(E.columns[0])
    res.figures["envfit_pcoa"] = plots.ordination(sc, colour, f"{layer}: PCoA ({metric}) with fitted environmental vectors (p < 0.05)",
                                                  labels=(f"PC1 ({expl[0]:.1%})", f"PC2 ({expl[1]:.1%})"), arrows=arrows)

    # db-RDA: all positive PCoA axes as response
    from skbio.stats.ordination import pcoa
    o = pcoa(dm)
    keep = o.eigvals.to_numpy() > 1e-10
    Y = o.samples.to_numpy()[:, keep]
    full = _rda_test(Y, Z.to_numpy(), permutations, rng)
    rows = [{"model": "all variables", "R2": full[0], "adj_R2": full[1], "F": full[2], "p": full[3]}]
    for c in E.columns:
        r = _rda_test(Y, Z[[c]].to_numpy(), permutations, rng)
        rows.append({"model": c, "R2": r[0], "adj_R2": r[1], "F": r[2], "p": r[3]})
    rda = pd.DataFrame(rows)
    res.tables["dbrda"] = rda
    if Z.shape[1] >= 2 and len(Z) > Z.shape[1] + 2:
        fit = full[4]
        u, s, vt = np.linalg.svd(fit - fit.mean(axis=0), full_matrices=False)
        site = pd.DataFrame(u[:, :2] * s[:2], index=E.index, columns=["RDA1", "RDA2"])
        biplot = pd.DataFrame([[np.corrcoef(Z[c], site[a])[0, 1] for a in site.columns] for c in Z.columns],
                              index=Z.columns, columns=["RDA1", "RDA2"])
        tot = (s ** 2).sum()
        res.tables["dbrda_sites"] = site
        res.tables["dbrda_biplot"] = biplot
        res.figures["dbrda"] = plots.ordination(site, colour.loc[site.index] if colour is not None else None,
                                                f"{layer}: db-RDA ({metric}); constrained R² = {full[0]:.1%}",
                                                labels=(f"RDA1 ({(s[0]**2)/tot * full[0]:.1%} of total)", f"RDA2 ({(s[1]**2)/tot * full[0]:.1%})"),
                                                arrows=biplot)
    if E.shape[1] > 8:
        res.caveats.append(f"BIO-ENV not run: {E.shape[1]} variables (> 8) make the exhaustive subset search too slow; "
                           f"pass a shorter 'environment' list to run it.")
    elif len(E) <= E.shape[1] + 2:
        res.caveats.append("BIO-ENV not run: too few observations for the number of variables.")
    if len(E) > E.shape[1] + 2 and E.shape[1] <= 8:
        try:
            be = bioenv(dm, E)
            res.tables["bioenv"] = be.reset_index()
            best = be.sort_values("correlation", ascending=False).iloc[0]
            res.summary.append(f"BIO-ENV best subset: {be.sort_values('correlation', ascending=False).index[0]} (rho = {best['correlation']:.2f}).")
        except Exception as exc:  # noqa: BLE001
            res.caveats.append(f"BIO-ENV failed: {exc}")

    # feature-environment Spearman on CLR
    feats = filter_features(drop_unassigned(df), min_prevalence=0.3)
    C = clr(feats)
    top = C.var().sort_values(ascending=False).index[:40]
    rows = []
    for f in top:
        for c in E.columns:
            rho, p = stats.spearmanr(C[f], E[c])
            rows.append({"feature": f, "variable": c, "rho": rho, "p": p})
    cor = pd.DataFrame(rows)
    cor["q_bh"] = bh(cor["p"])
    res.tables["feature_env_correlation"] = cor
    res.figures["feature_env_heatmap"] = plots.heatmap(cor.pivot(index="feature", columns="variable", values="rho"),
                                                       f"{layer}: Spearman rho, CLR abundance vs environment (40 most variable)", zmid=0, text=False)

    q, n = E.shape[1], len(E)
    if n >= 2 * q + 2:
        res.summary.append(f"db-RDA: the {q} environmental variables together explain an adjusted {full[1]:.1%} of community "
                           f"variation (p = {full[3]:.3g}; unadjusted R² {full[0]:.1%}, n = {n}).")
    else:
        marg = rda[rda["model"] != "all variables"].sort_values("adj_R2", ascending=False)
        top = marg.iloc[0]
        res.summary.append(f"db-RDA: {q} variables on {n} observations over-fit a joint model (unadjusted R² {full[0]:.1%}, "
                           f"adjusted {full[1]:.1%}, p = {full[3]:.3g}); read the single-variable models instead: "
                           f"{top['model']} alone explains an adjusted {top['adj_R2']:.1%} (p = {top['p']:.3g}).")
    for _, r in mt[(mt["variable"] != "ALL") & (mt["q_bh"] < 0.05)].sort_values("mantel_r", ascending=False).iterrows():
        res.summary.append(f"Mantel: {r['variable']} r = {r['mantel_r']:.2f} (q = {r['q_bh']:.3g}).")
    names = ", ".join(E.columns) if E.shape[1] <= 4 else f"the {E.shape[1]} variables"
    res.caveats.append(f"Environmental variables are often collinear (e.g. with depth in a core); marginal tests "
                       f"({names}) are not independent of each other.")
    if len(E) < 3 * E.shape[1]:
        res.caveats.append("Few samples per variable: the full db-RDA model is prone to over-fitting; read adjusted R².")
    return res
