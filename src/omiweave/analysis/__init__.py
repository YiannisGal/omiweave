"""Analysis modules. Each public function returns a `Result`."""
from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd


@dataclass
class Result:
    name: str
    title: str
    tables: dict[str, pd.DataFrame] = field(default_factory=dict)
    figures: dict = field(default_factory=dict)        # name -> plotly Figure
    summary: list[str] = field(default_factory=list)    # plain-language findings
    caveats: list[str] = field(default_factory=list)    # what the result does not show
    params: dict = field(default_factory=dict)


class Skip(Exception):
    """Raised by an analysis whose preconditions do not hold for this project/layer
    (too few samples or groups, no shared samples, incompatible layers). The pipeline
    records it as status 'skipped' with the message as the reason (D-012)."""


def many_groups_caveat(n_groups: int, group: str) -> str | None:
    if n_groups >= 10:
        return (f"'{group}' has {n_groups} groups: with many small groups most features differ somewhere and "
                f"pairwise tests multiply. For a gradient (e.g. depth) the environment analyses, which test "
                f"the continuous variable, are more informative.")
    return None


def single_thread():
    """Context manager limiting BLAS/OpenMP to one thread. scikit-bio's permutation tests
    are compiled with OpenMP; with several threads, ties between a permuted and the
    observed statistic are resolved at random, so p-values change between runs (ST-005 N1)."""
    from threadpoolctl import threadpool_limits
    return threadpool_limits(limits=1)


def bh(pvals) -> list[float]:
    """Benjamini-Hochberg adjusted p-values (NaN-safe)."""
    import numpy as np
    from statsmodels.stats.multitest import multipletests
    p = pd.Series(pvals, dtype=float)
    out = pd.Series(np.nan, index=p.index)
    ok = p.notna()
    if ok.any():
        out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out.tolist()


def informative_blocks(groups, blocks):
    """Boolean mask of the samples whose block holds two or more group levels."""
    import numpy as np
    g = np.asarray(groups).astype(str)
    b = np.asarray(blocks).astype(str)
    keep = np.zeros(len(g), bool)
    for blk in np.unique(b):
        m = b == blk
        if np.unique(g[m]).size >= 2:
            keep |= m
    return keep


def permutations_for(n_tests: int, permutations: int, alpha: float = 0.05, cap: int = 49999) -> int:
    """Permutations needed so that one test at the smallest possible p can pass BH at alpha among
    n_tests (p_min * n_tests <= alpha / 2), never fewer than asked (ST-016 G1)."""
    import math
    need = math.ceil(2 * n_tests / alpha) - 1
    return int(min(max(permutations, need), cap))


def within_block_test(X, groups, blocks, permutations: int = 999, seed: int = 42) -> dict:
    """Test a group that changes within blocks (e.g. visit or treatment period within each
    subject) for every column of X (D-031).

    Each block (subject, site, core) is centred on its own mean, so differences between blocks
    do not enter; the statistic is the between-group sum of squares of the centred values (a
    one-way repeated-measures F without assuming normality). Its null distribution comes from
    permuting the group labels within each block only. Blocks with a single group level carry
    no information about the group and are left out.

    Returns arrays F (pseudo-F), p, plus n_blocks, n_samples and the levels, and `means` (levels
    x columns) of the centred values: the average within-block difference of each level."""
    import numpy as np
    X = np.asarray(X, dtype=float)
    g = np.asarray(groups).astype(str)
    b = np.asarray(blocks).astype(str)
    keep = informative_blocks(g, b)
    X, g, b = X[keep], g[keep], b[keep]
    levels = sorted(np.unique(g))
    n, k = len(g), len(levels)
    if n == 0 or k < 2:
        return {"F": np.full(X.shape[1], np.nan), "p": np.full(X.shape[1], np.nan), "n_blocks": 0,
                "n_samples": int(n), "levels": levels, "means": None}
    Xc = X.copy()
    for blk in np.unique(b):
        m = b == blk
        Xc[m] -= Xc[m].mean(axis=0)
    gi = np.searchsorted(levels, g)
    idx = [np.where(b == blk)[0] for blk in np.unique(b)]

    def ssb(codes):
        G = np.zeros((n, k))
        G[np.arange(n), codes] = 1
        cnt = G.sum(axis=0)
        mu = (G.T @ Xc) / np.maximum(cnt, 1)[:, None]
        return (cnt[:, None] * mu ** 2).sum(axis=0), mu
    obs, mu = ssb(gi)
    sst = (Xc ** 2).sum(axis=0)
    df_b, df_w = k - 1, max(n - k - len(idx) + 1, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        F = (obs / df_b) / ((sst - obs) / df_w)
    rng = np.random.default_rng(seed)
    hits = np.zeros(X.shape[1])
    tol = 1e-9 * np.maximum(np.abs(obs), 1e-300)
    for _ in range(permutations):
        codes = gi.copy()
        for ix in idx:
            codes[ix] = codes[rng.permutation(ix)]
        perm, _ = ssb(codes)
        hits += perm >= obs - tol
    p = (hits + 1) / (permutations + 1)
    p[sst <= 0] = np.nan
    return {"F": F, "p": p, "n_blocks": len(idx), "n_samples": int(n), "levels": levels,
            "means": pd.DataFrame(mu, index=levels)}
