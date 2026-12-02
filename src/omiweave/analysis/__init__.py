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
