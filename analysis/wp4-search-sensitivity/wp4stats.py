"""Partial-correlation helpers, copied verbatim from
wp1-panel-reconciliation/final_panel.py so WP-4 numbers are directly
comparable with WP-1's. `partial` with one control is byte-identical to
cdl.stats.partial_spearman (rank, OLS-residualise, Pearson the residuals);
`check_identity` asserts that at import time of the analysis script.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import rankdata
from scipy.stats import t as tdist


def partial(a, b, *controls):
    """Partial rank correlation of a,b given any number of controls."""
    ra, rb = rankdata(a), rankdata(b)
    cols = [np.ones_like(ra, dtype=float)] + [rankdata(c).astype(float) for c in controls]
    Z = np.column_stack(cols)
    res = lambda u: u - Z @ np.linalg.lstsq(Z, u, rcond=None)[0]  # noqa: E731
    return float(np.corrcoef(res(ra), res(rb))[0, 1])


def pval(r, n, k):
    df = n - 2 - k
    if df <= 0 or abs(r) >= 1:
        return float("nan")
    tt = r * np.sqrt(df / (1 - r ** 2))
    return float(2 * tdist.sf(abs(tt), df))


def check_identity(a, b, c):
    """Assert partial(...,1 control) == cdl.stats.partial_spearman."""
    from cdl.stats import partial_spearman
    mine, theirs = partial(a, b, c), partial_spearman(a, b, c)
    assert abs(mine - theirs) < 1e-12, (mine, theirs)
    return True
