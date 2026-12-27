#!/usr/bin/env python3
"""WP-3: three mechanistically distinct group-level importance estimators, each reduced
to an effective dimensionality by the SAME participation-ratio functional
    d_eff = 1 / sum_g p_g^2 ,  p_g = w_g / sum_g w_g
so that the three numbers are directly comparable.

Estimator 1  RF    -- the published estimator: random-forest MEAN DECREASE IN IMPURITY,
                      summed within design-variable groups, measured IN-SAMPLE.
                      Byte-for-byte the same computation as cdl.effective_dim.effective_d
                      except n_jobs=1 (n_jobs only controls parallelism in sklearn's forest
                      builder; with a fixed random_state the fitted forest and therefore
                      feature_importances_ are identical -- asserted in
                      test_rf_matches_published()).

Estimator 2  PERM  -- GROUPED PERMUTATION IMPORTANCE. Same learner, different mechanism:
                      importance is the loss in HELD-OUT R^2 when a whole design-variable
                      group (all one-hot columns of that group together) is permuted as a
                      unit. Cross-fitted over K folds, averaged over R permutation repeats.
                      Mechanism: prediction error on unseen designs, not node impurity on
                      training designs. Isolates exactly the impurity-bias failure mode
                      (high-cardinality/high-entropy columns attract splits).

Estimator 3  SOBOL -- VARIANCE-BASED (SOBOL) TOTAL-ORDER SENSITIVITY on an independent
                      surrogate. Different learner (histogram gradient boosting) AND a
                      different mechanism (conditional-variance decomposition). Discrete
                      and one-hot designs make classical Sobol awkward, so:
                        * the "input" for group g is its whole encoded block, resampled as
                          a UNIT from the empirical marginal of that block (rows of X
                          restricted to g's columns). A one-hot block therefore always
                          stays a legal one-hot vector.
                        * total-order indices are estimated with the Jansen pick-freeze
                          estimator on the surrogate,
                             S_Tg = E[(f(A) - f(A_B^g))^2] / (2 Var f)
                          where A, B are independent product-of-marginals samples.
                        * total order (not first order) is used so that interaction
                          variance is attributed to every group that takes part in it.
                      ASSUMPTIONS, stated honestly: (i) the surrogate is a faithful
                      stand-in for the landscape; (ii) design variables are independent,
                      because the pick-freeze sample is drawn from the PRODUCT of the
                      empirical marginals -- under correlated design variables the
                      product measure puts mass where no design was ever observed and the
                      surrogate must extrapolate; (iii) S_Tg do not sum to 1 under
                      interactions, so they are renormalised before the participation
                      ratio is taken (a monotone rescaling that leaves the ranking intact).

Estimator 4  VARPART (supplementary control) -- GIVEN-DATA first-order variance index:
                      eta^2 of y across the observed levels of each group (quantile bins
                      for continuous groups). No surrogate, no model, no resampling, so it
                      cannot extrapolate off the design manifold; but first-order only, so
                      it is blind to pure interaction. Included to diagnose whether any
                      SOBOL-vs-RF disagreement comes from the surrogate or from the
                      variance-based mechanism itself.

All estimators use n_jobs<=1 (the machine this was run on had ~2 of 10 cores free).
"""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
from sklearn.model_selection import KFold

# ----------------------------------------------------------------------------- shared
N_TREES = 300          # published estimator setting; reused by PERM for comparability
PERM_FOLDS = 3
PERM_REPEATS = 2
SOBOL_N = 512          # pick-freeze sample size per matrix
SOBOL_MAX_ITER = 600   # cap; early stopping normally halts far sooner


def participation_ratio(w):
    """d_eff = 1 / sum p^2 over NON-NEGATIVE group weights w (the paper's functional).

    Bounded above by len(w), with equality iff w is uniform -- this is why an estimated
    d_eff can never exceed the number of design-variable groups (nominal d)."""
    w = np.asarray(w, float)
    w = np.where(np.isfinite(w), w, 0.0)
    w = np.clip(w, 0.0, None)
    s = w.sum()
    if s <= 0:
        return float(len(w))
    p = w / s
    return float(1.0 / np.sum(p ** 2))


def group_index(groups):
    """Return (ordered unique group labels, list of column-index arrays)."""
    groups = list(groups)
    order = []
    seen = {}
    for g in groups:
        if g not in seen:
            seen[g] = len(order)
            order.append(g)
    cols = [[] for _ in order]
    for j, g in enumerate(groups):
        cols[seen[g]].append(j)
    return order, [np.asarray(c, int) for c in cols]


def _r2(yt, yp):
    yt = np.asarray(yt, float)
    yp = np.asarray(yp, float)
    sst = np.sum((yt - yt.mean()) ** 2)
    return np.nan if sst <= 0 else 1.0 - np.sum((yt - yp) ** 2) / sst


# ------------------------------------------------------------------ 1. RF (published)
def rf_group_importances(X, y, groups, seed=0, n_trees=N_TREES):
    rf = RandomForestRegressor(n_estimators=n_trees, random_state=seed, n_jobs=1).fit(X, y)
    imp = rf.feature_importances_.astype(float)
    g = pd.Series(imp).groupby(pd.Series(list(groups)), sort=False).sum()
    return g.index.tolist(), g.values.astype(float)


def eff_d_rf(X, y, groups, seed=0, n_trees=N_TREES):
    _, w = rf_group_importances(X, y, groups, seed=seed, n_trees=n_trees)
    return participation_ratio(w)


# -------------------------------------------------- 2. grouped permutation importance
PERM_BATCH_ROWS = 30000   # cap rows per rf.predict call; batching is ~4x faster than
                          # one call per permuted matrix (per-call overhead dominates)


def perm_group_importances(X, y, groups, seed=0, n_trees=N_TREES,
                           n_splits=PERM_FOLDS, n_repeats=PERM_REPEATS):
    """Mean held-out R^2 drop when each design-variable GROUP is permuted as a unit.

    Cross-fitted: the forest never sees the rows on which its importance is measured.
    Negative drops (group carries no out-of-sample signal) are clipped to 0 before the
    participation ratio, as required for a probability vector."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    names, cols = group_index(groups)
    n = X.shape[0]
    n_splits = int(min(n_splits, max(2, n // 20))) if n >= 40 else 2
    drops = np.zeros((len(names),), float)
    folds = 0
    kf = KFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for tr, te in kf.split(X):
        rf = RandomForestRegressor(n_estimators=n_trees, random_state=seed,
                                   n_jobs=1).fit(X[tr], y[tr])
        Xte = X[te]
        yte = y[te]
        nte = Xte.shape[0]
        base = _r2(yte, rf.predict(Xte))
        if not np.isfinite(base):
            continue
        rng = np.random.default_rng([seed, folds])
        sst = float(np.sum((yte - yte.mean()) ** 2))
        jobs = [(gi, r) for gi in range(len(cols)) for r in range(n_repeats)]
        per_batch = max(1, PERM_BATCH_ROWS // max(nte, 1))
        acc = np.zeros(len(cols))
        for b0 in range(0, len(jobs), per_batch):
            chunk = jobs[b0:b0 + per_batch]
            big = np.empty((len(chunk) * nte, X.shape[1]), float)
            for k, (gi, _r) in enumerate(chunk):
                blk = big[k * nte:(k + 1) * nte]
                blk[:] = Xte
                cidx = cols[gi]
                blk[:, cidx] = Xte[np.ix_(rng.permutation(nte), cidx)]
            pr = rf.predict(big)
            for k, (gi, _r) in enumerate(chunk):
                resid = yte - pr[k * nte:(k + 1) * nte]
                acc[gi] += base - (1.0 - float(np.sum(resid ** 2)) / sst)
        drops += acc / n_repeats
        folds += 1
    if folds == 0:
        return names, np.zeros(len(names))
    return names, drops / folds


def eff_d_perm(X, y, groups, seed=0, **kw):
    _, w = perm_group_importances(X, y, groups, seed=seed, **kw)
    return participation_ratio(w)


# --------------------------------------------- 3. variance-based (Sobol) total order
def _surrogate(n, seed, max_iter=SOBOL_MAX_ITER):
    """Surrogate capacity is CHOSEN BY EARLY STOPPING on held-out designs, not fixed:
    a surrogate that underfits concentrates the Sobol indices on a few groups and so
    understates d_eff, while one that overfits noise spreads them and overstates it.
    Below n = 150 designs an early-stopping split is too small to be stable, so a fixed
    small-capacity model is used instead and the leaf size is reduced so that the model
    can split at all (sklearn's default min_samples_leaf=20 makes a CONSTANT predictor
    at n = 32, which would silently return the fallback d_eff = number of groups)."""
    if n < 150:
        return HistGradientBoostingRegressor(
            max_iter=200, random_state=seed, early_stopping=False,
            min_samples_leaf=max(2, n // 10))
    return HistGradientBoostingRegressor(
        max_iter=max_iter, random_state=seed, early_stopping=True,
        validation_fraction=0.15, n_iter_no_change=20, min_samples_leaf=20)


def sobol_group_importances(X, y, groups, seed=0, n_mc=SOBOL_N,
                            max_iter=SOBOL_MAX_ITER, return_surrogate_r2=False):
    """Jansen total-order Sobol indices over design-variable groups, on a histogram
    gradient-boosting surrogate, with group blocks resampled as units from their
    empirical marginals."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    names, cols = group_index(groups)
    n = X.shape[0]
    # held-out fidelity of the surrogate: the reliability diagnostic for this estimator
    cut = int(0.75 * n)
    perm0 = np.random.default_rng([seed, 17]).permutation(n)
    tr, te = perm0[:cut], perm0[cut:]
    try:
        sur_r2 = float(_r2(y[te], _surrogate(len(tr), seed, max_iter)
                           .fit(X[tr], y[tr]).predict(X[te])))
    except Exception:                                          # noqa: BLE001
        sur_r2 = np.nan
    sur = _surrogate(n, seed, max_iter).fit(X, y)
    rng = np.random.default_rng([seed, 991])
    m = int(min(n_mc, 4096))
    # product-of-marginals samples: for each group, draw its block from a DIFFERENT row
    A = np.empty((m, X.shape[1]), float)
    B = np.empty((m, X.shape[1]), float)
    for cidx in cols:
        A[:, cidx] = X[rng.integers(0, n, m)][:, cidx]
        B[:, cidx] = X[rng.integers(0, n, m)][:, cidx]
    fA = sur.predict(A)
    fB = sur.predict(B)
    var = np.var(np.concatenate([fA, fB]))
    if var <= 0:
        out = np.zeros(len(names))
        return (names, out, sur_r2) if return_surrogate_r2 else (names, out)
    st = np.zeros(len(names))
    for gi, cidx in enumerate(cols):
        AB = A.copy()
        AB[:, cidx] = B[:, cidx]           # "freeze" everything but group gi
        st[gi] = np.mean((fA - sur.predict(AB)) ** 2) / (2.0 * var)
    st = np.clip(st, 0.0, None)
    return (names, st, sur_r2) if return_surrogate_r2 else (names, st)


def eff_d_sobol(X, y, groups, seed=0, **kw):
    kw.pop("return_surrogate_r2", None)
    _, w = sobol_group_importances(X, y, groups, seed=seed, **kw)
    return participation_ratio(w)


# ----------------------------------- 4. given-data first-order variance share (eta^2)
def varpart_group_importances(X, y, groups, n_bins=6):
    """Model-free first-order variance share per group: eta^2 of y across the group's
    observed levels. One-hot blocks define levels exactly (which column is 1, or the
    reference level if none); continuous columns are quantile-binned."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    names, cols = group_index(groups)
    grand = y.mean()
    sst = float(np.sum((y - grand) ** 2))
    out = np.zeros(len(names))
    if sst <= 0:
        return names, out
    for gi, cidx in enumerate(cols):
        Xg = X[:, cidx]
        binary_block = np.all(np.isin(Xg, (0.0, 1.0)))
        if binary_block and Xg.shape[1] >= 1:
            lab = np.where(Xg.sum(1) > 0, Xg.argmax(1) + 1, 0)
        elif Xg.shape[1] == 1:
            v = Xg[:, 0]
            u = np.unique(v)
            if u.size <= n_bins:
                lab = np.searchsorted(u, v)
            else:
                qs = np.quantile(v, np.linspace(0, 1, n_bins + 1)[1:-1])
                lab = np.searchsorted(qs, v)
        else:
            lab = np.unique(Xg, axis=0, return_inverse=True)[1]
        ssb = 0.0
        for L in np.unique(lab):
            mk = lab == L
            ssb += mk.sum() * (y[mk].mean() - grand) ** 2
        out[gi] = ssb / sst
    return names, out


def eff_d_varpart(X, y, groups, **kw):
    _, w = varpart_group_importances(X, y, groups, **kw)
    return participation_ratio(w)


# ------------------------------------------------------------------------- all at once
def all_estimators(X, y, groups, seed=0, want=("rf", "perm", "sobol", "varpart"),
                   perm_kw=None, sobol_kw=None):
    """Returns dict with d_eff per estimator and the raw group-importance vectors."""
    res = {"n": int(X.shape[0]), "n_cols": int(X.shape[1]),
           "nom_d": int(len(group_index(groups)[0]))}
    imps = {}
    if "rf" in want:
        nm, w = rf_group_importances(X, y, groups, seed=seed)
        imps["rf"] = (nm, w); res["eff_d_rf"] = participation_ratio(w)
    if "perm" in want:
        nm, w = perm_group_importances(X, y, groups, seed=seed, **(perm_kw or {}))
        imps["perm"] = (nm, w); res["eff_d_perm"] = participation_ratio(w)
        res["perm_frac_nonpos"] = float(np.mean(w <= 0))
    if "sobol" in want:
        nm, w, sr2 = sobol_group_importances(X, y, groups, seed=seed,
                                             return_surrogate_r2=True, **(sobol_kw or {}))
        imps["sobol"] = (nm, w); res["eff_d_sobol"] = participation_ratio(w)
        res["sobol_surrogate_r2"] = float(sr2)
        res["sobol_sum_ST"] = float(np.sum(w))
    if "varpart" in want:
        nm, w = varpart_group_importances(X, y, groups)
        imps["varpart"] = (nm, w); res["eff_d_varpart"] = participation_ratio(w)
    return res, imps


# -------------------------------------------------------------------------- self-test
def test_rf_matches_published():
    """n_jobs does not change the fitted forest: eff_d_rf == cdl.effective_dim.effective_d."""
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                    "..", "analysis-base", "src"))
    from cdl.effective_dim import effective_d
    rng = np.random.default_rng(0)
    X = rng.random((200, 9))
    y = X[:, 0] * 2 + X[:, 1] + rng.normal(0, .1, 200)
    groups = [f"g{i}" for i in range(9)]
    a = effective_d(X, y, groups, seed=7)
    b = eff_d_rf(X, y, groups, seed=7)
    assert abs(a - b) < 1e-12, (a, b)
    return a, b


if __name__ == "__main__":
    print("RF n_jobs invariance:", test_rf_matches_published())
