"""WP-4 search-sensitivity engine.

A vectorised re-implementation of the published bounded-complexity symbolic
regressor (cdl.compressibility.greedy_sr_fit) that exposes the three search
axes Referee 2 comment 3 asks about:

  * node budget L          (published: L_STAR = 10)
  * term library           (published: gated on frac_binary < 0.5)
  * selection method       (published: greedy forward selection)

The vectorised greedy is mathematically identical to the published one
(forward selection on OLS training R^2, same node accounting, same accept
threshold) but computes every candidate's gain in two matrix products per
step instead of fitting one LinearRegression per candidate per step.
`verify_engine.py` checks the equivalence numerically against the published
code before any result in this package is used.

No parallelism anywhere (n_jobs=1); the machine is saturated by other work.
"""
from __future__ import annotations

import itertools
import os
import sys

import numpy as np
from scipy import stats
from sklearn.model_selection import KFold

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(os.path.dirname(HERE), "analysis-base")
sys.path.insert(0, os.path.join(BASE, "src"))
sys.path.insert(0, os.path.join(BASE, "scripts"))

from cdl.stats import r2_det  # noqa: E402

GUARD = 1e-6          # the published 1/(x+g) guard
N_OUTER = 5           # published outer CV folds
TOPK = 40             # published prescreen

# ---------------------------------------------------------------- libraries

def build_terms_spec(d, fn, library):
    """Term library as (name, cost, kind, fn) dicts.

    library:
      'linear'      - main effects only
      'inter'       - main effects + pairwise products   (published, binary/one-hot
                      datasets: allow_nonlinear=False)
      'inter_nl'    - + reciprocals, squares and ratios   (published, continuous
                      datasets: allow_nonlinear=True)
    Costs and names are copied from cdl.compressibility.build_terms.
    """
    T = [dict(name=fn[i], cost=1, kind="linear", vars=(i,), fn=(lambda X, i=i: X[:, i]))
         for i in range(d)]
    if library == "linear":
        return T
    if library == "inter_nl":
        T += [dict(name="1/%s" % fn[i], cost=3, kind="recip", vars=(i,),
                   fn=(lambda X, i=i: 1.0 / (X[:, i] + GUARD))) for i in range(d)]
        T += [dict(name="%s^2" % fn[i], cost=3, kind="square", vars=(i,),
                   fn=(lambda X, i=i: X[:, i] ** 2)) for i in range(d)]
    T += [dict(name="%s*%s" % (fn[i], fn[j]), cost=3, kind="product", vars=(i, j),
               fn=(lambda X, i=i, j=j: X[:, i] * X[:, j]))
          for i, j in itertools.combinations(range(d), 2)]
    if library == "inter_nl":
        T += [dict(name="%s/%s" % (fn[i], fn[j]), cost=3, kind="ratio", vars=(i, j),
                   fn=(lambda X, i=i, j=j: X[:, i] / (X[:, j] + GUARD)))
              for i, j in itertools.permutations(range(d), 2)]
    return T


def materialise(X, terms):
    """n x T term matrix, non-finite -> 0 exactly as cdl.compressibility._design."""
    if not terms:
        return np.empty((X.shape[0], 0))
    M = np.column_stack([t["fn"](X) for t in terms])
    return np.where(np.isfinite(M), M, 0.0)


def nodes_of(terms):
    """Published node accounting: sum(cost) + len(terms)."""
    return sum(t["cost"] for t in terms) + len(terms)


# ---------------------------------------------------------------- selection

def _center(M, y):
    return M - M.mean(0), y - y.mean()


def greedy_select(Ttr, ytr, costs, budget, tol=1e-9, max_terms=None):
    """Forward selection maximising training OLS R^2 under the node budget.

    Equivalent to cdl.compressibility.greedy_sr_fit: at each step the candidate
    with the largest R^2 improvement is added if that improvement exceeds
    `tol`; candidates that would break the node budget are skipped; the loop
    stops when the budget is reached.  Implemented with incremental
    Gram-Schmidt so one step costs two matrix products.
    """
    n, p = Ttr.shape
    sst = float(np.sum((ytr - ytr.mean()) ** 2))
    if sst <= 0 or p == 0:
        return []
    # residualise on the intercept
    R = Ttr - Ttr.mean(0)
    ry = ytr - ytr.mean()
    col_scale = np.maximum((R ** 2).sum(0), 1e-300)
    sel = []
    used = np.zeros(p, bool)
    nodes = 0
    while True:
        add = costs + 1                       # node cost of adding each term
        feasible = (~used) & (nodes + add <= budget)
        if not feasible.any():
            break
        nrm = (R ** 2).sum(0)
        # a column that has collapsed into the span of the current basis
        # contributes no gain (matches lstsq on a collinear design)
        ok = feasible & (nrm > 1e-10 * col_scale)
        if not ok.any():
            break
        num = R.T @ ry
        gain = np.where(ok, num ** 2 / np.where(nrm > 0, nrm, 1.0), -np.inf)
        k = int(np.argmax(gain))
        if not np.isfinite(gain[k]) or gain[k] / sst <= tol:
            break
        q = R[:, k] / np.sqrt(nrm[k])
        R -= np.outer(q, q @ R)
        ry -= q * float(q @ ry)
        sel.append(k)
        used[k] = True
        nodes += int(costs[k]) + 1
        if nodes >= budget:
            break
        if max_terms is not None and len(sel) >= max_terms:
            break
    return sel


def lasso_select(Ttr, ytr, costs, budget, seed=0):
    """Regularised selection: LARS/LASSO entry order, truncated to the budget.

    Terms enter in the order the LASSO path admits them; we walk that order and
    keep a term when it still fits the node budget.  The final model is an OLS
    refit on the kept terms, so the only thing that differs from `greedy` is
    *which* terms are chosen, not how they are fitted.
    """
    from sklearn.linear_model import lars_path
    Rc, yc = _center(Ttr, ytr)
    sd = Rc.std(0)
    sd = np.where(sd < 1e-12, 1.0, sd)
    Rs = Rc / sd
    try:
        _, _, coefs = lars_path(Rs, yc, method="lasso",
                                max_iter=max(8, 4 * budget), eps=1e-12)
    except Exception:
        return []
    order = []
    seen = set()
    for j in range(coefs.shape[1]):
        for idx in np.nonzero(coefs[:, j])[0]:
            if idx not in seen:
                seen.add(int(idx))
                order.append(int(idx))
    sel = []
    nodes = 0
    for idx in order:
        c = int(costs[idx]) + 1
        if nodes + c <= budget:
            sel.append(idx)
            nodes += c
        if nodes >= budget:
            break
    return sel


def exhaustive_select(Ttr, ytr, costs, budget, max_terms=2):
    """Exhaustive search over all models of <= max_terms budget-feasible terms.

    Evaluates every 1- and 2-term model in the library exactly (closed-form OLS
    on the centred Gram matrix), so it is a strict upper bound on what greedy
    can reach at the same term count.  Used to test whether greedy's myopia
    costs anything.
    """
    n, p = Ttr.shape
    sst = float(np.sum((ytr - ytr.mean()) ** 2))
    if sst <= 0 or p == 0:
        return []
    Rc, yc = _center(Ttr, ytr)
    nrm = (Rc ** 2).sum(0)
    live = nrm > 1e-12 * np.maximum(nrm.max(), 1e-300)
    b = Rc.T @ yc
    best_sse = sst
    best = []
    # 1-term models
    g1 = np.where(live & (costs + 1 <= budget), b ** 2 / np.where(nrm > 0, nrm, 1), -np.inf)
    k1 = int(np.argmax(g1))
    if np.isfinite(g1[k1]) and g1[k1] > 0:
        best_sse = sst - g1[k1]
        best = [k1]
    if max_terms < 2:
        return best
    idx = np.nonzero(live)[0]
    # keep the pair search tractable: restrict to terms that fit in the budget
    idx = idx[costs[idx] + 1 <= budget]
    if idx.size < 2:
        return best
    G = Rc[:, idx].T @ Rc[:, idx]
    bb = b[idx]
    cst = costs[idx]
    nn = nrm[idx]
    m = idx.size
    ii, jj = np.triu_indices(m, 1)
    fit = (cst[ii] + 1) + (cst[jj] + 1) <= budget
    ii, jj = ii[fit], jj[fit]
    if ii.size == 0:
        return best
    a11, a22, a12 = nn[ii], nn[jj], G[ii, jj]
    det = a11 * a22 - a12 ** 2
    good = np.abs(det) > 1e-10 * np.abs(a11 * a22)
    b1, b2 = bb[ii], bb[jj]
    with np.errstate(divide="ignore", invalid="ignore"):
        c1 = (a22 * b1 - a12 * b2) / det
        c2 = (a11 * b2 - a12 * b1) / det
        red = c1 * b1 + c2 * b2          # SSE reduction of the pair
    red = np.where(good & np.isfinite(red), red, -np.inf)
    kp = int(np.argmax(red))
    if np.isfinite(red[kp]) and sst - red[kp] < best_sse - 1e-12:
        best = [int(idx[ii[kp]]), int(idx[jj[kp]])]
    return best


def greedy2_select(Ttr, ytr, costs, budget):
    """Greedy forward selection capped at two terms: the like-for-like comparison
    against exhaustive_select, isolating greedy's myopia from its term count."""
    return greedy_select(Ttr, ytr, costs, budget, max_terms=2)


SELECTORS = {"greedy": greedy_select, "lasso": lasso_select,
             "exh2": exhaustive_select, "greedy2": greedy2_select}


# ---------------------------------------------------------------- fit/predict

def ols_fit(Ttr_sel, ytr):
    n = Ttr_sel.shape[0]
    A = np.column_stack([np.ones(n), Ttr_sel])
    coef, _, _, _ = np.linalg.lstsq(A, ytr, rcond=None)
    return coef


def ols_pred(Tte_sel, coef):
    n = Tte_sel.shape[0]
    A = np.column_stack([np.ones(n), Tte_sel])
    return A @ coef


def screen(Xtr, ytr, k):
    """Published prescreen: |Spearman| per column, top k (cdl.compressibility.screen),
    vectorised (rankdata along axis 0 reproduces scipy.stats.spearmanr's
    average-rank treatment of ties)."""
    sd = Xtr.std(0)
    rx = stats.rankdata(Xtr, axis=0).astype(float)
    ry = stats.rankdata(ytr).astype(float)
    rx = rx - rx.mean(0)
    ry = ry - ry.mean()
    den = np.sqrt((rx ** 2).sum(0) * (ry ** 2).sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        sc = np.abs((rx.T @ ry) / den)
    sc = np.where(sd > 1e-12, sc, 0.0)
    sc = np.nan_to_num(sc)
    return np.argsort(-sc)[:k]


def apply_cost_model(costs, cost_model):
    """Term-cost schedule.  'published': variable 1, every other operator 3
    (cdl.compressibility.build_terms).  'uniform': every term costs 1, so the
    budget constrains term COUNT only.  'steep': non-linear terms cost 5."""
    if cost_model == "published":
        return costs
    if cost_model == "uniform":
        return np.ones_like(costs)
    if cost_model == "steep":
        return np.where(costs > 1, 5.0, 1.0)
    raise ValueError(cost_model)


def run_sr(X, y, feat, library="inter", budget=10, selector="greedy",
           topk=TOPK, seed=0, return_laws=False, cost_model="published"):
    """Out-of-fold R2det of the bounded-complexity law under one search config.

    The CV splitter, prescreen and node accounting are the published ones; only
    budget / library / selector vary.  Returns (r2det, info).
    """
    n, d = X.shape
    nf = min(N_OUTER, n) if n >= N_OUTER else max(2, n // 2)
    kf = KFold(nf, shuffle=True, random_state=0)
    oof = np.full(n, np.nan)
    laws = []
    for a, b in kf.split(X):
        Xtr, Xte, ytr = X[a], X[b], y[a]
        if topk and d > topk:
            kp = screen(Xtr, ytr, topk)
            Xtr2, Xte2, fn = Xtr[:, kp], Xte[:, kp], [feat[i] for i in kp]
        else:
            Xtr2, Xte2, fn = Xtr, Xte, list(feat)
        terms = build_terms_spec(Xtr2.shape[1], fn, library)
        Ttr = materialise(Xtr2, terms)
        costs = apply_cost_model(
            np.array([t["cost"] for t in terms], float), cost_model)
        sel = SELECTORS[selector](Ttr, ytr, costs, budget)
        if not sel:
            oof[b] = ytr.mean()
            laws.append(dict(terms=[], coef=[float(ytr.mean())], nodes=0))
            continue
        Tte = materialise(Xte2, [terms[k] for k in sel])
        coef = ols_fit(Ttr[:, sel], ytr)
        oof[b] = ols_pred(Tte, coef)
        laws.append(dict(terms=[terms[k]["name"] for k in sel],
                         kinds=[terms[k]["kind"] for k in sel],
                         coef=[float(c) for c in coef],
                         nodes=int(nodes_of([terms[k] for k in sel]))))
    out = dict(r2=float(r2_det(y, oof)))
    if return_laws:
        out["laws"] = laws
        out["oof"] = oof
    return out


# ---------------------------------------------------------------- data access

def load_curated(did, traj, data_dir=None, max_n=2000):
    """Curated dataset exactly as scripts/run_panel.py loads it (max_n=2000)."""
    import pandas as pd
    from cdl.encoding import load
    data_dir = data_dir or os.path.join(BASE, "data", "cleaned")
    man = pd.read_csv(os.path.join(data_dir, "manifest.csv"))
    enc = man[man.id == did].iloc[0]["encoding"]
    seed = {"t1": 1, "t2": 2, "t3": 3}.get(traj, 0)
    return load(os.path.join(data_dir, "%s.csv" % did), enc, max_n=max_n, seed=seed)


def load_pg(did, traj, data_dir=None, max_n=1500):
    """ProteinGym assay exactly as scripts/run_proteingym.py loads it (max_n=1500)."""
    from run_proteingym import load_assay
    data_dir = data_dir or os.path.join(BASE, "data", "proteingym")
    seed = {"t1": 1, "t2": 2, "t3": 3}.get(traj, 0)
    return load_assay(did, data_dir, max_n, seed)


def load_any(did, source, traj):
    if source == "curated":
        return load_curated(did, traj)
    return load_pg(did, traj)


def published_library(X):
    """The published gate: reciprocal/ratio terms iff fewer than half the encoded
    columns are binary (scripts/run_panel.py).  ProteinGym hard-codes
    allow_nonlinear=False, which this reproduces because its columns are one-hot."""
    frac_binary = float(np.mean([(np.unique(X[:, j]).size <= 2)
                                 for j in range(X.shape[1])]))
    return ("inter_nl" if frac_binary < 0.5 else "inter"), frac_binary
