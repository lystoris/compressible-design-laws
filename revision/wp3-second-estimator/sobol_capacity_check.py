#!/usr/bin/env python3
"""WP-3: how much does the Sobol d_eff depend on the SURROGATE's capacity?

The variance-based estimator is the only one of the three that needs a surrogate, so its
headline risk is that the number reported is a property of the surrogate rather than of
the landscape. This script measures that directly: for a spanning set of landscapes, the
Sobol d_eff is recomputed with a deliberately under-powered surrogate (max_iter 25, 50,
150, no early stopping) and with the production setting (early stopping on 15 % of
designs, max_iter cap 600), alongside the surrogate's held-out R^2.

Run:  /usr/bin/python3 sobol_capacity_check.py
Out:  sobol_capacity_check.csv
"""
from __future__ import annotations

import os
import time
import warnings

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor

import wp3_estimators as E
import wp3_loaders as L

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
POP = os.path.join(HERE, "..", "wp1-panel-reconciliation", "population_after_t3.csv")
OUT = os.path.join(HERE, "sobol_capacity_check.csv")
SEED = 3

LANDSCAPES = ["beta-carotene", "poelwijk", "PHOT_CHLRE_Chen_2023",
              "SPTN1_CHICK_Tsuboyama_2023_1TUD", "A4_HUMAN_Seuma_2022",
              "GCN4_YEAST_Staller_2018"]


def fixed_capacity_sobol(X, y, groups, seed, max_iter):
    """Same pick-freeze machinery, but with a surrogate of FIXED (small) capacity."""
    names, cols = E.group_index(groups)
    n = X.shape[0]
    mk = lambda: HistGradientBoostingRegressor(          # noqa: E731
        max_iter=max_iter, random_state=seed, early_stopping=False,
        min_samples_leaf=max(2, min(20, n // 10)))
    cut = int(0.75 * n)
    p0 = np.random.default_rng([seed, 17]).permutation(n)
    tr, te = p0[:cut], p0[cut:]
    r2 = float(E._r2(y[te], mk().fit(X[tr], y[tr]).predict(X[te])))
    sur = mk().fit(X, y)
    rng = np.random.default_rng([seed, 991])
    m = min(E.SOBOL_N, 4096)
    A = np.empty((m, X.shape[1]))
    B = np.empty((m, X.shape[1]))
    for c in cols:
        A[:, c] = X[rng.integers(0, n, m)][:, c]
        B[:, c] = X[rng.integers(0, n, m)][:, c]
    fA, fB = sur.predict(A), sur.predict(B)
    var = np.var(np.concatenate([fA, fB]))
    st = np.zeros(len(names))
    if var > 0:
        for gi, c in enumerate(cols):
            AB = A.copy()
            AB[:, c] = B[:, c]
            st[gi] = np.mean((fA - sur.predict(AB)) ** 2) / (2 * var)
    return E.participation_ratio(np.clip(st, 0, None)), r2


def main():
    pop = pd.read_csv(POP).set_index("id")
    rows = []
    for did in LANDSCAPES:
        r = pop.loc[did]
        X, y, feat, groups, nomd = L.load_landscape(did, r["source"], seed=SEED)
        for mi in (25, 50, 150):
            t0 = time.time()
            v, r2 = fixed_capacity_sobol(X, y, groups, SEED, mi)
            rows.append(dict(id=did, nom_d=int(nomd), N=int(X.shape[0]),
                             setting=f"fixed_max_iter_{mi}", eff_d_sobol=round(v, 3),
                             surrogate_r2_holdout=round(r2, 4),
                             eff_d_rf=r["eff_d"], runtime_s=round(time.time() - t0, 1)))
            print(rows[-1], flush=True)
        t0 = time.time()
        nm, w, r2 = E.sobol_group_importances(X, y, groups, seed=SEED,
                                              return_surrogate_r2=True)
        rows.append(dict(id=did, nom_d=int(nomd), N=int(X.shape[0]),
                         setting="production_early_stopped",
                         eff_d_sobol=round(E.participation_ratio(w), 3),
                         surrogate_r2_holdout=round(float(r2), 4),
                         eff_d_rf=r["eff_d"], runtime_s=round(time.time() - t0, 1)))
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
