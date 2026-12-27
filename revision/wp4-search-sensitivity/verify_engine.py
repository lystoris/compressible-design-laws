#!/usr/bin/env python3
"""Verify the WP-4 vectorised greedy against the published implementation.

Two checks per dataset:
  1. term-for-term: greedy_select vs cdl.compressibility.greedy_sr_fit on one
     training split (same screened features, same library, same budget);
  2. end-to-end: run_sr under the published config vs the r2_law recorded in
     WP-1's reconciled panel (which came from cdl.compressibility.run_anchor).

Usage: PYTHONPATH=../analysis-base/src /usr/bin/python3 verify_engine.py
Seeds: trajectory t3 (seed 3) for subsampling; KFold random_state=0 (published).
"""
from __future__ import annotations
import json
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
import srsens as S  # noqa: E402
from cdl.compressibility import build_terms, greedy_sr_fit  # noqa: E402
from sklearn.model_selection import KFold  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
PANEL = os.path.join(os.path.dirname(HERE), "wp1-panel-reconciliation",
                     "population_after_t3.csv")

CASES = [("beta-carotene", "curated"), ("pca-paperA", "curated"),
         ("tryptophan", "curated"), ("gb1", "curated"),
         ("limonene", "curated"), ("jervis-RBS", "curated"),
         ("F7YBW8_MESOW_Aakre_2015", "ProteinGym"),
         ("RL20_AQUAE_Tsuboyama_2023_1GYZ", "ProteinGym")]


def main():
    panel = pd.read_csv(PANEL)
    rows = []
    for did, src in CASES:
        t0 = time.time()
        X, y, feat, groups, nomd = S.load_any(
            did, "curated" if src == "curated" else "pg", "t3")
        lib, frac_bin = S.published_library(X)
        # --- check 1: one training split, term-for-term
        kf = KFold(min(5, len(y)), shuffle=True, random_state=0)
        a, b = next(iter(kf.split(X)))
        Xtr, ytr = X[a], y[a]
        if X.shape[1] > S.TOPK:
            kp = S.screen(Xtr, ytr, S.TOPK)
            Xtr2, fn = Xtr[:, kp], [feat[i] for i in kp]
        else:
            Xtr2, fn = Xtr, list(feat)
        pub_terms = build_terms(Xtr2.shape[1], fn, lib == "inter_nl")
        t1 = time.time()
        pub_sel, mu, sd, lr = greedy_sr_fit(Xtr2, ytr, pub_terms, budget=10)
        t_pub = time.time() - t1
        my_terms = S.build_terms_spec(Xtr2.shape[1], fn, lib)
        Ttr = S.materialise(Xtr2, my_terms)
        costs = np.array([t["cost"] for t in my_terms], float)
        t1 = time.time()
        my_sel = S.greedy_select(Ttr, ytr, costs, 10)
        t_mine = time.time() - t1
        same_terms = ([t["name"] for t in pub_sel] ==
                      [my_terms[k]["name"] for k in my_sel])
        # --- check 2: end-to-end out-of-fold R2det vs the published panel
        t1 = time.time()
        r2_mine = S.run_sr(X, y, feat, library=lib, budget=10,
                           selector="greedy", topk=S.TOPK)["r2"]
        t_e2e = time.time() - t1
        pub_row = panel[panel.id == did]
        r2_pub = float(pub_row.r2_law.iloc[0]) if len(pub_row) else float("nan")
        rows.append(dict(id=did, source=src, N=len(y), cols=X.shape[1],
                         nom_d=nomd, frac_binary=round(frac_bin, 3), library=lib,
                         n_terms=len(my_terms),
                         pub_terms="; ".join(t["name"] for t in pub_sel),
                         my_terms="; ".join(my_terms[k]["name"] for k in my_sel),
                         same_terms=bool(same_terms),
                         r2_wp4=round(r2_mine, 6), r2_published=r2_pub,
                         abs_diff=round(abs(r2_mine - r2_pub), 6)
                         if r2_pub == r2_pub else float("nan"),
                         sec_pub_greedy_1fold=round(t_pub, 2),
                         sec_wp4_greedy_1fold=round(t_mine, 3),
                         sec_wp4_end_to_end=round(t_e2e, 2),
                         sec_total=round(time.time() - t0, 1)))
        print(json.dumps(rows[-1], indent=None), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(HERE, "engine_verification.csv"), index=False)
    print("\nterm-for-term agreement: %d/%d" % (df.same_terms.sum(), len(df)))
    print("max |r2_wp4 - r2_published| = %.6f (published panel rounds to 3 dp)"
          % np.nanmax(df.abs_diff.values))


if __name__ == "__main__":
    main()
