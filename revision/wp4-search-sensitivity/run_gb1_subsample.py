#!/usr/bin/env python3
"""WP-4: what actually separates GB1's two compressibility values?

WP-1's encoding_comparison.csv records GB1 twice -- once through the curated
driver (r2 = -0.114 at t3) and once through the ProteinGym driver (-0.457) --
at essentially the same effective dimensionality, and the brief for this package
described the pair as the same landscape under two ENCODINGS.  It is not:
  * data/cleaned/gb1.csv and data/proteingym/.../SPG1_STRSG_Wu_2016.csv hold the
    same 149,360 mutants with the same scores (the curated file is the
    ProteinGym file with DMS_score renamed and the sequence column dropped);
  * cdl.encoding.load(enc="mutation_list") and run_proteingym.load_assay build
    the same per-position amino-acid one-hot, dropping one reference level per
    position.
The only difference between the two drivers is the subsample cap: max_n = 2000
for the curated panel, 1500 for ProteinGym.

This script tests that:
  (1) matched cap + matched seed -> the two loaders agree exactly;
  (2) the published pair is reproduced by the cap alone;
  (3) how large the subsampling variance of GB1's compressibility actually is,
      over 20 subsample seeds at each cap.

Usage:
  PYTHONPATH=../analysis-base/src:../analysis-base/scripts \
  /usr/bin/python3 run_gb1_subsample.py
"""
from __future__ import annotations
import json
import os
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
import srsens as S  # noqa: E402
from cdl.encoding import load  # noqa: E402
from run_proteingym import load_assay  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = S.BASE
CLEANED = os.path.join(BASE, "data", "cleaned")
PG = os.path.join(BASE, "data", "proteingym")
TRAJ_SEED = {"t1": 1, "t2": 2, "t3": 3}


def score(X, y, feat):
    lib, fb = S.published_library(X)
    return S.run_sr(X, y, feat, library=lib, budget=10, selector="greedy",
                    topk=S.TOPK)["r2"], lib


def main():
    rows = []
    # ---- (1)+(2): the two loaders, crossed with the two caps ----------------
    for traj, seed in TRAJ_SEED.items():
        for cap in (1500, 2000):
            Xc, yc, fc, gc, nc = load(os.path.join(CLEANED, "gb1.csv"),
                                      "mutation_list", max_n=cap, seed=seed)
            r_c, lib_c = score(Xc, yc, fc)
            Xp, yp, fp, gp, npd = load_assay("SPG1_STRSG_Wu_2016", PG, cap, seed)
            r_p, lib_p = score(Xp, yp, fp)
            identical = (Xc.shape == Xp.shape and np.array_equal(Xc, Xp)
                         and np.allclose(yc, yp))
            rows.append(dict(traj=traj, seed=seed, max_n=cap,
                             curated_loader_r2=round(r_c, 4),
                             pg_loader_r2=round(r_p, 4),
                             design_matrices_identical=bool(identical),
                             cols_curated=Xc.shape[1], cols_pg=Xp.shape[1],
                             rows_curated=len(yc), rows_pg=len(yp)))
            print("%s cap=%4d  curated=%+.4f  pg=%+.4f  identical_X=%s"
                  % (traj, cap, r_c, r_p, identical), flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(HERE, "gb1_loader_vs_cap.csv"),
                              index=False)

    # ---- (3): subsampling variance at each cap -----------------------------
    var_rows = []
    for cap in (1500, 2000):
        vals = []
        for sd in range(1, 21):
            X, y, f, g, nd = load_assay("SPG1_STRSG_Wu_2016", PG, cap, sd)
            r, _ = score(X, y, f)
            vals.append(r)
            var_rows.append(dict(max_n=cap, seed=sd, r2=round(r, 4)))
        vals = np.array(vals)
        print("cap=%4d over 20 seeds: mean %+.3f  sd %.3f  range [%+.3f, %+.3f]"
              % (cap, vals.mean(), vals.std(ddof=1), vals.min(), vals.max()),
              flush=True)
    v = pd.DataFrame(var_rows)
    v.to_csv(os.path.join(HERE, "gb1_subsample_variance.csv"), index=False)
    summ = {}
    for cap, s in v.groupby("max_n"):
        summ["cap_%d" % cap] = dict(mean=float(s.r2.mean()), sd=float(s.r2.std(ddof=1)),
                                    lo=float(s.r2.min()), hi=float(s.r2.max()),
                                    n_seeds=int(len(s)),
                                    n_negative=int((s.r2 < 0).sum()))
    json.dump(summ, open(os.path.join(HERE, "gb1_subsample_variance.json"), "w"),
              indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
