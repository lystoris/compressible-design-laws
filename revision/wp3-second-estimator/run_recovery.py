#!/usr/bin/env python3
"""WP-3 Task D: recovery of a KNOWN effective dimensionality, for all three estimators,
including the adversarial random-GP family (Figure S2 -> main text).

Families
  additive            y = sum_j x_j                      over the d_eff active variables
  michaelis_menten    y = sum_j x_j/(K+x_j), K=0.5
  random_gp           y = random Fourier feature GP, length-scale omega ~ N(0,1.5^2)
                      -- the published Fig S2 parameterisation
  random_gp_adv       same, omega ~ N(0,3.0^2)  -> rougher, higher-frequency landscape;
                      the ADVERSARIAL member. A rough GP has strong high-order interaction
                      structure and weak marginal structure, which is the regime where a
                      greedy impurity-based estimator is expected to fail.

The published builder (analysis-base/scripts/build_calibration_data.py) seeded each cell
with Python's built-in hash((family, d_eff, rep)), which is salted per process by
PYTHONHASHSEED: the committed figures/data/figS_calibration.csv is therefore NOT
bit-reproducible. This script replaces that with an explicit integer seed tuple; the
published random_gp numbers are quoted in the write-up from the committed CSV and
re-derived here under the deterministic seeding.

Run:  /usr/bin/python3 run_recovery.py --reps 12
Out:  recovery_raw.csv, recovery_summary.csv, run_recovery.log
"""
from __future__ import annotations

import argparse
import os
import time
import warnings

import numpy as np
import pandas as pd

import wp3_estimators as E

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "recovery_raw.csv")
SUMM = os.path.join(HERE, "recovery_summary.csv")
LOG = os.path.join(HERE, "run_recovery.log")

D_NOM = 12
D_EFF_SET = [2, 3, 5, 9]
FAMILIES = ["additive", "michaelis_menten", "random_gp", "random_gp_adv"]
N = 500
NOISE = 0.10
GP_OMEGA = {"random_gp": 1.5, "random_gp_adv": 3.0}
FAM_CODE = {f: i for i, f in enumerate(FAMILIES)}


def log(m):
    with open(LOG, "a") as f:
        f.write(m + "\n")
    print(m, flush=True)


def make_y(family, Xa, rng):
    d_eff = Xa.shape[1]
    if family == "additive":
        return Xa @ np.ones(d_eff)
    if family == "michaelis_menten":
        return (Xa / (0.5 + Xa)).sum(axis=1)
    if family in GP_OMEGA:
        M = 40
        omega = rng.normal(size=(d_eff, M)) * GP_OMEGA[family]
        b = rng.uniform(0, 2 * np.pi, size=M)
        a = rng.normal(size=M)
        return np.cos(Xa @ omega + b) @ a
    raise ValueError(family)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=12)
    ap.add_argument("--seed", type=int, default=3)
    args = ap.parse_args()

    rows = []
    t0 = time.time()
    for family in FAMILIES:
        for d_eff in D_EFF_SET:
            for rep in range(args.reps):
                rng = np.random.default_rng([args.seed, FAM_CODE[family], d_eff, rep])
                X = rng.random((N, D_NOM))
                y = make_y(family, X[:, :d_eff], rng)
                y = y + rng.normal(0, NOISE * (y.std() + 1e-9), N)
                groups = [f"g{i}" for i in range(D_NOM)]
                cell_seed = int(args.seed * 1000 + rep)
                res, _ = E.all_estimators(X, y, groups, seed=cell_seed)
                rows.append(dict(family=family, d_nom=D_NOM, d_eff_set=d_eff, rep=rep,
                                 eff_d_rf=round(res["eff_d_rf"], 4),
                                 eff_d_perm=round(res["eff_d_perm"], 4),
                                 eff_d_sobol=round(res["eff_d_sobol"], 4),
                                 eff_d_varpart=round(res["eff_d_varpart"], 4),
                                 sobol_surrogate_r2=round(res["sobol_surrogate_r2"], 4)))
            sub = pd.DataFrame([r for r in rows
                                if r["family"] == family and r["d_eff_set"] == d_eff])
            log(f"{family:17s} true={d_eff:2d}  "
                + "  ".join(f"{k.replace('eff_d_',''):7s}={sub[k].median():6.2f}"
                            f"[{sub[k].min():5.2f},{sub[k].max():6.2f}]"
                            for k in ["eff_d_rf", "eff_d_perm", "eff_d_sobol",
                                      "eff_d_varpart"])
                + f"  ({time.time()-t0:.0f}s)")

    df = pd.DataFrame(rows)
    df.to_csv(RAW, index=False)

    out = []
    for (fam, de), sub in df.groupby(["family", "d_eff_set"]):
        for est in ["rf", "perm", "sobol", "varpart"]:
            v = sub[f"eff_d_{est}"].values
            out.append(dict(family=fam, d_eff_true=de, estimator=est, n=len(v),
                            median=round(float(np.median(v)), 3),
                            mean=round(float(np.mean(v)), 3),
                            sd=round(float(np.std(v, ddof=1)), 3),
                            q25=round(float(np.percentile(v, 25)), 3),
                            q75=round(float(np.percentile(v, 75)), 3),
                            vmin=round(float(v.min()), 3), vmax=round(float(v.max()), 3),
                            bias_median=round(float(np.median(v) - de), 3),
                            rel_bias=round(float((np.median(v) - de) / de), 4)))
    pd.DataFrame(out).to_csv(SUMM, index=False)
    log(f"[done] {len(df)} cells in {(time.time()-t0)/60:.1f} min -> {RAW}, {SUMM}")


if __name__ == "__main__":
    main()
