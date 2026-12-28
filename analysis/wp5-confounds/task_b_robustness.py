#!/usr/bin/env python3
"""
WP-5 Task B robustness: is the POSITIVE partial rho(compressibility, nominal d |
effective d) an artefact of linear adjustment on ranks?

A referee can reasonably object that residualising rank(nominal d) on a LINEAR
function of rank(effective d) leaves curvature in the residual, and that the
positive partial is just that leftover curvature. Three checks:

  1. flexible adjustment: add rank(eff_d)^2 and rank(eff_d)^3 to the control set;
  2. spline-free adjustment: residualise on effective-d DECILE dummies (no functional
     form at all -- a within-decile comparison);
  3. the same for the redundancy index eff_d/nom_d.

Also reports, for the write-up, a matched pair of landscapes at the same effective
dimensionality but very different nominal dimensionality.

Run:  OMP_NUM_THREADS=1 /usr/bin/python3 <this file>
"""
from __future__ import annotations
import os
import json

import numpy as np
import pandas as pd
from scipy import stats

# Paths resolve from this file's location, so the script runs from any checkout.
# REVROOT is analysis/ (this subtree); REPO is the repository root.
_HERE = os.path.dirname(os.path.abspath(__file__))
REVROOT = os.path.dirname(_HERE)
REPO = os.path.dirname(REVROOT)
BASE = REVROOT
WP1 = os.path.join(BASE, "wp1-panel-reconciliation")
OUT = os.path.join(BASE, "wp5-confounds")
SEED = 20261217
N_PERM = 200_000
TRAJ = ["t1", "t2", "t3"]


def resid(u, Z):
    beta, *_ = np.linalg.lstsq(Z, u, rcond=None)
    return u - Z @ beta


def partial_from_Z(a, b, Z):
    ra, rb = stats.rankdata(a), stats.rankdata(b)
    xa, xb = resid(ra, Z), resid(rb, Z)
    if xa.std() < 1e-12 or xb.std() < 1e-12:
        return np.nan
    return float(np.corrcoef(xa, xb)[0, 1])


def perm_p(a, b, Z, r_obs, seed):
    rng = np.random.default_rng(seed)
    n = len(a)
    xa = resid(stats.rankdata(a), Z)
    xb = resid(stats.rankdata(b), Z)
    xa = xa - xa.mean()
    da = np.sqrt((xa ** 2).sum())
    cnt = 0
    done = 0
    while done < N_PERM:
        blk = min(20_000, N_PERM - done)
        P = np.argsort(rng.random((blk, n)), axis=1)
        XB = xb[P]
        XB = XB - XB.mean(axis=1, keepdims=True)
        rr = (XB @ xa) / (da * np.sqrt((XB ** 2).sum(axis=1)))
        cnt += int(np.sum(np.abs(rr) >= abs(r_obs) - 1e-12))
        done += blk
    return float((cnt + 1) / (N_PERM + 1))


def main():
    w = pd.read_csv(os.path.join(OUT, "encoded_width.csv"))
    rows = []
    for t in TRAJ:
        d = pd.read_csv(os.path.join(WP1, "population_after_%s.csv" % t))
        d = d.merge(w[w.traj == t][["id", "p_encoded"]], on="id")
        d["redundancy"] = d.eff_d / d.nom_d
        n = len(d)
        re_ = stats.rankdata(d.eff_d.values)
        rz = (re_ - re_.mean()) / re_.std()
        designs = {
            "linear (published form)": np.column_stack([np.ones(n), rz]),
            "cubic in rank(eff_d)": np.column_stack([np.ones(n), rz, rz ** 2, rz ** 3]),
        }
        dec = pd.qcut(d.eff_d, 10, labels=False, duplicates="drop")
        D = pd.get_dummies(dec, drop_first=True).to_numpy(float)
        designs["effective-d decile dummies (no functional form)"] = \
            np.column_stack([np.ones(n), D])
        for xname in ["nom_d", "redundancy"]:
            for dname, Z in designs.items():
                r = partial_from_Z(d.r2_law.values, d[xname].values.astype(float), Z)
                p = perm_p(d.r2_law.values, d[xname].values.astype(float), Z, r,
                           SEED + TRAJ.index(t))
                rows.append(dict(traj=t, x=xname, adjustment=dname, n=n,
                                 df_controls=Z.shape[1] - 1, rho=r, p_permutation=p))
                print("[%s] %-12s | %-48s rho=%+.4f  p_perm=%.3e"
                      % (t, xname, dname, r, p), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "taskB_robustness.csv"), index=False)

    summ = {}
    for (x, adj), g in df.groupby(["x", "adjustment"]):
        summ["%s | %s" % (x, adj)] = dict(
            rho_median=float(g.rho.median()), rho_min=float(g.rho.min()),
            rho_max=float(g.rho.max()), p_perm_max=float(g.p_permutation.max()))
    json.dump(summ, open(os.path.join(OUT, "taskB_robustness.json"), "w"), indent=2)
    print(json.dumps(summ, indent=2))

    # matched pair for the plain-language paragraph
    d = pd.read_csv(os.path.join(WP1, "population_after_t3.csv"))
    d["redundancy"] = d.eff_d / d.nom_d
    band = d[(d.eff_d > 3.5) & (d.eff_d < 4.5)].sort_values("nom_d")
    band[["id", "source", "nom_d", "eff_d", "redundancy", "r2_law", "r2_bb", "N"]].to_csv(
        os.path.join(OUT, "taskB_matched_pair_t3.csv"), index=False)
    print(band[["id", "nom_d", "eff_d", "redundancy", "r2_law"]].to_string(index=False))


if __name__ == "__main__":
    main()
