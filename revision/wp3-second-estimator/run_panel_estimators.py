#!/usr/bin/env python3
"""WP-3 Task A: compute all three (+1 control) effective-dimensionality estimators for
every landscape of the n=79 de-duplicated panel, on EXACTLY the published t3 design
subsample, and write per-landscape group-importance vectors for rank-stability analysis.

Landscapes are processed in a SPANNING order (van der Corput over the eff_d-sorted list),
so that if the run has to be cut short the completed prefix still covers the whole
effective-dimensionality range rather than only the cheap low-d landscapes.

Run (seed 3 == trajectory t3):
  cd wp3-second-estimator
  /usr/bin/python3 run_panel_estimators.py --seed 3
Outputs (incremental, one row appended per landscape):
  per_landscape_estimators.csv      d_eff from all estimators + diagnostics
  group_importances.npz             per-landscape importance vectors, all estimators
  run_panel_estimators.log          progress log
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd

import wp3_estimators as E
import wp3_loaders as L

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
POP = os.path.join(HERE, "..", "wp1-panel-reconciliation", "population_after_t3.csv")
OUT_CSV = os.path.join(HERE, "per_landscape_estimators.csv")
OUT_NPZ = os.path.join(HERE, "group_importances.npz")
LOG = os.path.join(HERE, "run_panel_estimators.log")

COLS = ["id", "source", "group", "nom_d", "N", "r2_law", "r2_bb",
        "eff_d_published", "eff_d_rf", "eff_d_perm", "eff_d_sobol", "eff_d_varpart",
        "n_cols", "perm_frac_nonpos", "sobol_surrogate_r2_holdout", "sobol_sum_ST",
        "rho_rf_perm", "rho_rf_sobol", "rho_perm_sobol", "rho_rf_varpart",
        "top5_jacc_rf_perm", "top5_jacc_rf_sobol", "runtime_s"]


def vdc_order(n):
    """Maximin (farthest-point) ordering of ranks 0..n-1: median first, then the two
    extremes, then always the rank farthest from everything already chosen. Any prefix
    therefore spans the whole effective-dimensionality range, endpoints included, so a
    truncated run is still a representative subset rather than a cheap-landscape subset."""
    if n <= 0:
        return []
    out = [(n - 1) // 2]
    if n > 1:
        out += [0, n - 1]
    out = out[:n]
    chosen = set(out)
    while len(out) < n:
        best, bestd = None, -1
        for i in range(n):
            if i in chosen:
                continue
            d = min(abs(i - j) for j in out)
            if d > bestd:
                best, bestd = i, d
        chosen.add(best)
        out.append(best)
    return out


def log(msg):
    with open(LOG, "a") as f:
        f.write(msg + "\n")
    print(msg, flush=True)


def spearman(a, b):
    from scipy import stats
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if a.size < 3 or np.std(a) == 0 or np.std(b) == 0:
        return np.nan
    return float(stats.spearmanr(a, b).correlation)


def top_jacc(a, b, k=5):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    k = int(min(k, a.size))
    if k < 1:
        return np.nan
    sa = set(np.argsort(-a)[:k].tolist())
    sb = set(np.argsort(-b)[:k].tolist())
    return len(sa & sb) / len(sa | sb)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--only", default="")
    ap.add_argument("--max-minutes", type=float, default=600.0)
    args = ap.parse_args()

    pop = pd.read_csv(POP).sort_values("eff_d").reset_index(drop=True)
    order = vdc_order(len(pop))
    todo = [pop.iloc[i] for i in order]
    if args.only:
        keep = set(args.only.split(","))
        todo = [r for r in todo if r["id"] in keep]
    if args.limit:
        todo = todo[: args.limit]

    done = set()
    if os.path.exists(OUT_CSV):
        done = set(pd.read_csv(OUT_CSV)["id"].tolist())
        log(f"[resume] {len(done)} landscapes already in {os.path.basename(OUT_CSV)}")
    else:
        pd.DataFrame(columns=COLS).to_csv(OUT_CSV, index=False)

    store = {}
    if os.path.exists(OUT_NPZ):
        store = dict(np.load(OUT_NPZ, allow_pickle=True))

    t_start = time.time()
    log(f"[start] {time.strftime('%H:%M:%S')} seed={args.seed} n_todo={len(todo)}")
    for k, r in enumerate(todo):
        did = r["id"]
        if did in done:
            continue
        if (time.time() - t_start) / 60.0 > args.max_minutes:
            log(f"[budget] stopping after {k} landscapes ({args.max_minutes} min cap)")
            break
        t0 = time.time()
        try:
            X, y, feat, groups, nomd = L.load_landscape(did, r["source"], seed=args.seed)
            res, imps = E.all_estimators(X, y, groups, seed=args.seed)
            names = imps["rf"][0]
            # all estimators return groups in first-appearance order; assert alignment
            for kk in imps:
                assert list(imps[kk][0]) == list(names), (did, kk)
            w = {kk: imps[kk][1] for kk in imps}
            row = dict(id=did, source=r["source"], group=r["group"], nom_d=int(nomd),
                       N=int(X.shape[0]), r2_law=r["r2_law"], r2_bb=r["r2_bb"],
                       eff_d_published=r["eff_d"],
                       eff_d_rf=round(res["eff_d_rf"], 4),
                       eff_d_perm=round(res["eff_d_perm"], 4),
                       eff_d_sobol=round(res["eff_d_sobol"], 4),
                       eff_d_varpart=round(res["eff_d_varpart"], 4),
                       n_cols=res["n_cols"],
                       perm_frac_nonpos=round(res["perm_frac_nonpos"], 4),
                       sobol_surrogate_r2_holdout=round(res["sobol_surrogate_r2"], 4),
                       sobol_sum_ST=round(res["sobol_sum_ST"], 4),
                       rho_rf_perm=spearman(w["rf"], w["perm"]),
                       rho_rf_sobol=spearman(w["rf"], w["sobol"]),
                       rho_perm_sobol=spearman(w["perm"], w["sobol"]),
                       rho_rf_varpart=spearman(w["rf"], w["varpart"]),
                       top5_jacc_rf_perm=top_jacc(w["rf"], w["perm"]),
                       top5_jacc_rf_sobol=top_jacc(w["rf"], w["sobol"]),
                       runtime_s=round(time.time() - t0, 1))
            pd.DataFrame([row])[COLS].to_csv(OUT_CSV, mode="a", header=False, index=False)
            for kk in w:
                store[f"{did}|{kk}"] = w[kk]
            store[f"{did}|names"] = np.array([str(s) for s in names], dtype=object)
            np.savez(OUT_NPZ, **store)
            log(f"[{k+1}/{len(todo)}] {did:34s} G={nomd:4d} pub={r['eff_d']:7.2f} "
                f"rf={row['eff_d_rf']:7.2f} perm={row['eff_d_perm']:7.2f} "
                f"sobol={row['eff_d_sobol']:7.2f} vp={row['eff_d_varpart']:7.2f} "
                f"rho(rf,perm)={row['rho_rf_perm']:+.2f} ({row['runtime_s']:.0f}s)")
        except Exception as exc:                                    # noqa: BLE001
            log(f"[err] {did}: {type(exc).__name__}: {exc}")
    log(f"[done] total {(time.time()-t_start)/60.0:.1f} min")


if __name__ == "__main__":
    main()
