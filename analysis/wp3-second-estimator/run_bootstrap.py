#!/usr/bin/env python3
"""WP-3 Task B: bootstrap confidence intervals for d_eff by resampling DESIGNS.

Referee 2 asked for "confidence intervals from bootstrap resampling of designs, not just
trajectory ranges". The three published trajectories t1/t2/t3 are three random SEEDS of one
engine (run_panel.py maps t1/t2/t3 -> seed 1/2/3, which re-draws the max_n design subsample
and re-seeds the forest); they are not independent methods and not independent data, so
their range is a seed-sensitivity band, not a sampling interval. This script provides the
sampling interval: rows (designs) of the encoded design matrix are resampled with
replacement B times and d_eff is recomputed from scratch on each resample.

Percentile intervals are reported. The point estimate is d_eff on the full (unresampled)
subsample, i.e. exactly the published number.

Run:  /usr/bin/python3 run_bootstrap.py --B 60 --estimators rf
      /usr/bin/python3 run_bootstrap.py --B 20 --estimators rf,perm,sobol --tag multi
Out:  bootstrap_raw_<tag>.csv, bootstrap_ci_<tag>.csv, run_bootstrap.log
"""
from __future__ import annotations

import argparse
import os
import time
import zlib
import warnings

import numpy as np
import pandas as pd

import wp3_estimators as E
import wp3_loaders as L

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
POP = os.path.join(HERE, "..", "wp1-panel-reconciliation", "population_after_t3.csv")
LOG = os.path.join(HERE, "run_bootstrap.log")


def log(m):
    with open(LOG, "a") as f:
        f.write(m + "\n")
    print(m, flush=True)


EST_FN = {
    "rf": lambda X, y, g, s: E.eff_d_rf(X, y, g, seed=s),
    "perm": lambda X, y, g, s: E.eff_d_perm(X, y, g, seed=s),
    "sobol": lambda X, y, g, s: E.eff_d_sobol(X, y, g, seed=s),
    "varpart": lambda X, y, g, s: E.eff_d_varpart(X, y, g),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--B", type=int, default=60)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--estimators", default="rf")
    ap.add_argument("--landscapes", default="")
    ap.add_argument("--tag", default="rf")
    ap.add_argument("--max-minutes", type=float, default=240.0)
    args = ap.parse_args()
    ests = args.estimators.split(",")
    raw_path = os.path.join(HERE, f"bootstrap_raw_{args.tag}.csv")
    ci_path = os.path.join(HERE, f"bootstrap_ci_{args.tag}.csv")

    pop = pd.read_csv(POP)
    ids = args.landscapes.split(",") if args.landscapes else pop["id"].tolist()

    done = set()
    if os.path.exists(raw_path):
        prev = pd.read_csv(raw_path)
        done = set(zip(prev["id"], prev["estimator"]))
        log(f"[resume] {len(done)} (landscape, estimator) pairs already done")
    else:
        pd.DataFrame(columns=["id", "estimator", "b", "eff_d"]).to_csv(raw_path, index=False)

    t_start = time.time()
    for did in ids:
        r = pop[pop["id"] == did]
        if r.empty:
            log(f"[skip] {did} not in population")
            continue
        r = r.iloc[0]
        if (time.time() - t_start) / 60 > args.max_minutes:
            log("[budget] stopping")
            break
        X, y, feat, groups, nomd = L.load_landscape(did, r["source"], seed=args.seed)
        n = X.shape[0]
        for est in ests:
            if (did, est) in done:
                continue
            t0 = time.time()
            point = EST_FN[est](X, y, groups, args.seed)
            rows = [dict(id=did, estimator=est, b=-1, eff_d=round(point, 5))]
            for b in range(args.B):
                # deterministic per (landscape, replicate): same resample for every estimator
                idx = np.random.default_rng(
                    [args.seed, b, zlib.crc32(did.encode()) % 10 ** 6]).integers(0, n, n)
                Xb, yb = X[idx], y[idx]
                keep = [j for j in range(Xb.shape[1]) if np.std(Xb[:, j]) > 1e-12]
                gb = [groups[j] for j in keep]
                try:
                    v = EST_FN[est](Xb[:, keep], yb, gb, args.seed)
                except Exception as exc:                     # noqa: BLE001
                    log(f"  [err] {did}/{est}/b{b}: {exc}")
                    continue
                rows.append(dict(id=did, estimator=est, b=b, eff_d=round(v, 5)))
            pd.DataFrame(rows).to_csv(raw_path, mode="a", header=False, index=False)
            vals = np.array([d["eff_d"] for d in rows if d["b"] >= 0])
            log(f"{did:34s} {est:7s} point={point:7.2f} "
                f"boot_median={np.median(vals):7.2f} "
                f"CI95=[{np.percentile(vals,2.5):7.2f},{np.percentile(vals,97.5):7.2f}] "
                f"B={len(vals)} ({time.time()-t0:.0f}s)")

    # ---- summarise
    raw = pd.read_csv(raw_path)
    out = []
    traj = {}
    for t in (1, 2, 3):
        p = os.path.join(HERE, "..", "wp1-panel-reconciliation", f"population_after_t{t}.csv")
        if os.path.exists(p):
            traj[t] = pd.read_csv(p).set_index("id")["eff_d"]
    for (did, est), sub in raw.groupby(["id", "estimator"]):
        pt = sub[sub.b < 0]["eff_d"]
        vals = sub[sub.b >= 0]["eff_d"].values
        if vals.size < 5:
            continue
        rec = dict(id=did, estimator=est, B=int(vals.size),
                   point=float(pt.iloc[0]) if len(pt) else np.nan,
                   boot_mean=round(float(vals.mean()), 3),
                   boot_median=round(float(np.median(vals)), 3),
                   boot_sd=round(float(vals.std(ddof=1)), 3),
                   ci_lo=round(float(np.percentile(vals, 2.5)), 3),
                   ci_hi=round(float(np.percentile(vals, 97.5)), 3))
        rec["ci_width"] = round(rec["ci_hi"] - rec["ci_lo"], 3)
        rec["ci_width_rel"] = round(rec["ci_width"] / rec["point"], 4) if rec["point"] else np.nan
        rec["boot_bias"] = round(rec["boot_mean"] - rec["point"], 3)
        if traj and did in traj.get(1, {}):
            tv = [traj[t][did] for t in traj if did in traj[t].index]
            rec["traj_min"] = float(min(tv))
            rec["traj_max"] = float(max(tv))
            rec["traj_range"] = round(float(max(tv) - min(tv)), 3)
            rec["ci_over_traj_range"] = (round(rec["ci_width"] / rec["traj_range"], 2)
                                         if rec["traj_range"] > 0 else np.nan)
        out.append(rec)
    pd.DataFrame(out).to_csv(ci_path, index=False)
    log(f"[done] wrote {ci_path} ({len(out)} rows) in {(time.time()-t_start)/60:.1f} min")


if __name__ == "__main__":
    main()
