#!/usr/bin/env python3
"""WP-4 Task A, axis 3 (selection method) on the deep subset.

Greedy forward selection is compared with
  * `exh2`    exhaustive search over every budget-feasible 1- and 2-term model,
  * `greedy2` greedy capped at two terms -- the like-for-like control, so that
              exh2 vs greedy2 isolates greedy's myopia from its term count,
  * `lasso`   LASSO-path selection truncated to the same node budget.
Exhaustive search over 2-term models is budget-sensitive only up to L=8 (beyond
that every pair of cost-3 terms already fits), so it is run at L in {6, 10}.

One shard per (landscape, budget); resumable.

Usage:
  PYTHONPATH=../analysis-base/src:../analysis-base/scripts \
  /usr/bin/python3 run_deep_selection.py --traj t3 --max-seconds 5400
"""
from __future__ import annotations
import argparse
import json
import os
import time
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
import srsens as S  # noqa: E402
from run_baselines import DEEP  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
WP1 = os.path.join(os.path.dirname(HERE), "wp1-panel-reconciliation")
BUDGETS = [6, 10]
SELS = ["greedy", "greedy2", "exh2", "lasso"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", default="t3")
    ap.add_argument("--max-seconds", type=float, default=5400.0)
    args = ap.parse_args()
    panel = pd.read_csv(os.path.join(WP1, "population_after_%s.csv" % args.traj))
    panel = panel[panel.id != "smanski-nif"]
    log = open(os.path.join(HERE, "logs", "taskA_selection_%s.log" % args.traj), "a")

    def say(m):
        print(m, flush=True)
        log.write(m + "\n")
        log.flush()

    t_start = time.time()
    for did in DEEP:
        r0 = panel[panel.id == did]
        if r0.empty:
            continue
        r0 = r0.iloc[0]
        path = os.path.join(HERE, "shards", "taskAsel_%s_%s.json" % (args.traj, did))
        if os.path.exists(path):
            continue
        if time.time() - t_start > args.max_seconds:
            say("[stop] wall-clock limit before %s" % did)
            break
        t0 = time.time()
        X, y, feat, groups, nomd = S.load_any(
            did, "curated" if r0["source"] == "curated" else "pg", args.traj)
        lib, fb = S.published_library(X)
        rec = dict(id=did, source=r0["source"], eff_d=float(r0["eff_d"]),
                   nom_d=int(r0["nom_d"]), N=int(len(y)), library=lib,
                   r2_law_published=float(r0["r2_law"]), r2_bb=float(r0["r2_bb"]),
                   r2={})
        for L in BUDGETS:
            for sel in SELS:
                t1 = time.time()
                try:
                    v = S.run_sr(X, y, feat, library=lib, budget=L, selector=sel,
                                 topk=S.TOPK)["r2"]
                except Exception as e:
                    say("[err] %s %s L%d: %s" % (did, sel, L, e))
                    v = float("nan")
                rec["r2"]["%s|L%d" % (sel, L)] = None if v != v else round(float(v), 6)
                say("    %-34s %-8s L%-2d r2=%+.4f (%.1fs)"
                    % (did, sel, L, v, time.time() - t1))
        json.dump(rec, open(path, "w"), indent=1)
        say("[done] %-34s eff_d=%7.2f (%.0fs)" % (did, r0["eff_d"], time.time() - t0))
    say("== selection sweep done in %.1f min ==" % ((time.time() - t_start) / 60))


if __name__ == "__main__":
    main()
