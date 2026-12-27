#!/usr/bin/env python3
"""WP-4 Task A, second grid: the two remaining settings Referee 2 comment 3
names by hand -- the TERM COSTS and the TOP-40 PRESCREEN.

Published cost schedule: a variable costs 1 node, every other operator costs 3,
plus 1 node per term (cdl.compressibility.build_terms / greedy_sr_fit).  So at
L=10 the search can afford 5 main effects, or 2 products, or 1 product + 3 main
effects.  Two alternatives are run:
  uniform  every term costs 1 -> the budget constrains term COUNT only
           (L=4 is the closest match to the 3-5 terms the published schedule
           actually buys; L=6 and L=10 are deliberately more generous)
  steep    non-linear terms cost 5 -> products/ratios are penalised harder
and the prescreen is varied over top-20 / top-80 at the published budget.

All runs use the published library (frac_binary gate) and greedy selection, so
each cell isolates one setting.  One shard per landscape; resumable.

Usage:
  PYTHONPATH=../analysis-base/src:../analysis-base/scripts \
  /usr/bin/python3 run_grid2.py --traj t3 --max-seconds 5400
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

HERE = os.path.dirname(os.path.abspath(__file__))
WP1 = os.path.join(os.path.dirname(HERE), "wp1-panel-reconciliation")

# (key, cost_model, budget, topk)
CELLS = [("cost=uniform|L4", "uniform", 4, S.TOPK),
         ("cost=uniform|L6", "uniform", 6, S.TOPK),
         ("cost=uniform|L10", "uniform", 10, S.TOPK),
         ("cost=steep|L10", "steep", 10, S.TOPK),
         ("prescreen=top20|L10", "published", 10, 20),
         ("prescreen=top80|L10", "published", 10, 80)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", default="t3")
    ap.add_argument("--max-seconds", type=float, default=5400.0)
    args = ap.parse_args()
    panel = pd.read_csv(os.path.join(WP1, "population_after_%s.csv" % args.traj))
    panel = panel[panel.id != "smanski-nif"].reset_index(drop=True)
    log = open(os.path.join(HERE, "logs", "taskA_grid2_%s.log" % args.traj), "a")

    def say(m):
        print(m, flush=True)
        log.write(m + "\n")
        log.flush()

    say("== Task A grid 2 (term costs, prescreen), %d landscapes, %s =="
        % (len(panel), time.strftime("%H:%M:%S")))
    t_start = time.time()
    done = 0
    for _, row in panel.iterrows():
        did = row["id"]
        path = os.path.join(HERE, "shards", "taskA2_%s_%s.json" % (args.traj, did))
        have = {}
        if os.path.exists(path):
            try:
                have = json.load(open(path))
            except Exception:
                have = {}
        need = [c for c in CELLS if c[0] not in have.get("r2", {})]
        if not need:
            done += 1
            continue
        if time.time() - t_start > args.max_seconds:
            say("[stop] wall-clock limit before %s" % did)
            break
        t0 = time.time()
        try:
            X, y, feat, groups, nomd = S.load_any(
                did, "curated" if row["source"] == "curated" else "pg", args.traj)
        except Exception as e:
            say("[err-load] %s: %s" % (did, e))
            continue
        lib, fb = S.published_library(X)
        rec = have if have else dict(id=did, source=row["source"], traj=args.traj,
                                     N=int(len(y)), n_cols=int(X.shape[1]),
                                     nom_d=int(row["nom_d"]), eff_d=float(row["eff_d"]),
                                     r2_bb=float(row["r2_bb"]),
                                     r2_law_published=float(row["r2_law"]),
                                     published_library=lib, r2={}, sec={})
        rec.setdefault("r2", {})
        rec.setdefault("sec", {})
        for key, cm, L, tk in need:
            t1 = time.time()
            try:
                v = S.run_sr(X, y, feat, library=lib, budget=L, selector="greedy",
                             topk=tk, cost_model=cm)["r2"]
            except Exception as e:
                say("[err-cfg] %s %s: %s" % (did, key, e))
                v = float("nan")
            rec["r2"][key] = None if v != v else round(float(v), 6)
            rec["sec"][key] = round(time.time() - t1, 3)
        json.dump(rec, open(path, "w"), indent=1)
        done += 1
        say("[%3d/%3d] %-36s %5.0fs  pub=%+.3f u4=%+.3f u10=%+.3f t20=%+.3f t80=%+.3f"
            % (done, len(panel), did, time.time() - t0, row["r2_law"],
               rec["r2"].get("cost=uniform|L4", float("nan")),
               rec["r2"].get("cost=uniform|L10", float("nan")),
               rec["r2"].get("prescreen=top20|L10", float("nan")),
               rec["r2"].get("prescreen=top80|L10", float("nan"))))
    say("== grid 2 finished %d/%d in %.1f min ==" % (done, len(panel),
                                                     (time.time() - t_start) / 60))


if __name__ == "__main__":
    main()
