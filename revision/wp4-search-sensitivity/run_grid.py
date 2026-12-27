#!/usr/bin/env python3
"""WP-4 Task A: recompute compressibility for every landscape under a grid of
search configurations (node budget x term library x selection method).

One shard per landscape (shards/taskA_<traj>_<id>.json) holding every config's
out-of-fold R2det, so the job resumes after an interruption: a landscape whose
shard already contains all requested configs is skipped.

Effective dimensionality and nominal dimensionality are NOT recomputed - they
are properties of the landscape and its encoding, not of the search - so they
are taken from WP-1's reconciled panel (population_after_t3.csv).  The
black-box ceiling (r2_bb) likewise does not depend on the symbolic search and
is reused from WP-1 as a control.

Usage:
  PYTHONPATH=../analysis-base/src:../analysis-base/scripts \
  /usr/bin/python3 run_grid.py --traj t3 --max-seconds 5400
Seeds: subsample seed = 3 for t3 (published); KFold random_state=0 (published).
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
SHARDS = os.path.join(HERE, "shards")
LOGS = os.path.join(HERE, "logs")
WP1 = os.path.join(os.path.dirname(HERE), "wp1-panel-reconciliation")

BUDGETS = [4, 6, 8, 10, 14, 20]
LIBS = ["linear", "inter", "inter_nl"]
LASSO_BUDGETS = [6, 10, 14]
LASSO_LIBS = ["inter", "inter_nl"]


def config_list():
    cfgs = []
    for lib in LIBS:
        for L in BUDGETS:
            cfgs.append(("greedy", lib, L))
    for lib in LASSO_LIBS:
        for L in LASSO_BUDGETS:
            cfgs.append(("lasso", lib, L))
    return cfgs


def key(sel, lib, L):
    return "%s|%s|L%d" % (sel, lib, L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", default="t3")
    ap.add_argument("--max-seconds", type=float, default=5400.0)
    ap.add_argument("--only", default="")
    args = ap.parse_args()

    panel = pd.read_csv(os.path.join(WP1, "population_after_%s.csv" % args.traj))
    panel = panel[panel.id != "smanski-nif"].reset_index(drop=True)
    if args.only:
        panel = panel[panel.id.isin(args.only.split(","))]
    cfgs = config_list()
    log = open(os.path.join(LOGS, "taskA_%s.log" % args.traj), "a")

    def say(msg):
        print(msg, flush=True)
        log.write(msg + "\n")
        log.flush()

    say("== Task A grid, traj=%s, %d landscapes x %d configs, started %s =="
        % (args.traj, len(panel), len(cfgs), time.strftime("%Y-%m-%d %H:%M:%S")))
    t_start = time.time()
    done = 0
    for _, row in panel.iterrows():
        did = row["id"]
        src = "curated" if row["source"] == "curated" else "pg"
        path = os.path.join(SHARDS, "taskA_%s_%s.json" % (args.traj, did))
        have = {}
        if os.path.exists(path):
            try:
                have = json.load(open(path))
            except Exception:
                have = {}
        need = [c for c in cfgs if key(*c) not in have.get("r2", {})]
        if not need:
            done += 1
            continue
        if time.time() - t_start > args.max_seconds:
            say("[stop] wall-clock limit reached before %s" % did)
            break
        t0 = time.time()
        try:
            X, y, feat, groups, nomd = S.load_any(did, src, args.traj)
        except Exception as e:
            say("[err-load] %s: %s" % (did, e))
            continue
        pub_lib, frac_bin = S.published_library(X)
        rec = have if have else dict(id=did, source=row["source"], traj=args.traj,
                                     N=int(len(y)), n_cols=int(X.shape[1]),
                                     nom_d=int(row["nom_d"]),
                                     eff_d=float(row["eff_d"]),
                                     r2_bb=float(row["r2_bb"]),
                                     r2_law_published=float(row["r2_law"]),
                                     frac_binary=round(frac_bin, 4),
                                     published_library=pub_lib, r2={}, sec={})
        rec.setdefault("r2", {})
        rec.setdefault("sec", {})
        rec["published_library"] = pub_lib
        rec["frac_binary"] = round(frac_bin, 4)
        for sel, lib, L in need:
            t1 = time.time()
            try:
                r2 = S.run_sr(X, y, feat, library=lib, budget=L, selector=sel,
                              topk=S.TOPK)["r2"]
            except Exception as e:
                say("[err-cfg] %s %s: %s" % (did, key(sel, lib, L), e))
                r2 = float("nan")
            rec["r2"][key(sel, lib, L)] = None if r2 != r2 else round(float(r2), 6)
            rec["sec"][key(sel, lib, L)] = round(time.time() - t1, 3)
        json.dump(rec, open(path, "w"), indent=1)
        done += 1
        say("[%3d/%3d] %-36s N=%5d cols=%5d lib*=%-8s %6.1fs  pub=%+.3f wp4=%+.3f"
            % (done, len(panel), did, len(y), X.shape[1], pub_lib,
               time.time() - t0, row["r2_law"],
               rec["r2"].get(key("greedy", pub_lib, 10), float("nan"))))
    say("== finished %d/%d in %.1f min ==" % (done, len(panel),
                                              (time.time() - t_start) / 60))


if __name__ == "__main__":
    main()
