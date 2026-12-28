#!/usr/bin/env python3
"""WP-4 Task A, axis 3: tidy the selection-method shards into one table.

exh2   = exhaustive over every budget-feasible 1- and 2-term model
greedy2 = greedy capped at two terms (the like-for-like control for exh2)
So exh2 - greedy2 isolates greedy's myopia at matched term count.

Usage: /usr/bin/python3 analyze_selection.py --traj t3
"""
from __future__ import annotations
import argparse, glob, json, os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--traj", default="t3")
    a = ap.parse_args()
    rows = []
    for p in sorted(glob.glob(os.path.join(HERE, "shards",
                                           "taskAsel_%s_*.json" % a.traj))):
        r = json.load(open(p))
        d = dict(id=r["id"], source=r["source"], eff_d=r["eff_d"], nom_d=r["nom_d"],
                 N=r["N"], library=r["library"],
                 r2_law_published=r["r2_law_published"])
        d.update({k: (np.nan if v is None else v) for k, v in r["r2"].items()})
        rows.append(d)
    d = pd.DataFrame(rows).sort_values("eff_d")
    d["myopia_cost_L10"] = d["exh2|L10"] - d["greedy2|L10"]
    d["lasso_gain_L10"] = d["lasso|L10"] - d["greedy|L10"]
    d.to_csv(os.path.join(HERE, "taskA_selection.csv"), index=False)
    pd.set_option("display.width", 220)
    print(d.to_string(index=False, float_format=lambda v: "%+.3f" % v))
    print("\nmyopia cost (exh2 - greedy2) at L=10: mean %+.4f, median %+.4f, "
          "exhaustive wins %d/%d"
          % (d.myopia_cost_L10.mean(), d.myopia_cost_L10.median(),
             int((d.myopia_cost_L10 > 1e-9).sum()), len(d)))
    print("lasso vs greedy at L=10: mean %+.4f, lasso wins %d/%d"
          % (d.lasso_gain_L10.mean(), int((d.lasso_gain_L10 > 1e-9).sum()), len(d)))
    for c in ["greedy|L10", "greedy2|L10", "exh2|L10", "lasso|L10",
              "greedy|L6", "greedy2|L6", "exh2|L6", "lasso|L6"]:
        print("  %-12s mean %+.4f  median %+.4f" % (c, d[c].mean(), d[c].median()))


if __name__ == "__main__":
    main()
