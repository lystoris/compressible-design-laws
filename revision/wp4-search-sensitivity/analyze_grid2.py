#!/usr/bin/env python3
"""WP-4 Task A, grid 2 analysis: term-cost schedule and prescreen sensitivity.

Reads shards/taskA2_<traj>_*.json, writes taskA2_cost_prescreen.csv and appends
a section to taskA_summary.md.

Usage: PYTHONPATH=../analysis-base/src /usr/bin/python3 analyze_grid2.py --traj t3
"""
from __future__ import annotations
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

import wp4stats as W

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", default="t3")
    args = ap.parse_args()
    rows = []
    for p in sorted(glob.glob(os.path.join(HERE, "shards",
                                           "taskA2_%s_*.json" % args.traj))):
        r = json.load(open(p))
        for cfg, v in r["r2"].items():
            rows.append(dict(id=r["id"], source=r["source"], nom_d=r["nom_d"],
                             eff_d=r["eff_d"], r2_bb=r["r2_bb"],
                             r2_law_published=r["r2_law_published"],
                             config=cfg, r2=np.nan if v is None else float(v)))
    d = pd.DataFrame(rows)
    if d.empty:
        print("no shards")
        return
    # the published cell, for reference on the same landscapes
    pubrow = d.drop_duplicates("id")[["id", "source", "nom_d", "eff_d", "r2_bb",
                                      "r2_law_published"]].copy()
    pubrow["config"] = "PUBLISHED (cost=published|L10|top40)"
    pubrow["r2"] = pubrow["r2_law_published"]
    d = pd.concat([d, pubrow], ignore_index=True)
    recs = []
    for cfg, s in d.groupby("config"):
        s = s.dropna(subset=["r2"])
        for label, sub in (("pooled", s), ("ProteinGym", s[s.source == "ProteinGym"]),
                           ("curated", s[s.source == "curated"])):
            if len(sub) < 4:
                continue
            c, e, nd, bb = (sub.r2.values, sub.eff_d.values,
                            sub.nom_d.values.astype(float), sub.r2_bb.values)
            rho = float(stats.spearmanr(c, e).correlation)
            pr = W.partial(c, e, nd)
            recs.append(dict(config=cfg, stream=label, n=len(sub), rho_effd=rho,
                             rho_effd_p=W.pval(rho, len(sub), 0),
                             partial_effd_given_nomd=pr,
                             partial_p=W.pval(pr, len(sub), 1),
                             partial_effd_given_nomd_ceiling=W.partial(c, e, nd, bb),
                             n_full_compressors=int((c >= 0.7).sum()),
                             median_r2=float(np.median(c)),
                             rho_vs_published_r2=float(stats.spearmanr(
                                 c, sub.r2_law_published.values).correlation),
                             mean_delta_vs_published=float(np.mean(
                                 c - sub.r2_law_published.values))))
    res = pd.DataFrame(recs).sort_values(["stream", "partial_effd_given_nomd"])
    res.to_csv(os.path.join(HERE, "taskA2_cost_prescreen.csv"), index=False)
    pd.set_option("display.width", 250)
    for stream in ("pooled", "ProteinGym"):
        print("=== %s ===" % stream)
        print(res[res.stream == stream][
            ["config", "n", "rho_effd", "partial_effd_given_nomd", "partial_p",
             "partial_effd_given_nomd_ceiling", "n_full_compressors", "median_r2",
             "rho_vs_published_r2", "mean_delta_vs_published"]].to_string(
                index=False, float_format=lambda v: "%+.3f" % v))
        print()
    L = ["", "## Grid 2: term-cost schedule and prescreen (n = %d landscapes)"
         % d.id.nunique(), "",
         "| config | stream | n | rho(eff d) | partial \\| nom d | p | "
         "partial \\| nom d + ceiling | full compressors | median R2 | "
         "mean delta R2 vs published |", "|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in res.iterrows():
        if r.stream == "curated":
            continue
        L.append("| %s | %s | %d | %+.3f | %+.3f | %.1e | %+.3f | %d | %+.3f | %+.3f |"
                 % (r.config, r.stream, r.n, r.rho_effd, r.partial_effd_given_nomd,
                    r.partial_p, r.partial_effd_given_nomd_ceiling,
                    r.n_full_compressors, r.median_r2, r.mean_delta_vs_published))
    with open(os.path.join(HERE, "taskA_summary.md"), "a") as f:
        f.write("\n".join(L) + "\n")
    po = res[res.stream == "pooled"]
    print("pooled partial | nom d across cost/prescreen cells: min %+.3f max %+.3f, "
          "all negative %s, all p<0.05 %s"
          % (po.partial_effd_given_nomd.min(), po.partial_effd_given_nomd.max(),
             bool((po.partial_effd_given_nomd < 0).all()),
             bool((po.partial_p < 0.05).all())))


if __name__ == "__main__":
    main()
