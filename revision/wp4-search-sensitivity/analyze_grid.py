#!/usr/bin/env python3
"""WP-4 Task A analysis: assemble the shards and ask, for every search
configuration, whether the effective-dimensionality gradient and the partial
correlations survive.

Reads shards/taskA_<traj>_*.json, writes
  taskA_r2_by_config.csv      per-landscape compressibility under every config
  taskA_config_sensitivity.csv  one row per config: pooled / ProteinGym /
                                curated correlations, p-values, compressor count
  taskA_summary.md            the tables as markdown

Effective and nominal dimensionality and the black-box ceiling are the WP-1
values (they do not depend on the symbolic search).

Usage: PYTHONPATH=../analysis-base/src /usr/bin/python3 analyze_grid.py --traj t3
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


def load_long(traj):
    rows = []
    for p in sorted(glob.glob(os.path.join(HERE, "shards", "taskA_%s_*.json" % traj))):
        r = json.load(open(p))
        for cfg, v in r["r2"].items():
            sel, lib, L = cfg.split("|")
            rows.append(dict(id=r["id"], source=r["source"], N=r["N"],
                             n_cols=r["n_cols"], nom_d=r["nom_d"], eff_d=r["eff_d"],
                             r2_bb=r["r2_bb"],
                             r2_law_published=r["r2_law_published"],
                             published_library=r["published_library"],
                             frac_binary=r["frac_binary"],
                             selector=sel, library=lib, budget=int(L[1:]),
                             config=cfg, r2=np.nan if v is None else float(v),
                             sec=r["sec"].get(cfg, np.nan)))
    return pd.DataFrame(rows)


def stats_for(d, label):
    """Correlations for one configuration on one stream."""
    n = len(d)
    out = dict(stream=label, n=n)
    if n < 4 or d.r2.isna().any():
        return out
    c, e, nd, bb = d.r2.values, d.eff_d.values, d.nom_d.values.astype(float), d.r2_bb.values
    out["rho_effd"] = float(stats.spearmanr(c, e).correlation)
    out["rho_effd_p"] = W.pval(out["rho_effd"], n, 0)
    out["rho_nomd"] = float(stats.spearmanr(c, nd).correlation)
    out["partial_effd_given_nomd"] = W.partial(c, e, nd)
    out["partial_effd_given_nomd_p"] = W.pval(out["partial_effd_given_nomd"], n, 1)
    out["partial_nomd_given_effd"] = W.partial(c, nd, e)
    out["partial_effd_given_ceiling"] = W.partial(c, e, bb)
    out["partial_effd_given_ceiling_p"] = W.pval(out["partial_effd_given_ceiling"], n, 1)
    out["partial_effd_given_nomd_ceiling"] = W.partial(c, e, nd, bb)
    out["partial_effd_given_nomd_ceiling_p"] = W.pval(
        out["partial_effd_given_nomd_ceiling"], n, 2)
    out["n_full_compressors"] = int((c >= 0.7).sum())
    out["median_r2"] = float(np.median(c))
    out["rho_vs_published_r2"] = float(
        stats.spearmanr(c, d.r2_law_published.values).correlation)
    out["mean_abs_delta_vs_published"] = float(
        np.mean(np.abs(c - d.r2_law_published.values)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", default="t3")
    args = ap.parse_args()
    long = load_long(args.traj)
    if long.empty:
        print("no shards yet")
        return
    long.to_csv(os.path.join(HERE, "taskA_r2_by_config.csv"), index=False)
    ids = long.id.unique()
    print("landscapes: %d  configs: %d" % (len(ids), long.config.nunique()))

    # sanity: our partial(1 control) is the published partial_spearman
    d0 = long[long.config == "greedy|inter|L10"]
    W.check_identity(d0.r2.values, d0.eff_d.values, d0.nom_d.values.astype(float))

    # reference: the published configuration per landscape (gate-dependent library)
    pub = long[(long.selector == "greedy") & (long.budget == 10) &
               (long.library == long.published_library)].copy()
    pub["config"] = "PUBLISHED (greedy|gate|L10)"

    recs = []
    for cfg, d in list(long.groupby("config")) + [("PUBLISHED (greedy|gate|L10)", pub)]:
        d = d.dropna(subset=["r2"])
        if len(d) < 4:
            continue
        sel, lib, bud = d.selector.iloc[0], d.library.iloc[0], d.budget.iloc[0]
        if cfg.startswith("PUBLISHED"):
            lib = "gate"
        for label, sub in (("pooled", d),
                           ("ProteinGym", d[d.source == "ProteinGym"]),
                           ("curated", d[d.source == "curated"])):
            r = stats_for(sub, label)
            r.update(config=cfg, selector=sel, library=lib, budget=int(bud),
                     sec_total=float(d.sec.sum()))
            recs.append(r)
    res = pd.DataFrame(recs)
    order = {"pooled": 0, "ProteinGym": 1, "curated": 2}
    res["_o"] = res.stream.map(order)
    res = res.sort_values(["selector", "library", "budget", "_o"]).drop(columns="_o")
    res.to_csv(os.path.join(HERE, "taskA_config_sensitivity.csv"), index=False)

    # ---- markdown
    L = ["# Task A: does the effective-dimensionality gradient survive the search configuration?",
         "", "Trajectory %s. Compressibility recomputed under every configuration; "
         "effective d, nominal d and the black-box ceiling are the WP-1 panel values."
         % args.traj,
         "", "## Pooled panel (n = %d) and ProteinGym (n = %d)"
         % (len(ids), int((long[long.config == long.config.iloc[0]].source == "ProteinGym").sum())),
         "",
         "| selection | library | L | stream | n | rho(eff d) | p | partial \\| nom d | p | "
         "partial \\| ceiling | partial \\| nom d + ceiling | full compressors | median R2 | "
         "rho vs published R2 |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in res.iterrows():
        if r.stream == "curated":
            continue
        L.append("| %s | %s | %d | %s | %d | %+.3f | %.1e | %+.3f | %.1e | %+.3f | %+.3f | %d | %+.3f | %+.3f |"
                 % (r.selector, r.library, r.budget, r.stream, r.n, r.rho_effd,
                    r.rho_effd_p, r.partial_effd_given_nomd,
                    r.partial_effd_given_nomd_p, r.partial_effd_given_ceiling,
                    r.partial_effd_given_nomd_ceiling, r.n_full_compressors,
                    r.median_r2, r.rho_vs_published_r2))
    L += ["", "## Curated subpanel (illustrative only, n = %d)"
          % int((long[long.config == long.config.iloc[0]].source == "curated").sum()), "",
          "| selection | library | L | n | rho(eff d) | p | partial \\| nom d | p |",
          "|---|---|---|---|---|---|---|---|"]
    for _, r in res[res.stream == "curated"].iterrows():
        L.append("| %s | %s | %d | %d | %+.3f | %.2f | %+.3f | %.2f |"
                 % (r.selector, r.library, r.budget, r.n, r.rho_effd, r.rho_effd_p,
                    r.partial_effd_given_nomd, r.partial_effd_given_nomd_p))
    open(os.path.join(HERE, "taskA_summary.md"), "w").write("\n".join(L) + "\n")

    # ---- headline check
    po = res[(res.stream == "pooled")]
    pg = res[(res.stream == "ProteinGym")]
    print("\npooled rho(eff d): min %+.3f max %+.3f | all negative: %s | all p<0.05: %s"
          % (po.rho_effd.min(), po.rho_effd.max(), bool((po.rho_effd < 0).all()),
             bool((po.rho_effd_p < 0.05).all())))
    print("pooled partial|nom d: min %+.3f max %+.3f | all negative: %s | all p<0.05: %s"
          % (po.partial_effd_given_nomd.min(), po.partial_effd_given_nomd.max(),
             bool((po.partial_effd_given_nomd < 0).all()),
             bool((po.partial_effd_given_nomd_p < 0.05).all())))
    print("PG partial|nom d: min %+.3f max %+.3f | all p<0.05: %s"
          % (pg.partial_effd_given_nomd.min(), pg.partial_effd_given_nomd.max(),
             bool((pg.partial_effd_given_nomd_p < 0.05).all())))
    print("pooled partial|nom d+ceiling: min %+.3f max %+.3f | all p<0.05: %s"
          % (po.partial_effd_given_nomd_ceiling.min(),
             po.partial_effd_given_nomd_ceiling.max(),
             bool((po.partial_effd_given_nomd_ceiling_p < 0.05).all())))
    worst = po.loc[po.partial_effd_given_nomd.idxmax()]
    print("weakest pooled partial|nom d: %s = %+.3f (p=%.1e)"
          % (worst.config, worst.partial_effd_given_nomd, worst.partial_effd_given_nomd_p))


if __name__ == "__main__":
    main()
