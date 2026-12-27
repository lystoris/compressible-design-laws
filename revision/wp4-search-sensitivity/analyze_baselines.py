#!/usr/bin/env python3
"""WP-4 Task B analysis: symbolic regression vs simple interpretable baselines,
on fit and on selection, plus the question the comparison raises -- is the
effective-dimensionality gradient specific to bounded-complexity symbolic
regression, or does every model's held-out R2 fall the same way?

Reads shards/taskB_<traj>_*.json, writes
  taskB_per_landscape.csv, taskB_aggregate.csv, taskB_gradient_by_model.csv,
  taskB_summary.md

Usage: PYTHONPATH=../analysis-base/src /usr/bin/python3 analyze_baselines.py --traj t3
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
MODELS = ["sr_published", "linear", "tree3", "tree5", "lasso_inter", "blackbox"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", default="t3")
    args = ap.parse_args()
    rows = []
    for p in sorted(glob.glob(os.path.join(HERE, "shards",
                                           "taskB_%s_*.json" % args.traj))):
        r = json.load(open(p))
        bn = os.path.basename(p)
        tag = ("bb" if "_bb_" in bn else
               "nolasso" if "_nolasso_" in bn else "nobb")
        for m, v in r["models"].items():
            if m == "_extra":
                continue
            rows.append(dict(id=r["id"], source=r["source"], eff_d=r["eff_d"],
                             nom_d=r["nom_d"], N=r["N"], library=r["library"],
                             run=tag, model=m, r2=v["r2"],
                             top1_regret=v["top1_regret"],
                             top100_overlap=v["top100_overlap"],
                             lasso_nnz_mean=r["models"]["_extra"]["lasso_nnz_mean"]
                             if "_extra" in r["models"] else np.nan,
                             sr_nterms_mean=r["models"]["_extra"]["sr_nterms_mean"]
                             if "_extra" in r["models"] else np.nan))
    d = pd.DataFrame([r for r in rows if r["model"] != "_extra"])
    if d.empty:
        print("no shards")
        return
    # All three runs use the identical config for the models they share, so any of
    # them is valid; fix an explicit priority (full run > blackbox run > cheap run)
    # so the choice is deterministic rather than alphabetical.
    prio = {"nobb": 0, "bb": 1, "nolasso": 2}
    d["_p"] = d.run.map(prio)
    d = d.sort_values("_p").drop_duplicates(["id", "model"], keep="first").drop(
        columns="_p")
    d.to_csv(os.path.join(HERE, "taskB_per_landscape.csv"), index=False)
    n_land = d.id.nunique()
    print("landscapes: %d  models: %s" % (n_land, sorted(d.model.unique())))
    print("coverage per model:")
    print(d.groupby("model").id.nunique().to_string())
    print("shard provenance:")
    print(d.groupby(["model", "run"]).size().to_string())

    wide = d.pivot_table(index=["id", "source", "eff_d", "nom_d"],
                         columns="model", values="r2").reset_index()
    sel1 = d.pivot_table(index="id", columns="model", values="top1_regret")
    sel2 = d.pivot_table(index="id", columns="model", values="top100_overlap")

    # ---------- aggregate fit + selection, with paired tests vs SR ----------
    agg = []
    for m in MODELS:
        if m not in wide.columns:
            continue
        both = pd.DataFrame({"sr_published": wide["sr_published"],
                             m if m != "sr_published" else "_self": wide[m]}).dropna()
        m_col = m if m != "sr_published" else "_self"
        row = dict(model=m, n=len(both),
                   mean_r2=float(wide[m].mean()), median_r2=float(wide[m].median()),
                   n_r2_ge_0p7=int((wide[m] >= 0.7).sum()),
                   beats_sr=int((both[m_col] > both.sr_published + 1e-9).sum()),
                   mean_delta_vs_sr=float((both[m_col] - both.sr_published).mean()),
                   median_delta_vs_sr=float((both[m_col] - both.sr_published).median()))
        if m != "sr_published" and len(both) >= 6:
            try:
                row["wilcoxon_p_vs_sr"] = float(
                    stats.wilcoxon(both[m_col], both.sr_published).pvalue)
            except Exception:
                row["wilcoxon_p_vs_sr"] = np.nan
        if m in sel1.columns:
            s = pd.DataFrame({"sr_published": sel1["sr_published"],
                              m_col: sel1[m]}).dropna()
            row["median_top1_regret"] = float(sel1[m].median())
            row["better_top1_than_sr"] = int((s[m_col] < s.sr_published - 1e-12).sum())
            row["median_top100_overlap"] = float(sel2[m].median())
            s2 = pd.DataFrame({"sr_published": sel2["sr_published"],
                               m_col: sel2[m]}).dropna()
            row["better_top100_than_sr"] = int((s2[m_col] > s2.sr_published).sum())
        agg.append(row)
    agg = pd.DataFrame(agg)
    agg.to_csv(os.path.join(HERE, "taskB_aggregate.csv"), index=False)

    # ---------- is the gradient specific to SR? ----------
    grad = []
    for m in MODELS:
        if m not in wide.columns:
            continue
        for label, sub in (("pooled", wide), ("ProteinGym", wide[wide.source == "ProteinGym"]),
                           ("curated", wide[wide.source == "curated"])):
            s = sub[[m, "eff_d", "nom_d"]].dropna()
            if len(s) < 4:
                continue
            rho = float(stats.spearmanr(s[m], s.eff_d).correlation)
            pr = W.partial(s[m].values, s.eff_d.values, s.nom_d.values.astype(float))
            grad.append(dict(model=m, stream=label, n=len(s), rho_effd=rho,
                             rho_effd_p=W.pval(rho, len(s), 0),
                             partial_effd_given_nomd=pr,
                             partial_p=W.pval(pr, len(s), 1)))
    grad = pd.DataFrame(grad)
    grad.to_csv(os.path.join(HERE, "taskB_gradient_by_model.csv"), index=False)

    # ---------- markdown ----------
    L = ["# Task B: symbolic regression vs simple interpretable baselines",
         "", "Identical held-out splits (published KFold(5, shuffle, random_state=0)), "
         "identical top-40 prescreen, identical R2det on pooled out-of-fold predictions. "
         "n = %d landscapes." % n_land, "",
         "## Fit", "",
         "| model | mean R2 | median R2 | R2>=0.7 | beats SR | mean delta vs SR | "
         "median delta vs SR | Wilcoxon p vs SR |", "|---|---|---|---|---|---|---|---|"]
    for _, r in agg.iterrows():
        L.append("| %s | %+.3f | %+.3f | %d | %d/%d | %+.3f | %+.3f | %s |"
                 % (r.model, r.mean_r2, r.median_r2, r.n_r2_ge_0p7, r.beats_sr, r.n,
                    r.mean_delta_vs_sr, r.median_delta_vs_sr,
                    ("%.2e" % r.wilcoxon_p_vs_sr)
                    if "wilcoxon_p_vs_sr" in r and r.wilcoxon_p_vs_sr == r.wilcoxon_p_vs_sr
                    else "-"))
    L += ["", "## Selection (does the model pick good designs?)", "",
          "| model | median top-1 regret | better than SR | median top-100 overlap | better than SR |",
          "|---|---|---|---|---|"]
    for _, r in agg.iterrows():
        if "median_top1_regret" not in r or r.median_top1_regret != r.median_top1_regret:
            continue
        L.append("| %s | %.4f | %d/%d | %.0f | %d/%d |"
                 % (r.model, r.median_top1_regret, r.better_top1_than_sr, r.n,
                    r.median_top100_overlap, r.better_top100_than_sr, r.n))
    L += ["", "## Is the effective-dimensionality gradient specific to symbolic regression?",
          "", "| model | stream | n | rho(R2, eff d) | p | partial \\| nom d | p |",
          "|---|---|---|---|---|---|---|"]
    for _, r in grad.iterrows():
        L.append("| %s | %s | %d | %+.3f | %.1e | %+.3f | %.1e |"
                 % (r.model, r.stream, r.n, r.rho_effd, r.rho_effd_p,
                    r.partial_effd_given_nomd, r.partial_p))
    open(os.path.join(HERE, "taskB_summary.md"), "w").write("\n".join(L) + "\n")
    print(agg.to_string(index=False))
    print()
    print(grad[grad.stream == "pooled"].to_string(index=False))


if __name__ == "__main__":
    main()
