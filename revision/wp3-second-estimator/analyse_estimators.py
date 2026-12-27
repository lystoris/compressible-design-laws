#!/usr/bin/env python3
"""WP-3 Task A analysis: estimator agreement + does the central result survive?

Reads per_landscape_estimators.csv (written incrementally by run_panel_estimators.py) and
produces
  estimator_agreement.csv/.json   across-landscape rank agreement between estimators,
                                  and the within-dataset rank-stability distribution
  central_result_by_estimator.csv rho(compressibility, d_eff) and the partial
                                  correlations, recomputed with EACH estimator in place of
                                  the published one, on the identical landscape subset
Uses the authors' own cdl.stats.partial_spearman verbatim.

Run:  /usr/bin/python3 analyse_estimators.py
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-base", "src"))
from cdl.stats import partial_spearman        # noqa: E402  (authors' definition, verbatim)

TAB = os.path.join(HERE, "per_landscape_estimators.csv")
POP = os.path.join(HERE, "..", "wp1-panel-reconciliation", "population_after_t3.csv")
ESTS = ["published", "rf", "perm", "sobol", "varpart"]
B_BOOT = 2000
RNG = np.random.default_rng(20261217)


def boot_ci(fn, n, b=B_BOOT):
    vals = []
    for _ in range(b):
        idx = RNG.integers(0, n, n)
        v = fn(idx)
        if np.isfinite(v):
            vals.append(v)
    if not vals:
        return (np.nan, np.nan)
    return (round(float(np.percentile(vals, 2.5)), 3),
            round(float(np.percentile(vals, 97.5)), 3))


def rho(a, b):
    return float(stats.spearmanr(a, b).correlation)


def main():
    df = pd.read_csv(TAB)
    pop = pd.read_csv(POP)
    df = df.rename(columns={"eff_d_published": "d_published"})
    for e in ESTS[1:]:
        df["d_" + e] = df["eff_d_" + e]
    out = {"n_landscapes_done": int(len(df)),
           "n_landscapes_panel": int(len(pop)),
           "n_curated": int((df.source == "curated").sum()),
           "n_proteingym": int((df.source == "ProteinGym").sum())}

    # ---- 0. the published estimator is reproduced exactly (n_jobs invariance)
    d = (df["d_rf"] - df["d_published"]).abs()
    out["rf_vs_published_max_abs_diff"] = float(d.max())
    out["rf_vs_published_n_exact_2dp"] = int((d <= 0.005).sum())

    # ---- 1. across-landscape rank agreement between estimators
    agree = []
    for i, a in enumerate(ESTS):
        for b in ESTS[i + 1:]:
            x, y = df["d_" + a].values, df["d_" + b].values
            r = rho(x, y)
            lo, hi = boot_ci(lambda idx: rho(x[idx], y[idx]), len(x))
            agree.append(dict(pair=f"{a}~{b}", spearman=round(r, 3), ci_lo=lo, ci_hi=hi,
                              pearson_log=round(float(np.corrcoef(
                                  np.log(x), np.log(y))[0, 1]), 3),
                              median_ratio=round(float(np.median(y / x)), 3)))
    out["across_landscape_agreement"] = agree

    # ---- 2. within-dataset rank stability (importance vectors, per landscape)
    stab = {}
    for c in ["rho_rf_perm", "rho_rf_sobol", "rho_perm_sobol", "rho_rf_varpart",
              "top5_jacc_rf_perm", "top5_jacc_rf_sobol"]:
        v = df[c].dropna().values
        stab[c] = dict(n=int(v.size), median=round(float(np.median(v)), 3),
                       q25=round(float(np.percentile(v, 25)), 3),
                       q75=round(float(np.percentile(v, 75)), 3),
                       min=round(float(v.min()), 3), max=round(float(v.max()), 3),
                       frac_below_0p5=round(float(np.mean(v < 0.5)), 3))
    out["within_dataset_rank_stability"] = stab

    # ---- 3. does the central result survive substituting the estimator?
    rows = []
    for subset, sub in [("pooled", df), ("ProteinGym", df[df.source == "ProteinGym"]),
                        ("curated", df[df.source == "curated"])]:
        if len(sub) < 5:
            continue
        c = sub["r2_law"].values.astype(float)
        nd = sub["nom_d"].values.astype(float)
        N = sub["N"].values.astype(float)
        bb = sub["r2_bb"].values.astype(float)
        for e in ESTS:
            x = sub["d_" + e].values.astype(float)
            r_raw = rho(c, x)
            p_nom = partial_spearman(c, x, nd)
            lo1, hi1 = boot_ci(lambda idx: rho(c[idx], x[idx]), len(c))
            lo2, hi2 = boot_ci(lambda idx: partial_spearman(c[idx], x[idx], nd[idx]),
                               len(c))
            rows.append(dict(subset=subset, estimator=e, n=len(sub),
                             rho_compress_effd=round(r_raw, 3),
                             rho_ci_lo=lo1, rho_ci_hi=hi1,
                             partial_effd_given_nomd=round(p_nom, 3),
                             partial_ci_lo=lo2, partial_ci_hi=hi2,
                             partial_nomd_given_effd=round(
                                 partial_spearman(c, nd, x), 3),
                             partial_effd_given_N=round(partial_spearman(c, x, N), 3),
                             # WP-5 found this control attenuates the published estimator
                             # from -0.742 to -0.506 pooled; check each alternative too
                             partial_effd_given_r2bb=round(
                                 partial_spearman(c, x, bb), 3),
                             rho_effd_r2bb=round(rho(x, bb), 3)))
    cr = pd.DataFrame(rows)
    cr.to_csv(os.path.join(HERE, "central_result_by_estimator.csv"), index=False)

    # ---- 4. the decision rule, applied to the panel itself
    # Thresholds are set from the Task C demonstrations (see wp3-findings.md); they are
    # command-line-overridable so a reader can see how sensitive the verdict is.
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-n-per-effd", type=float, default=20.0)
    ap.add_argument("--min-ceiling", type=float, default=0.30)
    ap.add_argument("--min-within-rho", type=float, default=0.50)
    ap.add_argument("--max-effd-over-nomd", type=float, default=0.60)
    a = ap.parse_args()
    df["n_per_effd"] = df["N"] / df["d_rf"]
    df["effd_over_nomd"] = df["d_rf"] / df["nom_d"]
    df["pass_N"] = df["n_per_effd"] >= a.min_n_per_effd
    df["pass_ceiling"] = df["r2_bb"] >= a.min_ceiling
    df["pass_agreement"] = df["rho_rf_perm"] >= a.min_within_rho
    df["pass_concentration"] = df["effd_over_nomd"] <= a.max_effd_over_nomd
    df["pass_all"] = (df.pass_N & df.pass_ceiling & df.pass_agreement
                      & df.pass_concentration)
    out["decision_rule"] = dict(
        thresholds=dict(min_n_per_effd=a.min_n_per_effd, min_ceiling=a.min_ceiling,
                        min_within_rho=a.min_within_rho,
                        max_effd_over_nomd=a.max_effd_over_nomd),
        n_pass=int(df.pass_all.sum()), n_total=int(len(df)),
        fail_counts={c: int((~df[c]).sum()) for c in
                     ["pass_N", "pass_ceiling", "pass_agreement", "pass_concentration"]},
        failing_ids=df.loc[~df.pass_all, "id"].tolist(),
        median_effd_pass=round(float(df.loc[df.pass_all, "d_rf"].median()), 2),
        median_effd_fail=round(float(df.loc[~df.pass_all, "d_rf"].median()), 2))
    if df.pass_all.sum() >= 8:
        sp = df[df.pass_all]
        c = sp["r2_law"].values.astype(float)
        nd = sp["nom_d"].values.astype(float)
        out["decision_rule"]["central_result_on_passing_subset"] = {
            e: dict(rho=round(rho(c, sp["d_" + e].values.astype(float)), 3),
                    partial_given_nomd=round(
                        partial_spearman(c, sp["d_" + e].values.astype(float), nd), 3))
            for e in ESTS}
    df.to_csv(os.path.join(HERE, "per_landscape_with_diagnostics.csv"), index=False)

    pd.DataFrame(agree).to_csv(os.path.join(HERE, "estimator_agreement.csv"), index=False)
    with open(os.path.join(HERE, "estimator_agreement.json"), "w") as f:
        json.dump(out, f, indent=2)

    print(json.dumps(out, indent=2))
    print("\n== central result by estimator ==")
    print(cr.to_string(index=False))


if __name__ == "__main__":
    main()
