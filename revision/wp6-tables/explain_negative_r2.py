#!/usr/bin/env python3
"""WP-6: per-fold diagnostic behind every negative R2det in the panel.

Re-runs the published engine fold by fold for the landscapes that produce a negative
out-of-sample score, and records where the loss comes from. Nothing here changes the
analysis; it instruments it.

What the code actually does (verified by reading analysis-base/src/cdl/):
  compressibility.run_anchor  -> KFold(n_splits=min(5, n), shuffle=True, random_state=0);
                                 each design is predicted by a model fitted WITHOUT it;
                                 the per-fold predictions are pooled into one vector and
                                 scored ONCE against the full y.
  stats.r2_det(yt, yp)        -> 1 - sum((yt-yp)^2) / sum((yt - yt.mean())^2)
                                 i.e. SS_tot uses the mean of the vector passed in, which in
                                 run_anchor is the FULL sample (= the pooled held-out set),
                                 NOT a per-fold train mean and NOT a per-fold test mean.
  -> R2det < 0 exactly when the pooled out-of-fold predictions carry more squared error than
     the single constant equal to the full-sample mean. Negative values are in range for an
     out-of-sample score and are not floored.

Writes negative_r2_diagnostics.csv (one row per fold) and prints a summary.

Run: PYTHONPATH=../analysis-base/src /usr/bin/python3 explain_negative_r2.py
     PYTHONPATH=../analysis-base/src /usr/bin/python3 explain_negative_r2.py --no-blackbox
"""
from __future__ import annotations

import argparse
import os

import numpy as np
import pandas as pd
from sklearn.model_selection import KFold

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.normpath(os.path.join(HERE, "..", "analysis-base"))
CLEANED = os.path.join(BASE, "data", "cleaned")

# (legacy id, manifest encoding, allow_nonlinear as the driver's frac_binary<0.5 gate decides)
TARGETS = [("tryptophan", "design_matrix", True),
           ("smanski-nif", "design_matrix", False),
           ("gb1", "mutation_list", False)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", default="t3", choices=["t1", "t2", "t3"])
    ap.add_argument("--no-blackbox", action="store_true",
                    help="skip the SVR ceiling (the slow part)")
    ap.add_argument("--only", default="")
    args = ap.parse_args()
    seed = {"t1": 1, "t2": 2, "t3": 3}[args.traj]

    from cdl.encoding import load
    from cdl.compressibility import build_terms, greedy_sr_fit, greedy_sr_pred, screen
    from cdl.blackbox import tune_svr, svr_pred
    from cdl.stats import r2_det

    targets = [t for t in TARGETS if not args.only or t[0] in args.only.split(",")]
    rows = []
    for did, enc, nl in targets:
        X, y, feat, groups, nomd = load(os.path.join(CLEANED, did + ".csv"), enc,
                                        max_n=2000, seed=seed)
        n, d = X.shape
        frac_bin = float(np.mean([(np.unique(X[:, j]).size <= 2) for j in range(d)]))
        kf = KFold(min(5, n), shuffle=True, random_state=0)
        osr = np.full(n, np.nan)
        obb = np.full(n, np.nan)
        sst = float(np.sum((y - y.mean()) ** 2))
        print("\n== %s : N=%d, encoded columns p=%d (p/n=%.2f), nominal d=%d, "
              "frac binary=%.2f, nonlinear terms %s"
              % (did, n, d, d / n, nomd, frac_bin, "ON" if nl else "OFF"))
        print("   phenotype: min=%.4g max=%.4g mean=%.4g sd=%.4g"
              % (y.min(), y.max(), y.mean(), y.std()))
        for k, (a, b) in enumerate(kf.split(X)):
            Xtr, Xte, ytr = X[a], X[b], y[a]
            if d > 40:
                kp = screen(Xtr, ytr, 40)
                Xtr2, Xte2, fn = Xtr[:, kp], Xte[:, kp], [feat[i] for i in kp]
            else:
                Xtr2, Xte2, fn = Xtr, Xte, feat
            sel, mu, sd, lr = greedy_sr_fit(Xtr2, ytr, build_terms(Xtr2.shape[1], fn, nl))
            p = greedy_sr_pred(Xte2, sel, mu, sd, lr)
            osr[b] = p
            if not args.no_blackbox:
                obb[b] = svr_pred(Xtr2, ytr, Xte2, tune_svr(Xtr2, ytr))
            ssr_fold = float(np.sum((y[b] - p) ** 2))
            rows.append(dict(
                landscape=did, trajectory=args.traj, fold=k, n_train=len(a), n_test=len(b),
                terms="; ".join(t["name"] for t in sel),
                r2_train=round(float(r2_det(ytr, greedy_sr_pred(Xtr2, sel, mu, sd, lr))), 4),
                r2_fold_vs_own_mean=round(float(r2_det(y[b], p)), 4),
                pred_min=round(float(p.min()), 4), pred_max=round(float(p.max()), 4),
                y_test_min=round(float(y[b].min()), 4), y_test_max=round(float(y[b].max()), 4),
                ssr_fold=round(ssr_fold, 4),
                share_of_total_SStot=round(ssr_fold / sst, 4)))
            print("   fold %d  n_tr=%-5d n_te=%-5d  R2_train=%+.3f  R2_fold=%+.3f  "
                  "pred[%.3g, %.3g]  y[%.3g, %.3g]  SSres/SStot=%.3f"
                  % (k, len(a), len(b), rows[-1]["r2_train"], rows[-1]["r2_fold_vs_own_mean"],
                     p.min(), p.max(), y[b].min(), y[b].max(), rows[-1]["share_of_total_SStot"]))
            print("        terms: %s" % rows[-1]["terms"])
        r2l = float(r2_det(y, osr))
        r2b = float("nan") if args.no_blackbox else float(r2_det(y, obb))
        print("   POOLED  R2det(law)=%+.4f   R2det(black box)=%+.4f   "
              "[SS_tot referenced to the full-sample mean %.4g]" % (r2l, r2b, y.mean()))
        rows.append(dict(landscape=did, trajectory=args.traj, fold="POOLED", n_train="", n_test=n,
                         terms="", r2_train="", r2_fold_vs_own_mean=round(r2l, 4),
                         pred_min="", pred_max="", y_test_min="", y_test_max="",
                         ssr_fold=round(float(np.nansum((y - osr) ** 2)), 4),
                         share_of_total_SStot=""))

    out = os.path.join(HERE, "negative_r2_diagnostics.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print("\nWROTE %s" % out)


if __name__ == "__main__":
    main()
