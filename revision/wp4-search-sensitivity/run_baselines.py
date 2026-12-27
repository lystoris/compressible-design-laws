#!/usr/bin/env python3
"""WP-4 Task B: bounded-complexity symbolic regression vs simple interpretable
baselines (Referee 2 comments 3 and 6.3), on identical held-out splits.

Every model sees exactly the same thing as the published symbolic search: the
published outer KFold(5, shuffle=True, random_state=0) splits, and the same
top-40 |Spearman| prescreen fitted on each training fold.  Scored with the same
cdl.stats.r2_det on pooled out-of-fold predictions.

Models
  sr_published   greedy forward selection, published node budget L=10, library
                 set by the published frac_binary gate
  linear         OLS on the screened main effects (min-norm lstsq)
  tree3 / tree5  decision tree, max_depth 3 / 5
  lasso_inter    LASSO over main effects + all pairwise products (sparse
                 regression with interaction terms), alpha by internal 3-fold CV
  blackbox       the published SVR anchor (cdl.blackbox), only with --with-blackbox

Two questions are answered separately:
  fit        out-of-fold R2det
  selection  top-1 regret and top-100 overlap of the designs each model would
             pick (cdl.selection, imported verbatim)

One shard per landscape; resumable.

Usage:
  PYTHONPATH=../analysis-base/src:../analysis-base/scripts \
  /usr/bin/python3 run_baselines.py --traj t3 --subset deep [--with-blackbox]
"""
from __future__ import annotations
import argparse
import itertools
import json
import os
import time
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
import srsens as S  # noqa: E402
from cdl.stats import r2_det  # noqa: E402
from cdl.selection import top1_regret, topk_overlap  # noqa: E402
from sklearn.model_selection import KFold  # noqa: E402
from sklearn.tree import DecisionTreeRegressor  # noqa: E402
from sklearn.linear_model import LassoCV  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SHARDS = os.path.join(HERE, "shards")
LOGS = os.path.join(HERE, "logs")
WP1 = os.path.join(os.path.dirname(HERE), "wp1-panel-reconciliation")

# Stratified deep subset spanning the whole effective-dimensionality range
# (t3 eff_d in brackets), used for every per-landscape deep analysis in WP-4.
DEEP = ["beta-carotene",                      # 1.26  only full compressor
        "pca-paperA",                         # 2.07
        "RL20_AQUAE_Tsuboyama_2023_1GYZ",     # 2.11
        "vanlent-simulator",                  # 2.85  simulator
        "tryptophan",                         # 3.39  the R3 2.1 dataset
        "gb1",                                # 3.93  encoding contrast
        "poelwijk",                           # 4.02  keystone
        "PHOT_CHLRE_Chen_2023",               # 4.53
        "limonene",                           # 6.17
        "isoprenol",                          # 12.10
        "DLG4_HUMAN_Faure_2021",              # 14.31
        "SPG1_STRSG_Olson_2014",              # 25.80
        "avgfp",                              # 80.81
        "D7PM05_CLYGR_Somermeyer_2022"]       # 105.87


def inter_matrix(Xs):
    """Main effects + all pairwise products (the LASSO baseline's design)."""
    d = Xs.shape[1]
    cols = [Xs]
    if d > 1:
        ii, jj = np.triu_indices(d, 1)
        cols.append(Xs[:, ii] * Xs[:, jj])
    return np.column_stack(cols)


def inter_names(fn):
    d = len(fn)
    names = list(fn)
    names += ["%s*%s" % (fn[i], fn[j]) for i, j in itertools.combinations(range(d), 2)]
    return names


def run_all(X, y, feat, library, with_blackbox=False, budget=10, with_lasso=True):
    n, d = X.shape
    nf = min(S.N_OUTER, n) if n >= S.N_OUTER else max(2, n // 2)
    kf = KFold(nf, shuffle=True, random_state=0)
    names = ["sr_published", "linear", "tree3", "tree5"]
    if with_lasso:
        names.append("lasso_inter")
    if with_blackbox:
        names.append("blackbox")
    oof = {m: np.full(n, np.nan) for m in names}
    extra = dict(lasso_nnz=[], sr_nterms=[])
    for a, b in kf.split(X):
        Xtr, Xte, ytr = X[a], X[b], y[a]
        if S.TOPK and d > S.TOPK:
            kp = S.screen(Xtr, ytr, S.TOPK)
            Xtr2, Xte2, fn = Xtr[:, kp], Xte[:, kp], [feat[i] for i in kp]
        else:
            Xtr2, Xte2, fn = Xtr, Xte, list(feat)
        # ---- symbolic regression, published config
        terms = S.build_terms_spec(Xtr2.shape[1], fn, library)
        Ttr = S.materialise(Xtr2, terms)
        costs = np.array([t["cost"] for t in terms], float)
        sel = S.greedy_select(Ttr, ytr, costs, budget)
        if sel:
            coef = S.ols_fit(Ttr[:, sel], ytr)
            oof["sr_published"][b] = S.ols_pred(
                S.materialise(Xte2, [terms[k] for k in sel]), coef)
        else:
            oof["sr_published"][b] = ytr.mean()
        extra["sr_nterms"].append(len(sel))
        # ---- standardisation shared by linear / lasso
        mu, sd = Xtr2.mean(0), Xtr2.std(0)
        sd = np.where(sd < 1e-12, 1.0, sd)
        Ztr, Zte = (Xtr2 - mu) / sd, (Xte2 - mu) / sd
        # ---- OLS on main effects
        A = np.column_stack([np.ones(len(ytr)), Ztr])
        c, _, _, _ = np.linalg.lstsq(A, ytr, rcond=None)
        oof["linear"][b] = np.column_stack([np.ones(len(b)), Zte]) @ c
        # ---- trees (raw features; trees are scale-invariant)
        for dep, nm in ((3, "tree3"), (5, "tree5")):
            t = DecisionTreeRegressor(max_depth=dep, random_state=0).fit(Xtr2, ytr)
            oof[nm][b] = t.predict(Xte2)
        # ---- LASSO with interaction terms
        if not with_lasso:
            if with_blackbox:
                from cdl.blackbox import tune_svr, svr_pred
                oof["blackbox"][b] = svr_pred(Xtr2, ytr, Xte2, tune_svr(Xtr2, ytr))
            continue
        Itr, Ite = inter_matrix(Ztr), inter_matrix(Zte)
        imu, isd = Itr.mean(0), Itr.std(0)
        isd = np.where(isd < 1e-12, 1.0, isd)
        Itr, Ite = (Itr - imu) / isd, (Ite - imu) / isd
        lcv = LassoCV(n_alphas=50, cv=min(3, max(2, len(ytr) // 10)), n_jobs=1,
                      max_iter=20000, random_state=0).fit(Itr, ytr)
        oof["lasso_inter"][b] = lcv.predict(Ite)
        extra["lasso_nnz"].append(int((np.abs(lcv.coef_) > 0).sum()))
        # ---- published black box
        if with_blackbox:
            from cdl.blackbox import tune_svr, svr_pred
            oof["blackbox"][b] = svr_pred(Xtr2, ytr, Xte2, tune_svr(Xtr2, ytr))
    out = {}
    for m in names:
        p = oof[m]
        out[m] = dict(r2=float(r2_det(y, p)),
                      top1_regret=float(top1_regret(y, p)),
                      top100_overlap=int(topk_overlap(y, p, 100)))
    out["_extra"] = dict(lasso_nnz_mean=float(np.mean(extra["lasso_nnz"]))
                         if extra["lasso_nnz"] else float("nan"),
                         sr_nterms_mean=float(np.mean(extra["sr_nterms"])),
                         n_folds=int(nf))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", default="t3")
    ap.add_argument("--subset", default="deep", help="deep | all | rest | comma-list")
    ap.add_argument("--with-blackbox", action="store_true")
    ap.add_argument("--no-lasso", action="store_true",
                    help="skip the LASSO-with-interactions baseline; it dominates the "
                         "runtime on high-effective-d landscapes. Shards are tagged "
                         "'nolasso' so they are never confused with full runs.")
    ap.add_argument("--max-seconds", type=float, default=5400.0)
    args = ap.parse_args()

    panel = pd.read_csv(os.path.join(WP1, "population_after_%s.csv" % args.traj))
    panel = panel[panel.id != "smanski-nif"].reset_index(drop=True)
    if args.subset == "deep":
        ids = [i for i in DEEP if i in set(panel.id)]
    elif args.subset == "all":
        ids = panel.id.tolist()
    elif args.subset == "rest":
        ids = [i for i in panel.id.tolist() if i not in DEEP]
    else:
        ids = args.subset.split(",")
    tag = "bb" if args.with_blackbox else ("nolasso" if args.no_lasso else "nobb")
    log = open(os.path.join(LOGS, "taskB_%s_%s.log" % (args.traj, tag)), "a")

    def say(m):
        print(m, flush=True)
        log.write(m + "\n")
        log.flush()

    say("== Task B baselines, traj=%s, %d landscapes, blackbox=%s, %s =="
        % (args.traj, len(ids), args.with_blackbox, time.strftime("%H:%M:%S")))
    t_start = time.time()
    for k, did in enumerate(ids):
        row = panel[panel.id == did]
        if row.empty:
            say("[skip] %s not in panel" % did)
            continue
        row = row.iloc[0]
        src = "curated" if row["source"] == "curated" else "pg"
        path = os.path.join(SHARDS, "taskB_%s_%s_%s.json" % (args.traj, tag, did))
        if os.path.exists(path):
            continue
        if time.time() - t_start > args.max_seconds:
            say("[stop] wall-clock limit before %s" % did)
            break
        t0 = time.time()
        try:
            X, y, feat, groups, nomd = S.load_any(did, src, args.traj)
            lib, frac_bin = S.published_library(X)
            res = run_all(X, y, feat, lib, with_blackbox=args.with_blackbox,
                          with_lasso=not args.no_lasso)
        except Exception as e:
            say("[err] %s: %s" % (did, e))
            continue
        rec = dict(id=did, source=row["source"], traj=args.traj, N=int(len(y)),
                   n_cols=int(X.shape[1]), nom_d=int(row["nom_d"]),
                   eff_d=float(row["eff_d"]), library=lib,
                   r2_law_published=float(row["r2_law"]),
                   r2_bb_published=float(row["r2_bb"]),
                   sec=round(time.time() - t0, 1), models=res)
        json.dump(rec, open(path, "w"), indent=1)
        say("[%2d/%2d] %-36s eff_d=%7.2f sr=%+.3f lin=%+.3f tree3=%+.3f "
            "lasso=%s%s (%.0fs)"
            % (k + 1, len(ids), did, row["eff_d"], res["sr_published"]["r2"],
               res["linear"]["r2"], res["tree3"]["r2"],
               ("%+.3f" % res["lasso_inter"]["r2"]) if "lasso_inter" in res else "skip",
               (" bb=%+.3f" % res["blackbox"]["r2"]) if args.with_blackbox else "",
               time.time() - t0))
    say("== done in %.1f min ==" % ((time.time() - t_start) / 60))


if __name__ == "__main__":
    main()
