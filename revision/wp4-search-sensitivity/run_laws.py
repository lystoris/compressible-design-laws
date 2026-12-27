#!/usr/bin/env python3
"""WP-4 Task D: representative laws, held-out predictions and an interpretability
characterisation for the deep subset spanning the effective-dimensionality range
(Referee 2 comments 3 and 6.3).

For each landscape, under the published search config (greedy, L=10, library set
by the frac_binary gate, top-40 prescreen):
  * the law refit on all rows -- the law one would actually report;
  * the law recovered in each of the 5 published CV folds, so the reader can see
    whether "the law" is stable or is a different expression every fold;
  * out-of-fold predictions vs observations (fig-ready CSV);
  * interpretability metrics: term count, node count, distinct variable count,
    operator types, and cross-fold term-set agreement (mean pairwise Jaccard).

Usage:
  PYTHONPATH=../analysis-base/src:../analysis-base/scripts \
  /usr/bin/python3 run_laws.py --traj t3 [--budget 10]
Seed: subsample seed 3 (t3); KFold(5, shuffle=True, random_state=0).
"""
from __future__ import annotations
import argparse
import itertools
import json
import os
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
import srsens as S  # noqa: E402
from cdl.stats import r2_det  # noqa: E402
from sklearn.model_selection import KFold  # noqa: E402
from run_baselines import DEEP  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
WP1 = os.path.join(os.path.dirname(HERE), "wp1-panel-reconciliation")


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if (a | b) else 1.0


def pretty(terms_sel, coef, dp=3):
    """Readable law: intercept + sum of coefficient*term on the RAW term scale."""
    parts = ["%+.*g" % (dp, coef[0])]
    for t, c in zip(terms_sel, coef[1:]):
        parts.append("%+.*g*%s" % (dp, c, t["name"]))
    return " ".join(parts)


def analyse(X, y, feat, library, budget, topk=S.TOPK):
    n, d = X.shape
    nf = min(S.N_OUTER, n) if n >= S.N_OUTER else max(2, n // 2)
    kf = KFold(nf, shuffle=True, random_state=0)
    oof = np.full(n, np.nan)
    fold_id = np.full(n, -1)
    fold_laws = []
    for f, (a, b) in enumerate(kf.split(X)):
        Xtr, Xte, ytr = X[a], X[b], y[a]
        if topk and d > topk:
            kp = S.screen(Xtr, ytr, topk)
            Xtr2, Xte2, fn = Xtr[:, kp], Xte[:, kp], [feat[i] for i in kp]
        else:
            Xtr2, Xte2, fn = Xtr, Xte, list(feat)
        terms = S.build_terms_spec(Xtr2.shape[1], fn, library)
        Ttr = S.materialise(Xtr2, terms)
        costs = np.array([t["cost"] for t in terms], float)
        sel = S.greedy_select(Ttr, ytr, costs, budget)
        fold_id[b] = f
        if sel:
            coef = S.ols_fit(Ttr[:, sel], ytr)
            oof[b] = S.ols_pred(S.materialise(Xte2, [terms[k] for k in sel]), coef)
            ts = [terms[k] for k in sel]
            fold_laws.append(dict(fold=f, law=pretty(ts, coef),
                                  terms=[t["name"] for t in ts],
                                  kinds=[t["kind"] for t in ts],
                                  nodes=int(S.nodes_of(ts)),
                                  train_r2=float(r2_det(
                                      ytr, S.ols_pred(Ttr[:, sel], coef)))))
        else:
            oof[b] = ytr.mean()
            fold_laws.append(dict(fold=f, law="%+.3g" % ytr.mean(), terms=[],
                                  kinds=[], nodes=0, train_r2=0.0))
    # law refit on all rows (same config, no held-out split)
    if topk and d > topk:
        kp = S.screen(X, y, topk)
        Xa, fn = X[:, kp], [feat[i] for i in kp]
    else:
        Xa, fn = X, list(feat)
    terms = S.build_terms_spec(Xa.shape[1], fn, library)
    Ta = S.materialise(Xa, terms)
    costs = np.array([t["cost"] for t in terms], float)
    sel = S.greedy_select(Ta, y, costs, budget)
    ts = [terms[k] for k in sel]
    coef = S.ols_fit(Ta[:, sel], y) if sel else np.array([y.mean()])
    whole = dict(law=pretty(ts, coef) if sel else "%+.3g" % y.mean(),
                 terms=[t["name"] for t in ts], kinds=[t["kind"] for t in ts],
                 nodes=int(S.nodes_of(ts)),
                 n_vars=len({v for t in ts for v in t["vars"]}),
                 train_r2=float(r2_det(y, S.ols_pred(Ta[:, sel], coef))) if sel else 0.0)
    jac = [jaccard(a["terms"], b["terms"])
           for a, b in itertools.combinations(fold_laws, 2)]
    return dict(r2_oof=float(r2_det(y, oof)), oof=oof, fold_id=fold_id,
                fold_laws=fold_laws, whole=whole,
                mean_fold_jaccard=float(np.mean(jac)) if jac else 1.0,
                n_distinct_fold_laws=len({tuple(sorted(f["terms"]))
                                          for f in fold_laws}))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", default="t3")
    ap.add_argument("--budget", type=int, default=10)
    args = ap.parse_args()
    panel = pd.read_csv(os.path.join(WP1, "population_after_%s.csv" % args.traj))
    panel = panel[panel.id != "smanski-nif"]
    rows, laws, preds = [], {}, []
    for did in DEEP:
        r0 = panel[panel.id == did]
        if r0.empty:
            continue
        r0 = r0.iloc[0]
        src = "curated" if r0["source"] == "curated" else "pg"
        X, y, feat, groups, nomd = S.load_any(did, src, args.traj)
        library, fb = S.published_library(X)
        a = analyse(X, y, feat, library, args.budget)
        w = a["whole"]
        kinds = sorted(set(w["kinds"]))
        rows.append(dict(id=did, source=r0["source"], eff_d=float(r0["eff_d"]),
                         nom_d=int(r0["nom_d"]), N=len(y), library=library,
                         r2_oof=round(a["r2_oof"], 4),
                         r2_published=float(r0["r2_law"]),
                         n_terms=len(w["terms"]), nodes=w["nodes"],
                         n_vars=w["n_vars"],
                         operator_types=",".join(kinds) if kinds else "(none)",
                         train_r2_whole=round(w["train_r2"], 4),
                         mean_fold_jaccard=round(a["mean_fold_jaccard"], 3),
                         n_distinct_fold_laws=a["n_distinct_fold_laws"],
                         law=w["law"]))
        laws[did] = dict(whole=w, folds=a["fold_laws"], library=library,
                         eff_d=float(r0["eff_d"]), r2_oof=a["r2_oof"])
        for i in range(len(y)):
            preds.append(dict(id=did, eff_d=float(r0["eff_d"]), i=i,
                              observed=float(y[i]), predicted=float(a["oof"][i]),
                              fold=int(a["fold_id"][i])))
        print("%-36s eff_d=%7.2f terms=%d nodes=%2d vars=%d ops=%-22s "
              "r2=%+.3f jac=%.2f" % (did, r0["eff_d"], len(w["terms"]), w["nodes"],
                                     w["n_vars"], ",".join(kinds), a["r2_oof"],
                                     a["mean_fold_jaccard"]), flush=True)
    sfx = "" if args.budget == 10 else "_L%d" % args.budget
    pd.DataFrame(rows).sort_values("eff_d").to_csv(
        os.path.join(HERE, "taskD_laws%s.csv" % sfx), index=False)
    json.dump(laws, open(os.path.join(HERE, "taskD_laws%s.json" % sfx), "w"), indent=1)
    pd.DataFrame(preds).to_csv(
        os.path.join(HERE, "taskD_heldout_predictions%s.csv" % sfx), index=False)


if __name__ == "__main__":
    main()
