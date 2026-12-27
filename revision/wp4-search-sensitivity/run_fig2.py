#!/usr/bin/env python3
"""WP-4 Task E: regenerate Figure 2 from the audited round-08 pipeline and
identify exactly what separates Figure 2A's tryptophan R2 (+0.33) from Table 1's
(-0.269)  [Referee 3, comment 2.1].

Figure 2A's committed input, figures/data/anchor_table.csv, is the round-03-t3
anchor output (figures/R/fig2.R says so in a comment).  Round-03's
load_anchors() applies `np.log10` to tryptophan's five promoter-strength
features and to no other anchor
(research-loop/.../round-03/runs/round-03-t3/work/analysis.py:330).  That single
line is the candidate mechanism, and it is testable: it moves the black-box
ceiling as well as the law, which no term-library change can do, and it predicts
that the other three anchors reproduce bit-for-bit under round-08.  This script
tests it by running the audited round-08 engine on tryptophan with and without
the log10 transform, crossed with the frac_binary gate.

Outputs
  fig2_tryptophan_bisect.csv        the 2x2 (features x library) bisect
  fig2_tryptophan_laws.json         per-fold laws for each cell
  fig2a_anchor_table_round08.csv    Figure 2A regenerated on round-08
  fig2b_population_round08.csv      Figure 2B regenerated on the n=78 panel
  fig2_oof_predictions.csv          held-out predictions for the anchors

Usage:
  PYTHONPATH=../analysis-base/src:../analysis-base/scripts \
  /usr/bin/python3 run_fig2.py
Seed: trajectory t3 (subsample seed 3); KFold(5, shuffle=True, random_state=0).
"""
from __future__ import annotations
import json
import os
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
import srsens as S  # noqa: E402
from cdl.stats import r2_det  # noqa: E402
from cdl.blackbox import tune_svr, svr_pred  # noqa: E402
from sklearn.model_selection import KFold  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REVROOT = os.path.dirname(HERE)          # revision/
REPO = os.path.dirname(REVROOT)          # repository root
WP1 = os.path.join(REVROOT, "wp1-panel-reconciliation")
PROTEIN_CUR = {"poelwijk", "gb1", "avgfp", "aav"}   # from scripts/build_figure_data.py


def run_anchor_full(X, y, feat, library, budget=10, topk=S.TOPK, with_bb=True):
    """The published run_anchor (SR + SVR ceiling) with the search config exposed."""
    n, d = X.shape
    nf = min(S.N_OUTER, n) if n >= S.N_OUTER else max(2, n // 2)
    kf = KFold(nf, shuffle=True, random_state=0)
    osr, obb = np.full(n, np.nan), np.full(n, np.nan)
    laws, nodes, screened = [], [], []
    for a, b in kf.split(X):
        Xtr, Xte, ytr = X[a], X[b], y[a]
        if topk and d > topk:
            kp = S.screen(Xtr, ytr, topk)
            Xtr2, Xte2, fn = Xtr[:, kp], Xte[:, kp], [feat[i] for i in kp]
        else:
            Xtr2, Xte2, fn = Xtr, Xte, list(feat)
        screened.append(Xtr2.shape[1])
        terms = S.build_terms_spec(Xtr2.shape[1], fn, library)
        Ttr = S.materialise(Xtr2, terms)
        costs = np.array([t["cost"] for t in terms], float)
        sel = S.greedy_select(Ttr, ytr, costs, budget)
        if sel:
            coef = S.ols_fit(Ttr[:, sel], ytr)
            osr[b] = S.ols_pred(S.materialise(Xte2, [terms[k] for k in sel]), coef)
            laws.append(" + ".join(terms[k]["name"] for k in sel))
            nodes.append(S.nodes_of([terms[k] for k in sel]))
        else:
            osr[b] = ytr.mean()
            laws.append("(intercept only)")
            nodes.append(0)
        if with_bb:
            obb[b] = svr_pred(Xtr2, ytr, Xte2, tune_svr(Xtr2, ytr))
    r2l = float(r2_det(y, osr))
    r2b = float(r2_det(y, obb)) if with_bb else float("nan")
    return dict(r2_law=r2l, r2_bb=r2b, laws=laws,
                median_nodes=int(np.median(nodes)),
                screened_features=int(np.round(np.mean(screened))),
                oof_law=osr, oof_bb=obb)


def lam(r2l, r2b, eps=1e-9):
    raw = r2l / max(r2b, eps)
    return float(raw), float(np.clip(raw, 0.0, 1.0))


def main():
    out_rows, laws_out, oof_rows = [], {}, []

    # ---------------- (1) the tryptophan bisect -----------------------------
    X, y, feat, groups, nomd = S.load_curated("tryptophan", "t3")
    pub_lib, frac_bin = S.published_library(X)
    print("tryptophan: N=%d d=%d frac_binary=%.2f published library=%s"
          % (len(y), X.shape[1], frac_bin, pub_lib))
    Xlog = np.log10(np.clip(X, 1e-9, None))     # round-03 analysis.py:330
    for feats_name, Xv in (("raw (round-08, audited)", X),
                           ("log10 (round-03, Fig 2A)", Xlog)):
        for library in ("inter_nl", "inter"):
            r = run_anchor_full(Xv, y, feat, library)
            lr, lc = lam(r["r2_law"], r["r2_bb"])
            out_rows.append(dict(features=feats_name, library=library,
                                 gate_equivalent=("gate ON: reciprocal/ratio allowed"
                                                  if library == "inter_nl" else
                                                  "gate OFF: products only"),
                                 r2_law=round(r["r2_law"], 4),
                                 r2_bb=round(r["r2_bb"], 4),
                                 lambda_ratio=round(lr, 4),
                                 lambda_clipped=round(lc, 4),
                                 median_nodes=r["median_nodes"],
                                 example_law=r["laws"][0]))
            laws_out["%s | %s" % (feats_name, library)] = r["laws"]
            print("  %-26s %-9s r2_law=%+.4f r2_bb=%+.4f  %s"
                  % (feats_name, library, r["r2_law"], r["r2_bb"], r["laws"][0]))
    pd.DataFrame(out_rows).to_csv(
        os.path.join(HERE, "fig2_tryptophan_bisect.csv"), index=False)
    json.dump(laws_out, open(os.path.join(HERE, "fig2_tryptophan_laws.json"), "w"),
              indent=1)

    # ---------------- (2) Figure 2A regenerated on round-08 -----------------
    anchors = [("beta-carotene", "betacarotene"), ("tryptophan", "tryptophan"),
               ("limonene", "limonene"), ("isoprenol", "isoprenol")]
    canon = pd.read_csv(os.path.join(
        REPO, "figures", "data", "anchor_table.csv"))
    rows = []
    for did, canon_name in anchors:
        X, y, feat, groups, nomd = S.load_curated(did, "t3")
        library, fb = S.published_library(X)
        r = run_anchor_full(X, y, feat, library)
        lr, lc = lam(r["r2_law"], r["r2_bb"])
        c = canon[canon.anchor == canon_name].iloc[0]
        rows.append(dict(anchor=canon_name, id=did, d=nomd, N=len(y),
                         nfolds=S.N_OUTER, r2_law=round(r["r2_law"], 4),
                         r2_blackbox=round(r["r2_bb"], 4),
                         lambda_ratio=round(lr, 4), lambda_clipped=round(lc, 4),
                         median_nodes=r["median_nodes"],
                         screened_features=r["screened_features"],
                         library=library, allow_nonlinear=(library == "inter_nl"),
                         example_law=r["laws"][0],
                         canonical_r2_law=float(c.r2_law),
                         canonical_r2_blackbox=float(c.r2_blackbox),
                         delta_r2_law=round(r["r2_law"] - float(c.r2_law), 4),
                         reproduces_canonical=bool(
                             abs(r["r2_law"] - float(c.r2_law)) < 5e-4)))
        for i, (o, p) in enumerate(zip(y, r["oof_law"])):
            oof_rows.append(dict(anchor=canon_name, i=i, observed=float(o),
                                 predicted_law=float(p),
                                 predicted_blackbox=float(r["oof_bb"][i])))
        print("  Fig2A %-14s r2_law=%+.4f (canonical %+.4f) r2_bb=%+.4f (canonical %+.4f)"
              % (canon_name, r["r2_law"], float(c.r2_law), r["r2_bb"],
                 float(c.r2_blackbox)))
    pd.DataFrame(rows).to_csv(
        os.path.join(HERE, "fig2a_anchor_table_round08.csv"), index=False)
    pd.DataFrame(oof_rows).to_csv(
        os.path.join(HERE, "fig2_oof_predictions.csv"), index=False)

    # ---------------- (3) Figure 2B regenerated on the n=78 panel -----------
    pop = pd.read_csv(os.path.join(WP1, "population_after_t3.csv"))
    pop = pop[pop.id != "smanski-nif"].copy()

    def domain(idv, src):
        if src != "curated":
            return "protein"
        if idv == "vanlent-simulator":
            return "simulator"
        return "protein" if idv in PROTEIN_CUR else "metabolic"

    pop["domain"] = [domain(i, s) for i, s in zip(pop["id"], pop["source"])]
    pop["compresses"] = np.where(pop.r2_law >= 0.7, "full", "partial-or-none")
    pop[["id", "source", "domain", "nom_d", "eff_d", "r2_law", "r2_bb", "N",
         "compresses"]].to_csv(
        os.path.join(HERE, "fig2b_population_round08.csv"), index=False)
    print("  Fig2B: n=%d landscapes written (full compressors: %d)"
          % (len(pop), int((pop.r2_law >= 0.7).sum())))


if __name__ == "__main__":
    main()
