#!/usr/bin/env python3
"""WP-4 Task C: how the published pipeline handles missing data and replicates,
measured rather than asserted (Referee 2 comment 3, final sentence).

Per landscape:
  * rows in the raw file, rows after the pipeline's dropna, rows actually used;
  * non-finite cells in the encoded design matrix (cdl.compressibility._design
    silently maps non-finite term values to 0.0, so this is worth counting);
  * duplicate design rows: identical feature vectors = unaggregated replicates;
  * leakage_rate: the fraction of held-out rows, under the published
    KFold(5, shuffle=True, random_state=0), whose exact design also occurs in
    that fold's training set -- a replicate split across folds is a free answer;
  * r2 after collapsing replicates to their mean, which is what "replicate
    aggregation" would mean, versus the published r2 on unaggregated rows.

Usage:
  PYTHONPATH=../analysis-base/src:../analysis-base/scripts \
  /usr/bin/python3 run_dataprops.py --traj t3
"""
from __future__ import annotations
import argparse
import os
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
import srsens as S  # noqa: E402
from sklearn.model_selection import KFold  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = S.BASE
WP1 = os.path.join(os.path.dirname(HERE), "wp1-panel-reconciliation")
PG_CHECK = ["RL20_AQUAE_Tsuboyama_2023_1GYZ", "PHOT_CHLRE_Chen_2023",
            "DLG4_HUMAN_Faure_2021", "SPG1_STRSG_Olson_2014",
            "D7PM05_CLYGR_Somermeyer_2022"]


def leakage_rate(X):
    """Mean fraction of test rows whose exact design also appears in training."""
    n = len(X)
    nf = min(S.N_OUTER, n) if n >= S.N_OUTER else max(2, n // 2)
    kf = KFold(nf, shuffle=True, random_state=0)
    keys = [X[i].tobytes() for i in range(n)]
    rates = []
    for a, b in kf.split(X):
        tr = set(keys[i] for i in a)
        rates.append(np.mean([keys[i] in tr for i in b]))
    return float(np.mean(rates))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", default="t3")
    args = ap.parse_args()
    panel = pd.read_csv(os.path.join(WP1, "population_after_%s.csv" % args.traj))
    panel = panel[panel.id != "smanski-nif"]
    man = pd.read_csv(os.path.join(BASE, "data", "cleaned", "manifest.csv"))
    rows = []
    ids = [i for i in panel[panel.source == "curated"].id.tolist()] + PG_CHECK
    for did in ids:
        r0 = panel[panel.id == did].iloc[0]
        src = "curated" if r0["source"] == "curated" else "pg"
        raw_rows = np.nan
        n_drop = np.nan
        if src == "curated":
            raw = pd.read_csv(os.path.join(BASE, "data", "cleaned", "%s.csv" % did))
            raw_rows = len(raw)
            n_drop = int(raw["phenotype"].isna().sum())
        X, y, feat, groups, nomd = S.load_any(did, src, args.traj)
        lib, fb = S.published_library(X)
        nonfinite = int((~np.isfinite(X)).sum())
        # duplicate designs
        _, inv, cnt = np.unique(X, axis=0, return_inverse=True, return_counts=True)
        n_unique = int(len(cnt))
        dup_rows = int((cnt[inv] > 1).sum())
        maxmult = int(cnt.max())
        # within-replicate spread relative to overall
        spreads = [np.std(y[inv == g]) for g in np.nonzero(cnt > 1)[0]]
        rel_spread = (float(np.median(spreads) / (np.std(y) or 1.0))
                      if spreads else float("nan"))
        lk = leakage_rate(X)
        # replicate-aggregated refit
        r2_agg = float("nan")
        if n_unique < len(y):
            Xa = np.array([X[inv == g][0] for g in range(n_unique)])
            ya = np.array([y[inv == g].mean() for g in range(n_unique)])
            r2_agg = S.run_sr(Xa, ya, feat, library=lib, budget=10,
                              selector="greedy", topk=S.TOPK)["r2"]
        rows.append(dict(id=did, source=r0["source"], eff_d=float(r0["eff_d"]),
                         raw_rows=raw_rows, missing_phenotype_dropped=n_drop,
                         rows_used=len(y), encoded_cols=X.shape[1],
                         nonfinite_cells=nonfinite, unique_designs=n_unique,
                         rows_in_duplicate_groups=dup_rows,
                         max_replicate_multiplicity=maxmult,
                         median_within_replicate_sd_over_total_sd=
                         round(rel_spread, 3) if rel_spread == rel_spread else "",
                         leakage_rate=round(lk, 4),
                         r2_published=float(r0["r2_law"]),
                         r2_replicates_aggregated=
                         round(r2_agg, 4) if r2_agg == r2_agg else "",
                         delta=round(r2_agg - float(r0["r2_law"]), 4)
                         if r2_agg == r2_agg else ""))
        print("%-34s rows=%5d unique=%5d maxmult=%3d leak=%.3f r2=%+.3f agg=%s"
              % (did, len(y), n_unique, maxmult, lk, float(r0["r2_law"]),
                 ("%+.3f" % r2_agg) if r2_agg == r2_agg else "n/a"), flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(HERE, "taskC_data_handling.csv"),
                              index=False)
    # the uniformity-of-settings audit, read off the drivers
    print("\n-- settings actually used, per driver (read from code) --")
    for f, note in [("scripts/run_panel.py", "curated panel"),
                    ("scripts/run_proteingym.py", "ProteinGym"),
                    ("scripts/run_decoupling.py", "synthetic grid")]:
        txt = open(os.path.join(BASE, f)).read()
        print("%-28s max_n default=%s | topk=%s | allow_nonlinear=%s"
              % (note,
                 txt.split('"--max-n", type=int, default=')[1].split(")")[0]
                 if '"--max-n"' in txt else "n/a",
                 "40" if "topk=40" in txt else "?",
                 "gate" if "frac_binary" in txt else
                 ("True" if "allow_nonlinear=True" in txt else "False")))


if __name__ == "__main__":
    main()
