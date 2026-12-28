#!/usr/bin/env python3
"""
WP-5 step 1: recover the ENCODED FEATURE COUNT (number of columns in the design
matrix X actually handed to the symbolic-regression anchor) for every landscape
in the de-duplicated n=79 panel, for each of the three trajectories.

`nom_d` in the published tables is NOT the encoded width: nom_d = len(set(groups))
= number of design *variables* / mutated positions, whereas the anchor sees
X.shape[1] = sum over variables of (levels - 1) for categoricals / one-hot
positions, and 1 for each continuous variable.

This reproduces exactly the encoding steps of the two published drivers
(scripts/run_panel.py -> cdl.encoding.load, max_n=2000;
 scripts/run_proteingym.py -> its own load_assay, max_n=1500), with the same
per-trajectory seeds (t1->1, t2->2, t3->3), but stops before any model fit,
so it is cheap.

Run (from the repository root):
  PYTHONPATH=src /usr/bin/python3 <this file>
"""
from __future__ import annotations
import os
import sys
import json
import time
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

# Paths resolve from this file's location, so the script runs from any checkout.
# REVROOT is analysis/ (this subtree); REPO is the repository root.
_HERE = os.path.dirname(os.path.abspath(__file__))
REVROOT = os.path.dirname(_HERE)
REPO = os.path.dirname(REVROOT)
BASE = REVROOT
ANALYSIS = REPO
WP1 = os.path.join(BASE, "wp1-panel-reconciliation")
OUT = os.path.join(BASE, "wp5-confounds")
sys.path.insert(0, os.path.join(REPO, "src"))

from cdl.encoding import load, parse_aa  # noqa: E402

SEEDS = {"t1": 1, "t2": 2, "t3": 3}
MAXN_CURATED = 2000   # run_panel.py default
MAXN_PG = 1500        # run_proteingym.py default


def pg_width(did, data_dir, max_n, seed):
    """Byte-for-byte the encoding half of run_proteingym.load_assay."""
    pg = os.path.join(data_dir, "DMS_ProteinGym_substitutions")
    df = pd.read_csv(os.path.join(pg, did + ".csv"),
                     usecols=["mutant", "DMS_score"]).dropna(subset=["DMS_score"])
    if len(df) > max_n:
        df = df.sample(max_n, random_state=seed)
    aas = df["mutant"].apply(parse_aa)
    pos = sorted({p for d in aas for p in d})
    cols, groups = [], []
    for p in pos:
        letters = sorted({d.get(p, "_") for d in aas})
        if len(letters) < 2:
            continue
        for L in letters[1:]:
            cols.append([1.0 if d.get(p, "_") == L else 0.0 for d in aas])
            groups.append("p%d" % p)
    if not cols:
        return None
    X = np.array(cols, float).T
    keep = [i for i in range(X.shape[1]) if np.std(X[:, i]) > 1e-12]
    X = X[:, keep]
    groups = [groups[i] for i in keep]
    return X.shape[1], len(set(groups)), X.shape[0]


def main():
    man = pd.read_csv(os.path.join(ANALYSIS, "data", "cleaned", "manifest.csv"))
    rows = []
    log = open(os.path.join(OUT, "encoded_width.log"), "w")
    for traj, seed in SEEDS.items():
        pop = pd.read_csv(os.path.join(WP1, "population_after_%s.csv" % traj))
        for _, r in pop.iterrows():
            did, src = r["id"], r["source"]
            t0 = time.time()
            try:
                if src == "curated":
                    m = man[man.id == did]
                    enc = m.iloc[0]["encoding"]
                    X, y, feat, groups, nomd = load(
                        os.path.join(ANALYSIS, "data", "cleaned", did + ".csv"),
                        enc, max_n=MAXN_CURATED, seed=seed)
                    p_enc, nomd2, nrow = X.shape[1], nomd, X.shape[0]
                else:
                    p_enc, nomd2, nrow = pg_width(
                        did, os.path.join(ANALYSIS, "data", "proteingym"),
                        MAXN_PG, seed)
                rows.append(dict(traj=traj, id=did, source=src,
                                 p_encoded=int(p_enc), nom_d_recomputed=int(nomd2),
                                 nom_d_published=int(r["nom_d"]),
                                 N_recomputed=int(nrow), N_published=int(r["N"])))
                msg = "[%s] %-36s p_enc=%5d nom_d=%4d (pub %4d) N=%5d (pub %5d) %.1fs" % (
                    traj, did, p_enc, nomd2, r["nom_d"], nrow, r["N"], time.time() - t0)
            except Exception as e:
                rows.append(dict(traj=traj, id=did, source=src, p_encoded=np.nan,
                                 nom_d_recomputed=np.nan,
                                 nom_d_published=int(r["nom_d"]),
                                 N_recomputed=np.nan, N_published=int(r["N"])))
                msg = "[%s] %-36s ERROR %s" % (traj, did, e)
            print(msg, flush=True)
            log.write(msg + "\n")
            log.flush()
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "encoded_width.csv"), index=False)
    # integrity check: does recomputation reproduce published nom_d and N?
    chk = dict(
        n_rows=len(df),
        n_failed=int(df.p_encoded.isna().sum()),
        nom_d_mismatches=int((df.nom_d_recomputed != df.nom_d_published).sum()),
        N_mismatches=int((df.N_recomputed != df.N_published).sum()),
    )
    json.dump(chk, open(os.path.join(OUT, "encoded_width_check.json"), "w"), indent=2)
    print(json.dumps(chk, indent=2))
    log.write(json.dumps(chk) + "\n")
    log.close()


if __name__ == "__main__":
    main()
