#!/usr/bin/env python3
"""
WP-5 Task D: provenance of Figure 3B's rho and p-value, and recomputation of the
cluster-robust permutation p-value for the estimand that is ACTUALLY PLOTTED.

Published Figure 3B legend (baseline.docx, Figure 3 caption):
  "Compressibility predicts strain-selection success (1 - top-1 regret) on the same
   sweep; Spearman rho = 0.71 [0.37, 0.75] across three trajectories, computed on the
   absolute test-R2det (audited cluster-robust permutation p = 3.3 x 10-4,
   45 (d,k,sigma) clusters)."

Two candidate estimands exist in the round-02 sweep outputs:
  (E1) ABSOLUTE:  rho( r2_law , 1 - law_top1_regret )          <- what the legend says is plotted
  (E2) LAMBDA:    rho( Lambda , 1 - law_top1_regret )          <- round-02 `primary_estimand`
       Lambda = clip( r2_law / max(r2_bb, 1e-3), 0, 1 )

The cluster-robust inference functions are copied VERBATIM from
research-loop/.../round-02/runs/round-02-t3/work/analysis.py (lines 428-476) so that
the recomputation uses the identical procedure the published p-value came from.

Run:
  /usr/bin/python3 <this file>
"""
from __future__ import annotations
import os
import json

import numpy as np
import pandas as pd
from scipy import stats

# Paths resolve from this file's location, so the script runs from any checkout.
_HERE = os.path.dirname(os.path.abspath(__file__))
REVROOT = os.path.dirname(_HERE)          # revision/
REPO = os.path.dirname(REVROOT)           # repository root
PUBLISHED_SWEEP = os.path.join(REPO, "results", "sweep_grid.csv")
OUT = _HERE

# This script re-analyses the three pre-submission sweep runs (round-02 t1/t2/t3) to
# establish the provenance of Figure 3B. Those raw run directories are working logs and
# are NOT part of this deposit; its outputs (taskD_estimands_by_trajectory.csv and
# taskD_fig3b_provenance.json) are, and are what the manuscript and the downstream
# headline table read. To re-run it, point CDL_RESEARCH_LOOP at a copy of
# research-loop/sr-compressible-design-laws/rounds/round-02/runs.
RL = os.environ.get("CDL_RESEARCH_LOOP", "")
if not RL or not os.path.isdir(RL):
    raise SystemExit(
        "task_d_fig3b_provenance.py needs the pre-submission round-02 run directories, "
        "which are not part of this deposit. Set CDL_RESEARCH_LOOP to a copy of them, or "
        "use the committed outputs in this directory."
    )

N_PERM = 200_000      # 100x the published 3,000 -> resolution 5.0e-6
N_BOOT = 10_000
SEED_PERM = 1         # same seed the published run used
SEED_BOOT = 0         # same seed the published run used


# --- VERBATIM from round-02-t3/work/analysis.py -----------------------------------
def cluster_bootstrap_ci(lam, sel, clusters, n_boot=3000, seed=0):
    lam = np.asarray(lam, float)
    sel = np.asarray(sel, float)
    clusters = np.asarray(clusters)
    uniq = np.unique(clusters)
    idx_by_cluster = {c: np.where(clusters == c)[0] for c in uniq}
    rng = np.random.RandomState(seed)
    boots = []
    for _ in range(n_boot):
        drawn = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([idx_by_cluster[c] for c in drawn])
        rr = stats.spearmanr(lam[idx], sel[idx]).correlation
        if np.isfinite(rr):
            boots.append(rr)
    boots = np.asarray(boots)
    return float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5)), boots


def cluster_permutation_p(lam, sel, clusters, rho_obs, n_perm=3000, seed=1):
    lam = np.asarray(lam, float)
    sel = np.asarray(sel, float)
    clusters = np.asarray(clusters)
    uniq = np.unique(clusters)
    idx_by_cluster = [np.where(clusters == c)[0] for c in uniq]
    rng = np.random.RandomState(seed)
    count = 0
    for _ in range(n_perm):
        perm_order = rng.permutation(len(uniq))
        sel_perm = np.empty_like(sel)
        for src, dst in zip(perm_order, range(len(uniq))):
            src_idx = idx_by_cluster[src]
            dst_idx = idx_by_cluster[dst]
            vals = sel[src_idx]
            if len(vals) < len(dst_idx):
                reps = int(np.ceil(len(dst_idx) / len(vals)))
                vals = np.tile(vals, reps)
            sel_perm[dst_idx] = vals[:len(dst_idx)]
        rr = stats.spearmanr(lam, sel_perm).correlation
        if np.isfinite(rr) and abs(rr) >= abs(rho_obs):
            count += 1
    return float((count + 1) / (n_perm + 1)), count
# ----------------------------------------------------------------------------------


def fast_cluster_perm(x, sel, clusters, rho_obs, n_perm, seed):
    """Vectorised equivalent of cluster_permutation_p for equal-size clusters.

    All 45 (d,k,sigma) clusters hold exactly 9 cells, so the tiling branch above is
    never taken and the permutation reduces to permuting whole blocks of `sel`.
    Spearman on permuted data == Pearson on rank(x) vs the permuted blocks of rank(sel)
    because block permutation is a bijection on the multiset of sel values.
    """
    x = np.asarray(x, float)
    sel = np.asarray(sel, float)
    clusters = np.asarray(clusters)
    uniq = np.unique(clusters)
    idx_by_cluster = [np.where(clusters == c)[0] for c in uniq]
    sizes = {len(i) for i in idx_by_cluster}
    assert len(sizes) == 1, "unequal cluster sizes: use the verbatim loop"
    m = len(uniq)
    k = sizes.pop()
    rx = stats.rankdata(x)
    rs = stats.rankdata(sel)
    # arrange ranks into (cluster, within) blocks, in the same index order as above
    order = np.concatenate(idx_by_cluster)
    rx_b = rx[order]
    rs_b = rs[order].reshape(m, k)
    rx_c = rx_b - rx_b.mean()
    denom_x = np.sqrt((rx_c ** 2).sum())
    denom_s = np.sqrt(((rs - rs.mean()) ** 2).sum())
    rng = np.random.RandomState(seed)
    count = 0
    CH = 2000
    done = 0
    while done < n_perm:
        b = min(CH, n_perm - done)
        perms = np.argsort(rng.random_sample((b, m)), axis=1)
        sp = rs_b[perms].reshape(b, m * k)          # (b, n) permuted sel ranks
        sp = sp - sp.mean(axis=1, keepdims=True)
        rr = (sp @ rx_c) / (denom_x * denom_s)
        count += int(np.sum(np.abs(rr) >= abs(rho_obs)))
        done += b
    return float((count + 1) / (n_perm + 1)), count


def main():
    res = {}

    # ---- 1. Which estimand does p = 3.3e-4 belong to? ----
    # Read the three round-02 trajectory grids and compute BOTH estimands on each.
    traj_files = [
        ("t1", os.path.join(RL, "round-02-t1/work/results/sweep_cells.csv"),
         "law_r2_Lstar", "lambda"),
        ("t2", os.path.join(RL, "round-02-t2/work/results/sweep_results.csv"),
         "law_test_r2", "Lambda"),
        ("t3", os.path.join(RL, "round-02-t3/work/results/sweep_grid.csv"),
         "r2_law", "Lambda"),
    ]
    per_traj = []
    for t, f, rcol, lcol in traj_files:
        d = pd.read_csv(f)
        sel = 1.0 - d["law_top1_regret"].to_numpy()
        clus = d["cluster"].values if "cluster" in d.columns else (
            "d" + d.d.astype(str) + "_k" + d.k.astype(str) + "_s" + d.sigma.astype(str)
        ).values
        per_traj.append(dict(
            traj=t, n_cells=len(d), n_clusters=int(pd.Series(clus).nunique()),
            rho_absolute=float(stats.spearmanr(d[rcol], sel).correlation),
            rho_lambda=float(stats.spearmanr(d[lcol], sel).correlation),
        ))
    per_traj = pd.DataFrame(per_traj)
    per_traj.to_csv(os.path.join(OUT, "taskD_estimands_by_trajectory.csv"), index=False)
    print(per_traj.to_string(index=False))

    res["published_legend"] = {
        "rho": "0.71 [0.37, 0.75] across three trajectories, 'computed on the absolute test-R2det'",
        "p": "3.3e-4, 'audited cluster-robust permutation', 45 (d,k,sigma) clusters",
    }
    res["rho_provenance"] = {
        "absolute_estimand_by_traj": dict(zip(per_traj.traj, per_traj.rho_absolute)),
        "median_min_max_absolute": [float(per_traj.rho_absolute.median()),
                                    float(per_traj.rho_absolute.min()),
                                    float(per_traj.rho_absolute.max())],
        "lambda_estimand_by_traj": dict(zip(per_traj.traj, per_traj.rho_lambda)),
        "median_min_max_lambda": [float(per_traj.rho_lambda.median()),
                                  float(per_traj.rho_lambda.min()),
                                  float(per_traj.rho_lambda.max())],
    }

    # What the published round-02 summary.json files actually recorded
    pub = {}
    for t in ["t1", "t2", "t3"]:
        with open(os.path.join(RL, "round-02-%s/work/results/summary.json" % t)) as f:
            s = json.load(f)
        pub[t] = {k: s[k] for k in ("rho", "ci_lower", "ci_upper", "p_value") if k in s}
        if "p_value_cell" in s:
            pub[t]["p_value_cell"] = s["p_value_cell"]
    res["round02_published_summaries"] = pub

    # ---- 2. Recompute for the estimand ACTUALLY PLOTTED, on the published grid ----
    sw = pd.read_csv(PUBLISHED_SWEEP)
    sel = 1.0 - sw["law_top1_regret"].to_numpy()
    clus = sw["cluster"].values
    out = {}
    for name, col in [("absolute_r2_law", "r2_law"), ("lambda_ratio", "Lambda")]:
        x = sw[col].to_numpy()
        rho = float(stats.spearmanr(x, sel).correlation)
        # reproduce the published settings first (n_perm = 3000, seed 1)
        p3000, c3000 = cluster_permutation_p(x, sel, clus, rho, n_perm=3000, seed=SEED_PERM)
        # then at 200,000 permutations for real resolution
        pbig, cbig = fast_cluster_perm(x, sel, clus, rho, N_PERM, SEED_PERM)
        lo, hi, _ = cluster_bootstrap_ci(x, sel, clus, n_boot=N_BOOT, seed=SEED_BOOT)
        # cell-level (naive, pseudoreplicated) permutation for contrast
        rng = np.random.RandomState(7)
        rx = stats.rankdata(x)
        rs = stats.rankdata(sel)
        rxc = rx - rx.mean()
        dx = np.sqrt((rxc ** 2).sum())
        ds = np.sqrt(((rs - rs.mean()) ** 2).sum())
        cnt = 0
        NP = 200_000
        done = 0
        while done < NP:
            b = min(2000, NP - done)
            sp = np.array([rng.permutation(rs) for _ in range(b)])
            sp = sp - sp.mean(axis=1, keepdims=True)
            rr = (sp @ rxc) / (dx * ds)
            cnt += int(np.sum(np.abs(rr) >= abs(rho)))
            done += b
        p_cell = float((cnt + 1) / (NP + 1))
        out[name] = dict(
            rho=rho, n_cells=int(len(sw)), n_clusters=int(pd.Series(clus).nunique()),
            cluster_perm_p_nperm3000_published_settings=p3000,
            cluster_perm_exceedances_nperm3000=c3000,
            cluster_perm_p_nperm200000=pbig,
            cluster_perm_exceedances_nperm200000=cbig,
            cluster_boot_ci95=[lo, hi],
            cell_perm_p_nperm200000=p_cell,
            cell_perm_exceedances=cnt,
            analytic_spearman_p=float(stats.spearmanr(x, sel).pvalue),
        )
        print(name, json.dumps(out[name], indent=2))
    res["recomputed_on_published_grid"] = out

    json.dump(res, open(os.path.join(OUT, "taskD_fig3b_provenance.json"), "w"), indent=2)
    print("\nwrote taskD_fig3b_provenance.json")


if __name__ == "__main__":
    main()
