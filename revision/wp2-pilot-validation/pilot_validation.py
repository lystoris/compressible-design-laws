#!/usr/bin/env python3
"""
WP-2 : PROSPECTIVE PILOT VALIDATION of the effective-dimensionality diagnostic
=============================================================================

Referee 1 : "The relevant test would be to estimate effective dimensionality from a small
             pilot subset and then ask whether it predicts the compressibility of a much
             larger, independently held-out dataset."
Editor     : "The proposed prospective diagnostic must be validated using pilot-sized
             subsets and independently held-out designs."

This script implements exactly that test.  For every landscape and every pilot size it

  1. splits the landscape's designs into a PILOT set (n_pilot designs) and a HELD-OUT set
     (all remaining designs).  The two are disjoint by construction and the code asserts it;
  2. estimates effective dimensionality from the PILOT DESIGNS ONLY   -> `eff_d_pilot`
     (cdl.effective_dim.effective_d, the published RF participation-ratio estimator);
  3. measures compressibility on the HELD-OUT DESIGNS ONLY            -> `r2_holdout`
     (cdl.compressibility.run_anchor, the published bounded-complexity SR anchor, whose
     nested 5-fold CV therefore runs *within* the held-out designs);
  4. repeats over N_REPS independent random splits.

Nothing is tuned to the outcome.  The protocol below was fixed and written down before any
prospective number was inspected; see findings.md "Protocol (pre-specified)".

--------------------------------------------------------------------------------------
LEAKAGE GUARANTEE  (see also findings.md)
--------------------------------------------------------------------------------------
G1  `pilot_idx` and `hold_idx` are the two halves of one permutation of range(N_avail);
    the code asserts  (a) empty intersection, (b) union == all indices, (c) exact sizes.
G2  `run_anchor` is called as `run_anchor(X[hold_idx], y[hold_idx], ...)`.  No array, index
    or statistic derived from the pilot rows is passed to it or is reachable from it.
G3  Feature screening (`cdl.compressibility.screen`, top-k by |Spearman|) and the greedy SR
    fit both happen *inside* `run_anchor`, on the training folds of the held-out matrix.
    They therefore never see pilot rows either.
G4  The design-matrix construction (`cdl.encoding.load` / `run_proteingym.load_assay`) is a
    function of the DESIGN columns only -- the phenotype never enters column construction --
    so sharing one encoded matrix between the two halves cannot move phenotype information
    across the split.  Only row *slices* of that matrix are handed out.
G5  Zero-variance columns are re-dropped INDEPENDENTLY inside each half, so the pilot's
    column-pruning decision cannot alter the held-out design matrix.
G6  `allow_nonlinear` (the SR term library) is fixed once per landscape from the full capped
    matrix, i.e. it does not depend on the split, so it cannot encode split-specific
    information.
G7  Negative control: for replicate 0 of the smallest pilot size we additionally refit the
    held-out SR anchor on a permuted phenotype (`r2_holdout_yperm`); it indexes how much
    apparent R2 the search itself manufactures.

--------------------------------------------------------------------------------------
Run
--------------------------------------------------------------------------------------
    cd <analysis-base>
    PYTHONPATH=src /usr/bin/python3 <this>/pilot_validation.py --mode smoke
    PYTHONPATH=src /usr/bin/python3 <this>/pilot_validation.py --mode full --workers 3

Outputs (written to the directory holding this script):
    pilot_raw.csv      one row per (landscape, pilot size, replicate)
    pilot_summary.csv  one row per (landscape, pilot size)
    figure_data.csv    tidy, long, ready for plotting
    excluded.csv       landscapes excluded by the size rule, with the reason
    stats.json         all headline statistics with bootstrap CIs
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
import warnings
from multiprocessing import Pool

# Keep parallelism modest and under OUR control: cap every numeric/joblib thread pool to one
# thread, so the only parallelism is the --workers process pool.  `cdl.effective_dim` asks
# sklearn for n_jobs=-1, which joblib resolves through LOKY_MAX_CPU_COUNT; without this the
# worker pool would oversubscribe a machine that is already running other jobs.
for _v in ("LOKY_MAX_CPU_COUNT", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np                                   # noqa: E402
import pandas as pd                                  # noqa: E402
from scipy import stats                              # noqa: E402

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------------------
# Paths.  This script lives in .../new-work/wp2-pilot-validation and must be run from
# .../new-work/analysis-base (so that `data/` and `PYTHONPATH=src` resolve).
# ---------------------------------------------------------------------------------------
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(OUT_DIR, "..", "analysis-base"))
sys.path.insert(0, os.path.join(BASE, "src"))
sys.path.insert(0, os.path.join(BASE, "scripts"))

from cdl.compressibility import run_anchor           # noqa: E402
from cdl.effective_dim import effective_d            # noqa: E402
from cdl.encoding import load                        # noqa: E402
from cdl.stats import partial_spearman               # noqa: E402
from run_proteingym import load_assay                # noqa: E402

CLEANED = os.path.join(BASE, "data", "cleaned")
PGYM = os.path.join(BASE, "data", "proteingym")
RESULTS_RO = os.path.join(BASE, "results")           # READ-ONLY reference results
SHARD_DIR = os.path.join(OUT_DIR, os.environ.get("WP2_SHARDS", "shards"))  # checkpoints
CALIB_DIR = os.path.join(OUT_DIR, "shards_calib")     # calibration-only checkpoints
os.makedirs(SHARD_DIR, exist_ok=True)
os.makedirs(CALIB_DIR, exist_ok=True)

# =========================================================================================
# PROTOCOL CONSTANTS -- fixed before any outcome was inspected.  Do not retune.
# =========================================================================================
MASTER_SEED = 20261217          # date-derived, arbitrary, fixed once
REF_SEED = 3                    # subsample / RF seed for the full-data reference (= published t3)
MAX_N = int(os.environ.get("WP2_MAX_N", 800))
                                # Uniform subsample cap, panel and ProteinGym alike.  The
                                # published pipelines use TWO caps -- 2,000 for the curated panel
                                # (run_panel.py) and 1,500 for ProteinGym (run_proteingym.py).
                                # [Comment corrected 2026-12-17: an earlier version of this note
                                # said "the manuscript Methods cap is 1,500", which was true only
                                # of ProteinGym.  Code unchanged; MAX_N was 800 for every run.]
                                # 800 is used for the main grid purely for compute
                                # (the SR anchor's cost is linear in the held-out row count, and
                                # this machine is heavily contended).  At 800 the held-out sets
                                # are 600-750 designs, i.e. still 3-15x the pilot, satisfying
                                # R1's "much larger, independently held-out dataset".  The cap
                                # is a *shared* constant: the full-data reference eff_d and
                                # r2_law for a landscape are computed on exactly the same capped
                                # rows the splits are drawn from, so retrospective and
                                # prospective numbers stay directly comparable.  Set
                                # WP2_MAX_N=1500 to reproduce at the manuscript cap;
                                # shards_maxn1500/ holds a partial 1,500-cap run kept as a
                                # cap-sensitivity check.
N_REPS = 20                     # replicate random splits per (landscape, pilot size)
PILOT_SIZES = (50, 100, 200)    # absolute pilot sizes
PILOT_FRACTION = 0.10           # fraction-based variant: 10% of the available designs
FRACTION_FLOOR = 20             # ... but never fewer than 20 designs
MIN_HOLDOUT = 150               # a (landscape, pilot size) cell is run only if
                                # N_avail - n_pilot >= MIN_HOLDOUT.  150 designs = 5 CV folds
                                # of 30 test designs, the floor below which test-R2det is not
                                # interpretable.
MIN_N_AVAIL = 50 + MIN_HOLDOUT  # 200: a landscape enters the study only if it can support the
                                # smallest absolute pilot plus a meaningful held-out set.
TOPK = 40                       # screening width, as in run_panel.py / run_proteingym.py
N_PGYM = 18                     # ProteinGym assays, systematically sampled across the
                                # full-data eff_d range (breadth, not count -- see findings.md).
                                # 18 of 69 keeps the eff_d span (2.1 to 106) while fitting the
                                # compute budget on a shared machine.
SR_FAST = True                  # `fast` only reaches cdl.blackbox.tune_svr; r2_law (the SR
                                # compressibility this study is about) is bit-identical with
                                # fast=True and fast=False -- verified, see findings.md.
                                # It makes the black-box arm ~40x cheaper; r2_bb_holdout is
                                # therefore reported as a coarse side-quantity only.

# Pre-specified decision rule for the "minimum usable pilot size" (fixed before results):
RULE_RHO_CEIL = -0.40           # 95% of single-shot pilots must achieve rho <= -0.40 ...
RULE_CALIB_RHO = 0.80           # ... and pilot-vs-full eff_d rank agreement must exceed 0.80.


# =========================================================================================
# Landscape inventory
# =========================================================================================
def panel_landscapes() -> list[dict]:
    man = pd.read_csv(os.path.join(CLEANED, "manifest.csv"))
    man = man[man.status.isin(["clean", "needs-review"])]
    out = []
    for _, r in man.iterrows():
        p = os.path.join(CLEANED, f"{r['id']}.csv")
        if not os.path.exists(p):
            continue
        out.append(dict(landscape=r["id"], source="panel", group=r["group"],
                        enc=r["encoding"], path=p))
    return out


def pgym_landscapes(n: int = N_PGYM) -> list[dict]:
    """Systematic sample across the published full-data eff_d range.

    Selection uses results/proteingym_t3.csv (pre-existing retrospective output).  It is a
    sample stratified on the PREDICTOR, which widens the predictor's spread relative to a
    random sample of assays.  That is why every prospective statistic in this study is
    compared against the retrospective statistic recomputed on *exactly the same*
    landscapes -- a within-sample comparison that selection cannot bias.
    """
    ref = pd.read_csv(os.path.join(RESULTS_RO, "proteingym_t3.csv")).sort_values("eff_d")
    ref = ref.reset_index(drop=True)
    idx = np.unique(np.round(np.linspace(0, len(ref) - 1, n)).astype(int))
    out = []
    for i in idx:
        did = ref.loc[i, "id"]
        if not os.path.exists(os.path.join(PGYM, "DMS_ProteinGym_substitutions", did + ".csv")):
            continue
        out.append(dict(landscape=did, source="proteingym", group="proteingym",
                        enc="mutation_list", path=None))
    return out


SMOKE_IDS = ["poelwijk", "tryptophan", "avgfp",
             "RL20_AQUAE_Tsuboyama_2023_1GYZ", "A4_HUMAN_Seuma_2022"]


# =========================================================================================
# Loading helpers
# =========================================================================================
def load_landscape(spec: dict):
    """Return (X, y, feat, groups, nom_d, n_total) for the capped dataset, or None."""
    if spec["source"] == "panel":
        n_total = sum(1 for _ in open(spec["path"])) - 1
        X, y, feat, groups, nomd = load(spec["path"], spec["enc"], max_n=MAX_N, seed=REF_SEED)
    else:
        n_total = sum(1 for _ in open(
            os.path.join(PGYM, "DMS_ProteinGym_substitutions", spec["landscape"] + ".csv"))) - 1
        L = load_assay(spec["landscape"], PGYM, MAX_N, REF_SEED)
        if L is None:
            return None
        X, y, feat, groups, nomd = L
    return X, y, list(feat), list(groups), int(nomd), int(n_total)


def subset_columns(X, feat, groups, rows):
    """Apply the published zero-variance rule INDEPENDENTLY within a row subset (guard G5)."""
    Xs = X[rows]
    keep = [j for j in range(Xs.shape[1]) if np.std(Xs[:, j]) > 1e-12]
    return (Xs[:, keep],
            [feat[j] for j in keep],
            [groups[j] for j in keep])


def pilot_sizes_for(n_avail: int) -> list[tuple[str, int]]:
    conds = []
    for n_p in PILOT_SIZES:
        if n_avail - n_p >= MIN_HOLDOUT:
            conds.append((f"p{n_p}", n_p))
    n_f = max(FRACTION_FLOOR, int(round(PILOT_FRACTION * n_avail)))
    if n_avail - n_f >= MIN_HOLDOUT:
        conds.append(("frac10", n_f))
    return conds


def split_seed(landscape: str, cond: str, rep: int) -> int:
    """Deterministic and reproducible across runs, processes and iteration order.

    Python's built-in hash() is salted per process, so it is NOT used here; SHA-256 of a
    plain-text key is, which makes every split re-derivable from (MASTER_SEED, landscape,
    condition, replicate) alone.
    """
    key = f"{MASTER_SEED}|{landscape}|{cond}|{rep}"
    return int(hashlib.sha256(key.encode()).hexdigest()[:8], 16)


# =========================================================================================
# One landscape = one worker task
# =========================================================================================
def run_landscape(spec: dict) -> pd.DataFrame:
    """Run every (condition, replicate) for one landscape.

    Replicate-MAJOR ordering, with the shard flushed to disk after each replicate.  That way
    an interrupted run still leaves every landscape with a comparable number of completed
    replicates, so a partial result is a balanced sample rather than a completion-biased one.
    Re-running resumes from the shard.
    """
    # macOS starts worker processes with "spawn", which re-imports this module, so a global
    # set in main() does NOT reach the worker.  The replicate range travels in the spec.
    rep_lo = int(spec.get("rep_lo", 0))
    rep_hi = int(spec.get("rep_hi", spec.get("n_reps", N_REPS)))
    n_reps = rep_hi
    t_start = time.time()
    shard = os.path.join(SHARD_DIR, f"{spec['landscape']}.csv")
    done = pd.DataFrame()
    if os.path.exists(shard):
        try:
            done = pd.read_csv(shard)
        except Exception:
            done = pd.DataFrame()
    have = set(zip(done["cond"], done["replicate"])) if len(done) else set()

    L = load_landscape(spec)
    if L is None:
        return pd.DataFrame()
    X, y, feat, groups, nom_d_full, n_total = L
    n_avail = len(y)

    # SR term library fixed once per landscape, from the full capped matrix (guard G6).
    if spec["source"] == "panel":
        frac_binary = float(np.mean([(np.unique(X[:, j]).size <= 2) for j in range(X.shape[1])]))
        allow_nl = bool(frac_binary < 0.5)
    else:
        allow_nl = False                      # one-hot: 1/x and x/x' are degenerate

    # ---- full-data reference (the retrospective quantities, same capped rows) -----------
    if len(done):
        eff_d_full = float(done.eff_d_full.iloc[0])
        r2_law_full = float(done.r2_law_full.iloc[0])
        r2_bb_full = float(done.r2_bb_full.iloc[0])
    else:
        eff_d_full = effective_d(X, y, groups, seed=REF_SEED)
        r2_law_full, r2_bb_full = run_anchor(X, y, feat, allow_nonlinear=allow_nl,
                                             topk=TOPK, fast=SR_FAST)

    conds = pilot_sizes_for(n_avail)
    rows = []
    for rep in range(rep_lo, rep_hi):
        for cond, n_p in conds:
            if (cond, rep) in have:
                continue
            t0 = time.time()
            sd = split_seed(spec["landscape"], cond, rep)
            rng = np.random.default_rng(sd)
            perm = rng.permutation(n_avail)
            pilot_idx = np.sort(perm[:n_p])
            hold_idx = np.sort(perm[n_p:])

            # ---------------- leakage guard G1 -------------------------------------------
            assert len(pilot_idx) == n_p
            assert len(hold_idx) == n_avail - n_p
            assert len(np.intersect1d(pilot_idx, hold_idx)) == 0
            assert len(np.union1d(pilot_idx, hold_idx)) == n_avail

            # ---------------- pilot-only effective dimensionality ------------------------
            Xp, featp, groupsp = subset_columns(X, feat, groups, pilot_idx)
            if Xp.shape[1] < 2:
                continue
            eff_d_pilot = effective_d(Xp, y[pilot_idx], groupsp, seed=sd % (2 ** 31))
            nom_d_pilot = len(set(groupsp))

            # ---------------- held-out-only compressibility (guards G2, G3) --------------
            Xh, feath, groupsh = subset_columns(X, feat, groups, hold_idx)
            yh = y[hold_idx]
            r2_holdout, r2_bb_holdout = run_anchor(Xh, yh, feath,
                                                   allow_nonlinear=allow_nl,
                                                   topk=TOPK, fast=SR_FAST)
            # Held-out eff_d: a diagnostic that the held-out half is representative of the
            # whole landscape.  It plays no part in the prospective test, and on wide one-hot
            # matrices one RF over ~1,450 designs costs more than the SR anchor itself, so it
            # is computed for replicate 0 only.
            eff_d_hold = (effective_d(Xh, yh, groupsh, seed=REF_SEED)
                          if rep == 0 else np.nan)

            # ---------------- negative control (guard G7) --------------------------------
            r2_yperm = np.nan
            if rep == 0 and cond == f"p{PILOT_SIZES[0]}":
                yperm = np.random.default_rng(sd + 1).permutation(yh)
                r2_yperm = run_anchor(Xh, yperm, feath, allow_nonlinear=allow_nl,
                                      topk=TOPK, fast=SR_FAST)[0]

            rows.append(dict(
                landscape=spec["landscape"], source=spec["source"], group=spec["group"],
                encoding=spec["enc"], allow_nonlinear=allow_nl,
                N_total=n_total, N_avail=n_avail,
                nom_d_full=nom_d_full, eff_d_full=round(eff_d_full, 4),
                r2_law_full=round(r2_law_full, 5), r2_bb_full=round(r2_bb_full, 5),
                cond=cond, n_pilot=n_p, n_holdout=len(hold_idx),
                replicate=rep, split_seed=sd,
                nom_d_pilot=nom_d_pilot, ncols_pilot=Xp.shape[1],
                eff_d_pilot=round(eff_d_pilot, 4),
                eff_d_hold=(round(eff_d_hold, 4) if np.isfinite(eff_d_hold) else np.nan),
                r2_holdout=round(r2_holdout, 5),
                r2_bb_holdout=round(r2_bb_holdout, 5),
                r2_holdout_yperm=(round(r2_yperm, 5) if np.isfinite(r2_yperm) else np.nan),
                split_runtime_s=round(time.time() - t0, 2),
            ))
        # checkpoint after every replicate (all of its conditions)
        if rows:
            pd.concat([done, pd.DataFrame(rows)], ignore_index=True).to_csv(shard, index=False)
        print(f"[{spec['landscape'][:28]:28s}] rep {rep + 1}/{n_reps} "
              f"({time.time() - t_start:.0f}s elapsed)", flush=True)

    out = pd.concat([done, pd.DataFrame(rows)], ignore_index=True) if rows else done
    print(f"[done] {spec['landscape']:34s} N={n_avail:5d} nom_d={nom_d_full:4d} "
          f"eff_d_full={eff_d_full:7.2f} r2_full={r2_law_full:+.3f} "
          f"rows={len(out):3d} ({time.time()-t_start:.0f}s)", flush=True)
    return out


def run_landscape_calib(spec: dict) -> pd.DataFrame:
    """CALIBRATION ONLY (question (a)): `eff_d_pilot` versus `eff_d_full`.

    Question (a) needs only the pilot-side random forest, which costs 1-3 s, whereas a full
    split is dominated by the held-out SR anchor at 20-140 s.  Running calibration on its own
    therefore reaches the specified 20 replicates roughly 20x more cheaply than the full grid.

    The splits are drawn with EXACTLY the same `split_seed(landscape, cond, rep)` keys as the
    full grid, so every `eff_d_pilot` here is identical to the one the full grid computes (or
    would compute) for the same key: the full grid's rows are a strict subset of these, and the
    two tables are mutually consistent rather than two independent samples.
    """
    rep_lo = int(spec.get("rep_lo", 0))
    rep_hi = int(spec.get("rep_hi", spec.get("n_reps", N_REPS)))
    t_start = time.time()
    shard = os.path.join(CALIB_DIR, f"{spec['landscape']}.csv")
    done = pd.DataFrame()
    if os.path.exists(shard):
        try:
            done = pd.read_csv(shard)
        except Exception:
            done = pd.DataFrame()
    have = set(zip(done["cond"], done["replicate"])) if len(done) else set()

    L = load_landscape(spec)
    if L is None:
        return pd.DataFrame()
    X, y, feat, groups, nom_d_full, n_total = L
    n_avail = len(y)
    eff_d_full = (float(done.eff_d_full.iloc[0]) if len(done)
                  else effective_d(X, y, groups, seed=REF_SEED))

    rows = []
    for rep in range(rep_lo, rep_hi):
        for cond, n_p in pilot_sizes_for(n_avail):
            if (cond, rep) in have:
                continue
            t0 = time.time()
            sd = split_seed(spec["landscape"], cond, rep)
            perm = np.random.default_rng(sd).permutation(n_avail)
            pilot_idx = np.sort(perm[:n_p])
            hold_idx = np.sort(perm[n_p:])
            assert len(np.intersect1d(pilot_idx, hold_idx)) == 0        # guard G1
            Xp, featp, groupsp = subset_columns(X, feat, groups, pilot_idx)
            if Xp.shape[1] < 2:
                continue
            rows.append(dict(
                landscape=spec["landscape"], source=spec["source"], group=spec["group"],
                encoding=spec["enc"], N_total=n_total, N_avail=n_avail,
                nom_d_full=nom_d_full, eff_d_full=round(eff_d_full, 4),
                cond=cond, n_pilot=n_p, n_holdout=len(hold_idx), replicate=rep, split_seed=sd,
                nom_d_pilot=len(set(groupsp)), ncols_pilot=Xp.shape[1],
                eff_d_pilot=round(effective_d(Xp, y[pilot_idx], groupsp,
                                              seed=sd % (2 ** 31)), 4),
                split_runtime_s=round(time.time() - t0, 2)))
        if rows:
            pd.concat([done, pd.DataFrame(rows)], ignore_index=True).to_csv(shard, index=False)
    out = pd.concat([done, pd.DataFrame(rows)], ignore_index=True) if rows else done
    print(f"[calib] {spec['landscape']:34s} eff_d_full={eff_d_full:7.2f} "
          f"rows={len(out):3d} ({time.time()-t_start:.0f}s)", flush=True)
    return out


# =========================================================================================
# Statistics
# =========================================================================================
def _rho(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 4:
        return np.nan
    return float(stats.spearmanr(a[m], b[m]).correlation)


def boot_rho_ci(a, b, n_boot=2000, seed=11, partial_on=None):
    """Cluster (landscape-level) percentile bootstrap CI for Spearman / partial Spearman."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    k = len(a)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        ix = rng.integers(0, k, k)
        if partial_on is None:
            v = _rho(a[ix], b[ix])
        else:
            c = np.asarray(partial_on, float)[ix]
            try:
                v = partial_spearman(a[ix], b[ix], c)
            except Exception:
                v = np.nan
        if np.isfinite(v):
            vals.append(v)
    if len(vals) < 50:
        return (np.nan, np.nan)
    return (float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5)))


def analyse(raw: pd.DataFrame, calib_raw: pd.DataFrame = None) -> dict:
    """`raw` drives question (b) (it carries `r2_holdout`).

    `calib_raw`, when given, drives question (a): the calibration-only grid reaches the full
    replicate count far more cheaply, and because it uses the identical `split_seed` keys its
    `eff_d_pilot` values agree exactly with `raw`'s on the keys they share.  `raw` is used for
    (a) as well when no calibration grid is supplied.
    """
    out = {}
    cal_src = raw if calib_raw is None or not len(calib_raw) else calib_raw
    # Restrict the calibration grid to the landscapes the prospective grid actually covers, so
    # the two halves of the report describe the same set of landscapes.
    if cal_src is not raw:
        cal_src = cal_src[cal_src.landscape.isin(set(raw.landscape))].copy()
        if "eff_d_hold" not in cal_src.columns:
            cal_src["eff_d_hold"] = np.nan

    # ---- one row per landscape: the retrospective (full-data) reference -----------------
    land = (raw.groupby("landscape")
               .agg(source=("source", "first"), group=("group", "first"),
                    encoding=("encoding", "first"),
                    N_avail=("N_avail", "first"), nom_d_full=("nom_d_full", "first"),
                    eff_d_full=("eff_d_full", "first"), r2_law_full=("r2_law_full", "first"))
               .reset_index())

    retro = dict(
        n_landscapes=int(len(land)),
        rho=_rho(land.eff_d_full, land.r2_law_full),
        partial_rho=float(partial_spearman(land.r2_law_full.values, land.eff_d_full.values,
                                           land.nom_d_full.values.astype(float))),
    )
    retro["rho_ci"] = boot_rho_ci(land.eff_d_full.values, land.r2_law_full.values)
    retro["partial_rho_ci"] = boot_rho_ci(land.r2_law_full.values, land.eff_d_full.values,
                                          partial_on=land.nom_d_full.values.astype(float))
    out["retrospective_same_landscapes"] = retro

    # ---- (a) CALIBRATION ----------------------------------------------------------------
    calib = {}
    for cond, g in cal_src.groupby("cond"):
        per_land = g.groupby("landscape").agg(
            eff_d_full=("eff_d_full", "first"),
            eff_d_pilot_mean=("eff_d_pilot", "mean"),
            eff_d_pilot_sd=("eff_d_pilot", "std"),
            eff_d_hold_mean=("eff_d_hold", "mean"),
            nom_d_full=("nom_d_full", "first"),
            n_pilot=("n_pilot", "mean")).reset_index()
        bias = per_land.eff_d_pilot_mean - per_land.eff_d_full
        rel = bias / per_land.eff_d_full
        # log-log calibration  log d_full = a + b log d_pilot, leave-one-landscape-out
        lp = np.log(per_land.eff_d_pilot_mean.values)
        lf = np.log(per_land.eff_d_full.values)
        loo_err = []
        for i in range(len(lp)):
            m = np.ones(len(lp), bool); m[i] = False
            A = np.column_stack([np.ones(m.sum()), lp[m]])
            coef = np.linalg.lstsq(A, lf[m], rcond=None)[0]
            loo_err.append(np.exp(coef[0] + coef[1] * lp[i]) / np.exp(lf[i]))
        A = np.column_stack([np.ones(len(lp)), lp])
        coef = np.linalg.lstsq(A, lf, rcond=None)[0]
        calib[cond] = dict(
            n_pilot_median=float(per_land.n_pilot.median()),
            n_landscapes=int(len(per_land)),
            n_replicates=int(g.groupby("landscape").replicate.nunique().min()),
            source_grid=("calibration-only grid" if cal_src is not raw else "prospective grid"),
            rank_rho_pilot_vs_full=_rho(per_land.eff_d_pilot_mean, per_land.eff_d_full),
            rank_rho_ci=boot_rho_ci(per_land.eff_d_pilot_mean.values, per_land.eff_d_full.values),
            median_bias=float(np.median(bias)),
            mean_bias=float(np.mean(bias)),
            median_rel_bias=float(np.median(rel)),
            iqr_rel_bias=[float(np.percentile(rel, 25)), float(np.percentile(rel, 75))],
            frac_overestimated=float(np.mean(bias > 0)),
            median_within_landscape_sd=float(np.nanmedian(per_land.eff_d_pilot_sd)),
            median_within_landscape_cv=float(np.nanmedian(
                per_land.eff_d_pilot_sd / per_land.eff_d_pilot_mean)),
            loglog_slope=float(coef[1]), loglog_intercept=float(coef[0]),
            loo_corrected_median_ratio=float(np.median(loo_err)),
            loo_corrected_ratio_iqr=[float(np.percentile(loo_err, 25)),
                                     float(np.percentile(loo_err, 75))],
            # bias as a function of where the landscape sits: low vs high eff_d
            rel_bias_low_effd=float(np.median(rel[per_land.eff_d_full <= per_land.eff_d_full.median()])),
            rel_bias_high_effd=float(np.median(rel[per_land.eff_d_full > per_land.eff_d_full.median()])),
            # Is the held-out half representative of the whole landscape?  This diagnostic
            # needs `eff_d_hold`, which only the prospective grid carries, so it is always
            # taken from `raw` whatever grid drives the rest of the calibration block.
            holdout_rank_rho_vs_full=_rho(
                *(lambda t: (t.eff_d_hold, t.eff_d_full))(
                    raw[raw.cond == cond].groupby("landscape").agg(
                        eff_d_hold=("eff_d_hold", "mean"),
                        eff_d_full=("eff_d_full", "first")).reset_index())),
        )
    out["calibration"] = calib

    # ---- (b) PROSPECTIVE CLAIM ------------------------------------------------------------
    prosp = {}
    for cond, g in raw.groupby("cond"):
        # (i) replicate-wise: what one single-shot pilot campaign would have yielded
        per_rep = []
        for rep, gr in g.groupby("replicate"):
            gr = gr.drop_duplicates("landscape")
            if len(gr) < 4:
                continue
            per_rep.append(dict(
                replicate=rep,
                rho=_rho(gr.eff_d_pilot, gr.r2_holdout),
                partial=float(partial_spearman(gr.r2_holdout.values, gr.eff_d_pilot.values,
                                               gr.nom_d_full.values.astype(float))),
            ))
        pr = pd.DataFrame(per_rep)
        # (ii) replicate-averaged: per-landscape medians, one pair per landscape
        per_land = g.groupby("landscape").agg(
            eff_d_pilot=("eff_d_pilot", "median"),
            r2_holdout=("r2_holdout", "median"),
            nom_d_full=("nom_d_full", "first"),
            eff_d_full=("eff_d_full", "first"),
            r2_law_full=("r2_law_full", "first"),
            N_avail=("N_avail", "first"),
            source=("source", "first")).reset_index()
        rho_pool = _rho(per_land.eff_d_pilot, per_land.r2_holdout)
        part_pool = float(partial_spearman(per_land.r2_holdout.values,
                                          per_land.eff_d_pilot.values,
                                          per_land.nom_d_full.values.astype(float)))
        d = dict(
            n_pilot_median=float(g.n_pilot.median()), n_landscapes=int(len(per_land)),
            n_replicates=int(pr.replicate.nunique()) if len(pr) else 0,
            rho_replicatewise_median=float(np.median(pr.rho)) if len(pr) else np.nan,
            rho_replicatewise_p2_5=float(np.percentile(pr.rho, 2.5)) if len(pr) else np.nan,
            rho_replicatewise_p97_5=float(np.percentile(pr.rho, 97.5)) if len(pr) else np.nan,
            partial_replicatewise_median=float(np.median(pr.partial)) if len(pr) else np.nan,
            partial_replicatewise_p2_5=float(np.percentile(pr.partial, 2.5)) if len(pr) else np.nan,
            partial_replicatewise_p97_5=float(np.percentile(pr.partial, 97.5)) if len(pr) else np.nan,
            rho_pooled=rho_pool,
            rho_pooled_ci=boot_rho_ci(per_land.eff_d_pilot.values, per_land.r2_holdout.values),
            partial_pooled=part_pool,
            partial_pooled_ci=boot_rho_ci(per_land.r2_holdout.values, per_land.eff_d_pilot.values,
                                          partial_on=per_land.nom_d_full.values.astype(float)),
            # decomposition: how much of the loss is the pilot estimator vs the held-out R2?
            rho_fullD_vs_holdoutR2=_rho(per_land.eff_d_full, per_land.r2_holdout),
            rho_pilotD_vs_fullR2=_rho(per_land.eff_d_pilot, per_land.r2_law_full),
            rho_holdoutR2_vs_fullR2=_rho(per_land.r2_holdout, per_land.r2_law_full),
        )
        # failure-mode strata
        strata = {}
        strata["proteingym"] = _rho(per_land[per_land.source == "proteingym"].eff_d_pilot,
                                    per_land[per_land.source == "proteingym"].r2_holdout)
        strata["panel"] = _rho(per_land[per_land.source == "panel"].eff_d_pilot,
                               per_land[per_land.source == "panel"].r2_holdout)
        med_eff = per_land.eff_d_full.median()
        lo = per_land[per_land.eff_d_full <= med_eff]
        hi = per_land[per_land.eff_d_full > med_eff]
        strata["low_effd_half"] = _rho(lo.eff_d_pilot, lo.r2_holdout)
        strata["high_effd_half"] = _rho(hi.eff_d_pilot, hi.r2_holdout)
        sm = per_land[per_land.N_avail < MAX_N]
        bg = per_land[per_land.N_avail >= MAX_N]
        strata["small_N_lt_cap"] = _rho(sm.eff_d_pilot, sm.r2_holdout)
        strata["N_at_cap"] = _rho(bg.eff_d_pilot, bg.r2_holdout)
        strata["n_small_N"] = int(len(sm))
        d["strata_rho"] = strata
        prosp[cond] = d
    out["prospective"] = prosp

    # ---- minimum usable pilot size (pre-specified rule) ------------------------------------
    rule = {}
    for cond in sorted(prosp, key=lambda c: prosp[c]["n_pilot_median"]):
        ok_rho = (prosp[cond]["rho_replicatewise_p97_5"] <= RULE_RHO_CEIL)
        ok_cal = (calib[cond]["rank_rho_pilot_vs_full"] > RULE_CALIB_RHO)
        rule[cond] = dict(n_pilot=prosp[cond]["n_pilot_median"],
                          rho_upper_2_5pct_tail=prosp[cond]["rho_replicatewise_p97_5"],
                          passes_rho_rule=bool(ok_rho),
                          calibration_rank_rho=calib[cond]["rank_rho_pilot_vs_full"],
                          passes_calibration_rule=bool(ok_cal),
                          passes=bool(ok_rho and ok_cal))
    # The rule is evaluated over the ABSOLUTE pilot sizes only; `frac10` is an N-adaptive
    # condition, not a fixed pilot size, so it is reported but cannot define the minimum.
    abs_conds = [f"p{n}" for n in PILOT_SIZES if f"p{n}" in rule]
    out["minimum_pilot_rule"] = dict(
        criterion=(f"smallest ABSOLUTE n_pilot with 97.5th-percentile replicate-wise rho "
                   f"<= {RULE_RHO_CEIL} AND pilot-vs-full eff_d rank rho > {RULE_CALIB_RHO}"),
        evaluation=rule,
        minimum_usable_n_pilot=next((rule[c]["n_pilot"] for c in
                                     sorted(abs_conds, key=lambda c: rule[c]["n_pilot"])
                                     if rule[c]["passes"]), None))

    # ---- negative control -------------------------------------------------------------------
    nc = raw.dropna(subset=["r2_holdout_yperm"])
    if len(nc):
        out["negative_control_yperm"] = dict(
            n=int(len(nc)),
            median_r2_holdout_yperm=float(nc.r2_holdout_yperm.median()),
            max_r2_holdout_yperm=float(nc.r2_holdout_yperm.max()),
            median_r2_holdout_real=float(nc.r2_holdout.median()))
    return out


def build_figure_data(raw: pd.DataFrame, calib_raw: pd.DataFrame = None) -> pd.DataFrame:
    """Tidy long table.  `panel` names the intended subplot; a figure is built separately.

    Panel A (calibration) is built from `calib_raw` when supplied, because that grid carries
    the full replicate count; panels B and C need `r2_holdout` and so come from `raw`.
    """
    frames = []
    per_land = raw.groupby(["landscape", "cond"]).agg(
        source=("source", "first"), group=("group", "first"),
        N_avail=("N_avail", "first"), nom_d_full=("nom_d_full", "first"),
        n_pilot=("n_pilot", "first"), n_holdout=("n_holdout", "median"),
        eff_d_full=("eff_d_full", "first"), r2_law_full=("r2_law_full", "first"),
        eff_d_pilot_median=("eff_d_pilot", "median"),
        eff_d_pilot_q25=("eff_d_pilot", lambda s: s.quantile(.25)),
        eff_d_pilot_q75=("eff_d_pilot", lambda s: s.quantile(.75)),
        eff_d_pilot_mean=("eff_d_pilot", "mean"),
        eff_d_pilot_sd=("eff_d_pilot", "std"),
        r2_holdout_median=("r2_holdout", "median"),
        r2_holdout_q25=("r2_holdout", lambda s: s.quantile(.25)),
        r2_holdout_q75=("r2_holdout", lambda s: s.quantile(.75)),
        n_rep=("replicate", "nunique")).reset_index()

    if calib_raw is not None and len(calib_raw):
        cr = calib_raw[calib_raw.landscape.isin(set(raw.landscape))]
        a = cr.groupby(["landscape", "cond"]).agg(
            source=("source", "first"), group=("group", "first"),
            N_avail=("N_avail", "first"), nom_d_full=("nom_d_full", "first"),
            n_pilot=("n_pilot", "first"), n_holdout=("n_holdout", "median"),
            eff_d_full=("eff_d_full", "first"),
            eff_d_pilot_median=("eff_d_pilot", "median"),
            eff_d_pilot_q25=("eff_d_pilot", lambda s_: s_.quantile(.25)),
            eff_d_pilot_q75=("eff_d_pilot", lambda s_: s_.quantile(.75)),
            eff_d_pilot_mean=("eff_d_pilot", "mean"),
            eff_d_pilot_sd=("eff_d_pilot", "std"),
            n_rep=("replicate", "nunique")).reset_index()
    else:
        a = per_land.copy()
    a.insert(0, "panel", "A_calibration")
    frames.append(a)
    b = per_land.copy(); b.insert(0, "panel", "B_prospective")
    frames.append(b)
    fig = pd.concat(frames, ignore_index=True)

    # Panel C: rho as a function of pilot size (prospective vs retrospective reference line)
    rows = []
    land = raw.drop_duplicates("landscape")
    retro_rho = _rho(land.eff_d_full, land.r2_law_full)
    retro_part = float(partial_spearman(land.r2_law_full.values, land.eff_d_full.values,
                                        land.nom_d_full.values.astype(float)))
    for cond, g in raw.groupby("cond"):
        rr = []
        for rep, gr in g.groupby("replicate"):
            gr = gr.drop_duplicates("landscape")
            if len(gr) >= 4:
                rr.append((_rho(gr.eff_d_pilot, gr.r2_holdout),
                           float(partial_spearman(gr.r2_holdout.values, gr.eff_d_pilot.values,
                                                  gr.nom_d_full.values.astype(float)))))
        rr = np.array(rr)
        pl = g.groupby("landscape").agg(eff_d_pilot=("eff_d_pilot", "median"),
                                        r2_holdout=("r2_holdout", "median"),
                                        nom_d_full=("nom_d_full", "first")).reset_index()
        rows.append(dict(panel="C_rho_vs_pilot_size", cond=cond,
                         n_pilot=float(g.n_pilot.median()),
                         rho_median=float(np.median(rr[:, 0])),
                         rho_p2_5=float(np.percentile(rr[:, 0], 2.5)),
                         rho_p97_5=float(np.percentile(rr[:, 0], 97.5)),
                         partial_median=float(np.median(rr[:, 1])),
                         partial_p2_5=float(np.percentile(rr[:, 1], 2.5)),
                         partial_p97_5=float(np.percentile(rr[:, 1], 97.5)),
                         rho_pooled=_rho(pl.eff_d_pilot, pl.r2_holdout),
                         retrospective_rho=retro_rho,
                         retrospective_partial=retro_part))
    return pd.concat([fig, pd.DataFrame(rows)], ignore_index=True)


# =========================================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="full", choices=["smoke", "full"])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--reps", type=int, default=0, help="override N_REPS (smoke only)")
    ap.add_argument("--tag", default="")
    ap.add_argument("--assemble", action="store_true",
                    help="skip computation; build the outputs from the existing shards")
    ap.add_argument("--calib-only", action="store_true",
                    help="compute only eff_d_pilot vs eff_d_full (question (a)); ~20x cheaper")
    ap.add_argument("--rep-block", type=int, default=5,
                    help="replicates added per pass over ALL landscapes (see below)")
    args = ap.parse_args()

    n_reps = args.reps or N_REPS

    specs = panel_landscapes() + pgym_landscapes()
    for s_ in specs:
        s_["n_reps"] = n_reps
    if args.mode == "smoke":
        specs = [s for s in specs if s["landscape"] in SMOKE_IDS]

    # ---- size-rule inclusion / exclusion, stated not hidden -----------------------------
    keep, excl = [], []
    for s in specs:
        if s["source"] == "panel":
            n_total = sum(1 for _ in open(s["path"])) - 1
        else:
            n_total = sum(1 for _ in open(os.path.join(
                PGYM, "DMS_ProteinGym_substitutions", s["landscape"] + ".csv"))) - 1
        n_avail = min(n_total, MAX_N)
        if n_avail < MIN_N_AVAIL:
            excl.append(dict(landscape=s["landscape"], source=s["source"], group=s["group"],
                             N_total=n_total, N_avail=n_avail,
                             reason=(f"N_avail={n_avail} < {MIN_N_AVAIL} "
                                     f"(= smallest pilot 50 + minimum held-out set {MIN_HOLDOUT}); "
                                     "cannot support a pilot/held-out split")))
        else:
            keep.append(s)

    tag = args.tag or args.mode
    sfx = "" if tag == "full" else f"_{tag}"
    pd.DataFrame(excl).to_csv(os.path.join(OUT_DIR, f"excluded{sfx}.csv"), index=False)
    print(f"[plan] {len(keep)} landscapes included, {len(excl)} excluded, "
          f"n_reps={n_reps}, workers={args.workers}", flush=True)
    for e in excl:
        print(f"  [excluded] {e['landscape']:20s} N={e['N_total']}", flush=True)

    t0 = time.time()
    if args.calib_only:
        # Question (a) only.  Cheap enough to always reach the full replicate count.
        block = []
        for s in keep:
            s2 = dict(s); s2["rep_lo"] = 0; s2["rep_hi"] = n_reps
            block.append(s2)
        if args.workers > 1:
            with Pool(args.workers) as pool:
                pool.map(run_landscape_calib, block, chunksize=1)
        else:
            for s2 in block:
                run_landscape_calib(s2)
        cal = pd.concat([pd.read_csv(os.path.join(CALIB_DIR, f"{s['landscape']}.csv"))
                         for s in keep
                         if os.path.exists(os.path.join(CALIB_DIR, f"{s['landscape']}.csv"))],
                        ignore_index=True)
        cal = cal.drop_duplicates(subset=["landscape", "cond", "replicate"], keep="first")
        nc = int(cal.groupby(["landscape", "cond"]).replicate.nunique().min())
        cal = cal[cal.replicate < nc].sort_values(
            ["source", "landscape", "n_pilot", "replicate"]).reset_index(drop=True)
        cal.to_csv(os.path.join(OUT_DIR, "calibration_raw.csv"), index=False)
        print(f"[calib-raw] {len(cal)} rows, {cal.landscape.nunique()} landscapes, "
              f"{nc} replicates each, in {time.time()-t0:.0f}s", flush=True)
        return
    if args.assemble:
        pass
    else:
        # Replicate-BLOCK passes: every pass advances EVERY landscape by `--rep-block`
        # replicates before any landscape starts the next block.  On a shared machine a run
        # may have to be stopped early; this ordering guarantees that whenever it stops, all
        # landscapes are at (almost) the same replicate count, so the surviving design is
        # balanced rather than biased towards whichever landscapes happened to be cheap.
        for lo in range(0, n_reps, args.rep_block):
            hi = min(lo + args.rep_block, n_reps)
            block = []
            for s in keep:
                s2 = dict(s); s2["rep_lo"] = lo; s2["rep_hi"] = hi
                block.append(s2)
            print(f"[pass] replicates {lo}..{hi - 1} over {len(block)} landscapes "
                  f"({time.time() - t0:.0f}s elapsed)", flush=True)
            if args.workers > 1:
                with Pool(args.workers, maxtasksperchild=1) as pool:
                    pool.map(run_landscape, block, chunksize=1)
            else:
                for s2 in block:
                    run_landscape(s2)
            print(f"[pass-done] replicates {lo}..{hi - 1} ({time.time() - t0:.0f}s)", flush=True)

    # Always (re)assemble from the shards: they are the single source of truth.
    frames = [pd.read_csv(os.path.join(SHARD_DIR, f"{s['landscape']}.csv"))
              for s in keep if os.path.exists(os.path.join(SHARD_DIR, f"{s['landscape']}.csv"))]
    raw = pd.concat([f for f in frames if len(f)], ignore_index=True)
    raw = raw.drop_duplicates(subset=["landscape", "cond", "replicate"], keep="first")

    # Use a UNIFORM number of replicates across every landscape, so that no landscape is
    # over-weighted and a partially completed run is still a balanced design.
    n_common = int(raw.groupby(["landscape", "cond"]).replicate.nunique().min())
    raw = raw[raw.replicate < n_common].copy()
    raw = raw.sort_values(["source", "landscape", "n_pilot", "replicate"]).reset_index(drop=True)
    raw.to_csv(os.path.join(OUT_DIR, f"pilot_raw{sfx}.csv"), index=False)
    print(f"[raw] {len(raw)} split rows, {raw.landscape.nunique()} landscapes, "
          f"{n_common} replicates each, in {time.time()-t0:.0f}s", flush=True)

    summ = raw.groupby(["landscape", "cond"]).agg(
        source=("source", "first"), group=("group", "first"), encoding=("encoding", "first"),
        N_total=("N_total", "first"), N_avail=("N_avail", "first"),
        nom_d_full=("nom_d_full", "first"), eff_d_full=("eff_d_full", "first"),
        r2_law_full=("r2_law_full", "first"), r2_bb_full=("r2_bb_full", "first"),
        n_pilot=("n_pilot", "first"), n_holdout=("n_holdout", "median"),
        n_rep=("replicate", "nunique"),
        nom_d_pilot_mean=("nom_d_pilot", "mean"),
        eff_d_pilot_mean=("eff_d_pilot", "mean"), eff_d_pilot_sd=("eff_d_pilot", "std"),
        eff_d_pilot_median=("eff_d_pilot", "median"),
        eff_d_pilot_min=("eff_d_pilot", "min"), eff_d_pilot_max=("eff_d_pilot", "max"),
        eff_d_hold_mean=("eff_d_hold", "mean"),
        r2_holdout_mean=("r2_holdout", "mean"), r2_holdout_sd=("r2_holdout", "std"),
        r2_holdout_median=("r2_holdout", "median"),
        r2_holdout_min=("r2_holdout", "min"), r2_holdout_max=("r2_holdout", "max"),
        r2_bb_holdout_median=("r2_bb_holdout", "median"),
        split_runtime_s_mean=("split_runtime_s", "mean")).reset_index()
    summ["eff_d_bias"] = summ.eff_d_pilot_mean - summ.eff_d_full
    summ["eff_d_rel_bias"] = summ.eff_d_bias / summ.eff_d_full
    summ["r2_holdout_minus_full"] = summ.r2_holdout_median - summ.r2_law_full
    summ.to_csv(os.path.join(OUT_DIR, f"pilot_summary{sfx}.csv"), index=False)

    # The 20-replicate calibration-only grid (question (a)), when it exists.
    cal_path = os.path.join(OUT_DIR, "calibration_raw.csv")
    calib_raw = pd.read_csv(cal_path) if os.path.exists(cal_path) else None

    build_figure_data(raw, calib_raw).to_csv(
        os.path.join(OUT_DIR, f"figure_data{sfx}.csv"), index=False)

    st = analyse(raw, calib_raw)
    st["_meta"] = dict(master_seed=MASTER_SEED, ref_seed=REF_SEED, max_n=MAX_N,
                       n_reps=n_reps, pilot_sizes=list(PILOT_SIZES),
                       pilot_fraction=PILOT_FRACTION, min_holdout=MIN_HOLDOUT,
                       min_n_avail=MIN_N_AVAIL, topk=TOPK, sr_fast=SR_FAST,
                       n_pgym_requested=N_PGYM,
                       n_landscapes=int(raw.landscape.nunique()),
                       n_replicates_used=int(n_common),
                       n_split_rows=int(len(raw)),
                       n_excluded=int(len(excl)),
                       wall_seconds=round(time.time() - t0, 1))
    with open(os.path.join(OUT_DIR, f"stats{sfx}.json"), "w") as fh:
        json.dump(st, fh, indent=2, default=float)
    print(json.dumps(st, indent=2, default=float))


if __name__ == "__main__":
    main()
