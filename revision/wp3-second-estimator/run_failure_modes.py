#!/usr/bin/env python3
"""WP-3 Task C: DEMONSTRATE (not assert) each failure mode Referee 2 names, on synthetic
landscapes where the true effective dimensionality is fixed by construction.

Construction principle used throughout: "true d_eff" is the participation ratio of the
TRUE variance shares of the design-variable groups. Whenever a demo needs k groups to
count equally, each group's effect is rescaled so that its marginal variance contribution
is identical, which makes the true participation ratio exactly k. Inert groups contribute
zero variance and so do not enter the true value.

Demos
  FM1   one-hot cardinality      5 categorical groups, |levels| = 2,3,5,10,20, EQUAL
                                 variance each -> true d_eff = 5
  FM1b  encoding comparability   6 ordinal groups, equal variance, encoded as numeric
                                 columns vs as one-hot dummy blocks -> true d_eff = 6
  FM2   correlated variables     1 active variable with an inert correlated passenger at
                                 Pearson r in {0,.3,.6,.9,.99}; 3 further active
                                 variables -> true d_eff = 4 at every r
  FM3   finite sampling          additive, 5 active among 30, N in {50..2000}
  FM3b  no-signal null           y independent of X, d_nom in {5,10,30,100}
  FM3c  signal-to-noise          5 active among 30, noise sd / signal sd in {0..4}
  FM4   pure interaction         y = x1*x2 (and x1*x2*x3) with ZERO main effects
  FM5a  rare levels              5 active binary variables at frequency p, variance-
                                 matched, among 20 -> true d_eff = 5
  FM5b  censored response        additive signal floored so a fraction f of designs sit
                                 at the detection limit -> true active set unchanged

Run:  /usr/bin/python3 run_failure_modes.py --reps 8
Out:  failure_modes_raw.csv, failure_modes_summary.csv, run_failure_modes.log
"""
from __future__ import annotations

import argparse
import os
import time
import zlib
import warnings

import numpy as np
import pandas as pd

import wp3_estimators as E

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "failure_modes_raw.csv")
SUMM = os.path.join(HERE, "failure_modes_summary.csv")
LOG = os.path.join(HERE, "run_failure_modes.log")
NOISE = 0.10          # default noise sd as a fraction of signal sd


def log(m):
    with open(LOG, "a") as f:
        f.write(m + "\n")
    print(m, flush=True)


def onehot_block(codes, n_levels, drop_first=True):
    """Encode integer level codes exactly as cdl.encoding.load does: one indicator column
    per level except a dropped reference level."""
    start = 1 if drop_first else 0
    return np.column_stack([(codes == L).astype(float) for L in range(start, n_levels)])


def add_noise(signal, rng, frac=NOISE):
    sd = float(np.std(signal))
    return signal + rng.normal(0, frac * (sd if sd > 0 else 1.0), signal.size)


# --------------------------------------------------------------------------- builders
def build_fm1(rng, n=500):
    """5 categorical groups with cardinalities 2,3,5,10,20, variance-matched."""
    cards = [2, 3, 5, 10, 20]
    cols, groups, sig = [], [], np.zeros(n)
    for gi, L in enumerate(cards):
        codes = rng.integers(0, L, n)
        eff = rng.normal(size=L)
        contrib = eff[codes]
        contrib = (contrib - contrib.mean()) / (contrib.std() + 1e-12)   # unit variance
        sig += contrib
        cols.append(onehot_block(codes, L))
        groups += [f"c{gi}"] * (L - 1)
    return np.column_stack(cols), add_noise(sig, rng), groups, 5.0


def build_fm1b(rng, n=500, encoding="numeric"):
    """6 ordinal 6-level groups, linear effects, variance-matched; numeric vs one-hot."""
    G, L = 6, 6
    cols, groups, sig = [], [], np.zeros(n)
    for gi in range(G):
        codes = rng.integers(0, L, n)
        contrib = codes.astype(float)
        contrib = (contrib - contrib.mean()) / (contrib.std() + 1e-12)
        sig += contrib
        if encoding == "numeric":
            cols.append(codes.astype(float)[:, None])
            groups += [f"o{gi}"]
        else:
            cols.append(onehot_block(codes, L))
            groups += [f"o{gi}"] * (L - 1)
    return np.column_stack(cols), add_noise(sig, rng), groups, 6.0


def build_fm2(rng, n=500, r=0.0, d_nom=10):
    """x0 active; x1 is an INERT passenger correlated with x0 at Pearson r; x2,x3,x4 also
    active. Everything standardised so the four active variables contribute equally."""
    X = rng.normal(size=(n, d_nom))
    if r > 0:
        X[:, 1] = r * X[:, 0] + np.sqrt(max(1 - r * r, 0)) * X[:, 1]
    sig = np.zeros(n)
    for j in (0, 2, 3, 4):
        v = X[:, j]
        sig += (v - v.mean()) / (v.std() + 1e-12)
    groups = [f"x{j}" for j in range(d_nom)]
    return X, add_noise(sig, rng), groups, 4.0


def build_fm3(rng, n=500, d_eff=5, d_nom=30, noise=NOISE):
    X = rng.random((n, d_nom))
    sig = np.zeros(n)
    for j in range(d_eff):
        v = X[:, j]
        sig += (v - v.mean()) / (v.std() + 1e-12)
    groups = [f"x{j}" for j in range(d_nom)]
    return X, add_noise(sig, rng, noise), groups, float(d_eff)


def build_fm3b(rng, n=500, d_nom=30):
    """y carries NO information about X: the estimator's null distribution."""
    X = rng.random((n, d_nom))
    groups = [f"x{j}" for j in range(d_nom)]
    return X, rng.normal(size=n), groups, np.nan


def build_fm4(rng, n=500, order=2, d_nom=10):
    """Pure interaction, exactly zero main effects: y = prod_{j<order} x_j, x ~ U(-1,1)."""
    X = rng.uniform(-1, 1, size=(n, d_nom))
    sig = np.prod(X[:, :order], axis=1)
    groups = [f"x{j}" for j in range(d_nom)]
    return X, add_noise(sig, rng), groups, float(order)


def build_fm5a(rng, n=500, p=0.5, d_eff=5, d_nom=20):
    """Binary design variables at frequency p; coefficients scaled by 1/sqrt(p(1-p)) so
    every active variable contributes the SAME variance however rare it is."""
    X = (rng.random((n, d_nom)) < p).astype(float)
    sig = np.zeros(n)
    for j in range(d_eff):
        v = X[:, j]
        s = v.std()
        sig += (v - v.mean()) / (s + 1e-12)
    groups = [f"x{j}" for j in range(d_nom)]
    return X, add_noise(sig, rng), groups, float(d_eff)


def build_fm5b(rng, n=500, floor_frac=0.0, d_eff=5, d_nom=20):
    """Censored ('dead variant') response: the bottom floor_frac of designs are clamped
    to the detection limit, as in a DMS assay with a large non-functional class."""
    X, y, groups, truth = build_fm3(rng, n=n, d_eff=d_eff, d_nom=d_nom)
    if floor_frac > 0:
        thr = np.quantile(y, floor_frac)
        y = np.maximum(y, thr)
    return X, y, groups, truth


# ------------------------------------------------------------------------------- grid
def cells(reps):
    c = []
    for rep in range(reps):
        c.append(("FM1_onehot_cardinality", dict(), rep, lambda r, _k: build_fm1(r)))
        for enc in ("numeric", "onehot"):
            c.append((f"FM1b_encoding_{enc}", dict(encoding=enc), rep,
                      lambda r, k: build_fm1b(r, **k)))
        for r_ in (0.0, 0.3, 0.6, 0.9, 0.99):
            c.append((f"FM2_corr_r{r_}", dict(r=r_), rep,
                      lambda r, k: build_fm2(r, **k)))
        for nn in (50, 100, 200, 500, 1000, 2000):
            c.append((f"FM3_N{nn}", dict(n=nn), rep, lambda r, k: build_fm3(r, **k)))
        for dn in (5, 10, 30, 100):
            c.append((f"FM3b_null_dnom{dn}", dict(d_nom=dn), rep,
                      lambda r, k: build_fm3b(r, **k)))
        for nz in (0.1, 0.5, 1.0, 2.0, 4.0):
            c.append((f"FM3c_noise{nz}", dict(noise=nz), rep,
                      lambda r, k: build_fm3(r, **k)))
        for od in (2, 3):
            c.append((f"FM4_interaction_order{od}", dict(order=od), rep,
                      lambda r, k: build_fm4(r, **k)))
        for p in (0.5, 0.2, 0.05, 0.02):
            c.append((f"FM5a_freq{p}", dict(p=p), rep, lambda r, k: build_fm5a(r, **k)))
        for f_ in (0.0, 0.5, 0.8):
            c.append((f"FM5b_censor{f_}", dict(floor_frac=f_), rep,
                      lambda r, k: build_fm5b(r, **k)))
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=8)
    ap.add_argument("--seed", type=int, default=3)
    args = ap.parse_args()

    rows = []
    t0 = time.time()
    todo = cells(args.reps)
    log(f"[start] {len(todo)} cells, reps={args.reps}, seed={args.seed}")
    for i, (name, kw, rep, builder) in enumerate(todo):
        # zlib.crc32 (not Python's salted hash()) so every cell is re-derivable
        rng = np.random.default_rng([args.seed, zlib.crc32(name.encode()) % 10 ** 6, rep])
        X, y, groups, truth = builder(rng, kw)
        res, imps = E.all_estimators(X, y, groups, seed=args.seed * 100 + rep)
        row = dict(demo=name, rep=rep, truth_eff_d=truth, d_nom=res["nom_d"],
                   n=res["n"], n_cols=res["n_cols"],
                   eff_d_rf=round(res["eff_d_rf"], 4),
                   eff_d_perm=round(res["eff_d_perm"], 4),
                   eff_d_sobol=round(res["eff_d_sobol"], 4),
                   eff_d_varpart=round(res["eff_d_varpart"], 4),
                   sobol_surrogate_r2=round(res["sobol_surrogate_r2"], 4))
        # importance share of the first group (used by FM1/FM2 narratives)
        for est in ("rf", "perm", "sobol"):
            w = np.clip(imps[est][1], 0, None)
            s = w.sum()
            row[f"share_g0_{est}"] = round(float(w[0] / s), 4) if s > 0 else np.nan
            row[f"share_glast_{est}"] = round(float(w[-1] / s), 4) if s > 0 else np.nan
            if name.startswith("FM1_"):
                row[f"share_card2_{est}"] = row[f"share_g0_{est}"]
                row[f"share_card20_{est}"] = round(float(w[4] / s), 4) if s > 0 else np.nan
            if name.startswith("FM2_"):
                row[f"share_passenger_{est}"] = round(float(w[1] / s), 4) if s > 0 else np.nan
        rows.append(row)
        if (i + 1) % 20 == 0:
            log(f"  [{i+1}/{len(todo)}] {name} ({time.time()-t0:.0f}s)")
    df = pd.DataFrame(rows)
    df.to_csv(RAW, index=False)

    agg = {}
    for c in df.columns:
        if c in ("demo", "rep"):
            continue
        agg[c] = ["median", "mean", "std", "min", "max"]
    s = df.groupby("demo").agg({k: ["median", "min", "max"] for k in
                               ["truth_eff_d", "d_nom", "n", "eff_d_rf", "eff_d_perm",
                                "eff_d_sobol", "eff_d_varpart", "sobol_surrogate_r2"]})
    s.columns = ["_".join(c) for c in s.columns]
    extra = df.groupby("demo")[[c for c in df.columns if c.startswith("share_")]].median()
    s = s.join(extra)
    for est in ("rf", "perm", "sobol", "varpart"):
        s[f"bias_{est}"] = (s[f"eff_d_{est}_median"] - s["truth_eff_d_median"]).round(3)
        s[f"relbias_{est}"] = (s[f"bias_{est}"] / s["truth_eff_d_median"]).round(4)
    s.round(4).to_csv(SUMM)
    log(f"[done] {len(df)} cells in {(time.time()-t0)/60:.1f} min -> {RAW}, {SUMM}")


if __name__ == "__main__":
    main()
