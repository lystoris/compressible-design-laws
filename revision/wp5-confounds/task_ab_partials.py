#!/usr/bin/env python3
"""
WP-5 Tasks A and B.

TASK A (editor point 3): partial Spearman( compressibility r2_law , effective d )
controlling, in turn and then jointly, for
  (1) sample size N
  (2) encoded feature count p_encoded  (= X.shape[1], from encoded_width.csv)
  (3) black-box ceiling r2_bb (overall landscape predictability)
  (4) all three jointly, plus nominal d
on the DE-DUPLICATED n=79 panel, for each of three trajectories.

TASK B (R2 5.3 / R3 minor): why does partial rho(r2_law, nom_d | eff_d) come out
POSITIVE when the raw rho(r2_law, nom_d) is ~0 / slightly negative?

ESTIMATOR
---------
The published pipeline's estimator is cdl.stats.partial_spearman:
    rank all three variables; OLS-residualise the first two on [1, rank(control)];
    PEARSON-correlate the residuals (NOT a re-ranked Spearman of the residuals).
It is IMPORTED here verbatim and used as the reference. `partial_spearman_multi`
below is the documented generalisation to k>=0 controls: rank every variable, put
an intercept plus all ranked controls in Z, residualise, Pearson the residuals.
`check_estimator_equivalence()` asserts the k=1 case reproduces the imported
function to 1e-12 on real panel data, and re-derives the manuscript's published
curated partials, so a referee can see the generalisation is faithful.

p-VALUES
--------
  * parametric: t = r*sqrt(df/(1-r^2)), df = n - 2 - k  (k = number of controls).
    This is the exact numeric p-value asked for by R2 5.7.
  * permutation (Freedman-Lane): residualise both variables on the controls, then
    permute one residual vector against the other; p = (count+1)/(N_PERM+1).
Both are reported. Where they disagree the permutation value is the honest one.

95% CI: nonparametric bootstrap resampling LANDSCAPES with replacement
(percentile interval), fully vectorised (batched rankdata + batched normal
equations via pinv), seed fixed in SEED.

Run:
  OMP_NUM_THREADS=1 PYTHONPATH=<repository-root>/src /usr/bin/python3 <this file>
"""
from __future__ import annotations
import os
import sys
import json
import itertools

import numpy as np
import pandas as pd
from scipy import stats

# Paths resolve from this file's location, so the script runs from any checkout.
# REVROOT is revision/ (this subtree); REPO is the repository root.
_HERE = os.path.dirname(os.path.abspath(__file__))
REVROOT = os.path.dirname(_HERE)
REPO = os.path.dirname(REVROOT)
BASE = REVROOT
WP1 = os.path.join(BASE, "wp1-panel-reconciliation")
OUT = os.path.join(BASE, "wp5-confounds")
sys.path.insert(0, os.path.join(REPO, "src"))

from cdl.stats import partial_spearman as published_partial_spearman  # noqa: E402

SEED = 20261217
N_BOOT = 10_000
N_PERM = 200_000
TRAJ = ["t1", "t2", "t3"]


# ----------------------------------------------------------------------------------
# core statistics
# ----------------------------------------------------------------------------------
def _resid(u, Z):
    beta, *_ = np.linalg.lstsq(Z, u, rcond=None)
    return u - Z @ beta


def partial_spearman_multi(a, b, controls):
    """Generalisation of cdl.stats.partial_spearman to k>=0 controls.

    k == 0 -> plain Spearman rho. k == 1 -> identical to the published function.
    """
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    n = len(a)
    ra, rb = stats.rankdata(a), stats.rankdata(b)
    if controls:
        rc = [stats.rankdata(np.asarray(c, float)) for c in controls]
        Z = np.column_stack([np.ones(n)] + rc)
    else:
        Z = np.ones((n, 1))
    xa, xb = _resid(ra, Z), _resid(rb, Z)
    if xa.std() < 1e-12 or xb.std() < 1e-12:
        return np.nan
    return float(np.corrcoef(xa, xb)[0, 1])


def parametric_p(r, n, k):
    """Two-sided t-test on a partial rank correlation. df = n - 2 - k."""
    df = n - 2 - k
    if df <= 0 or not np.isfinite(r):
        return float("nan"), df
    if abs(r) >= 1 - 1e-15:
        return 0.0, df
    t = r * np.sqrt(df / (1 - r * r))
    return float(2 * stats.t.sf(abs(t), df)), df


def _rowwise_pearson(A, B):
    A = A - A.mean(axis=1, keepdims=True)
    B = B - B.mean(axis=1, keepdims=True)
    num = (A * B).sum(axis=1)
    den = np.sqrt((A ** 2).sum(axis=1) * (B ** 2).sum(axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 1e-12, num / den, np.nan)


def permutation_p(a, b, controls, r_obs, n_perm, rng):
    """Freedman-Lane permutation p-value (vectorised)."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    n = len(a)
    ra, rb = stats.rankdata(a), stats.rankdata(b)
    if controls:
        rc = [stats.rankdata(np.asarray(c, float)) for c in controls]
        Z = np.column_stack([np.ones(n)] + rc)
    else:
        Z = np.ones((n, 1))
    xa, xb = _resid(ra, Z), _resid(rb, Z)
    xa = xa - xa.mean()
    da = np.sqrt((xa ** 2).sum())
    count = 0
    done = 0
    while done < n_perm:
        blk = min(20_000, n_perm - done)
        perms = np.argsort(rng.random((blk, n)), axis=1)
        XB = xb[perms]
        XB = XB - XB.mean(axis=1, keepdims=True)
        rr = (XB @ xa) / (da * np.sqrt((XB ** 2).sum(axis=1)))
        count += int(np.sum(np.abs(rr) >= abs(r_obs) - 1e-12))
        done += blk
    return float((count + 1) / (n_perm + 1)), count


def bootstrap_ci(df, ycol, xcol, ctrl_cols, n_boot, rng, chunk=2500):
    """Vectorised landscape-level bootstrap of the partial Spearman.

    Batched: resample row indices -> rankdata along axis=1 -> batched OLS projection
    via pinv of Z'Z -> row-wise Pearson of residuals. pinv keeps rank-deficient
    replicates well defined (the projection onto col(Z) exists regardless), so no
    replicate is silently dropped for singularity; only replicates with a degenerate
    (zero-variance) residual vector are dropped, and those are counted.
    """
    n = len(df)
    Y = df[ycol].to_numpy(float)
    X = df[xcol].to_numpy(float)
    C = [df[c].to_numpy(float) for c in ctrl_cols]
    vals = []
    done = 0
    while done < n_boot:
        b = min(chunk, n_boot - done)
        idx = rng.integers(0, n, (b, n))
        RY = stats.rankdata(Y[idx], axis=1)
        RX = stats.rankdata(X[idx], axis=1)
        if C:
            cols = [np.ones((b, n))] + [stats.rankdata(c[idx], axis=1) for c in C]
            Z = np.stack(cols, axis=2)                      # (b, n, k+1)
            Zt = np.transpose(Z, (0, 2, 1))
            G = np.linalg.pinv(Zt @ Z)                      # (b, k+1, k+1)
            P = Z @ (G @ Zt)                                # (b, n, n) projector
            RY = RY - np.einsum("bij,bj->bi", P, RY)
            RX = RX - np.einsum("bij,bj->bi", P, RX)
        else:
            RY = RY - RY.mean(axis=1, keepdims=True)
            RX = RX - RX.mean(axis=1, keepdims=True)
        vals.append(_rowwise_pearson(RY, RX))
        done += b
    vals = np.concatenate(vals)
    ok = np.isfinite(vals)
    n_bad = int((~ok).sum())
    v = vals[ok]
    if len(v) < 100:
        return float("nan"), float("nan"), int(len(v)), n_bad
    lo, hi = np.percentile(v, [2.5, 97.5])
    return float(lo), float(hi), int(len(v)), n_bad


def estimate(df, label, ycol, xcol, ctrl_cols, rng_seed, n_boot=N_BOOT, n_perm=N_PERM):
    rng = np.random.default_rng(rng_seed)
    Y = df[ycol].to_numpy(float)
    X = df[xcol].to_numpy(float)
    C = [df[c].to_numpy(float) for c in ctrl_cols]
    r = partial_spearman_multi(Y, X, C)
    p_par, dfree = parametric_p(r, len(df), len(ctrl_cols))
    p_perm, cnt = permutation_p(Y, X, C, r, n_perm, rng)
    lo, hi, nok, nbad = bootstrap_ci(df, ycol, xcol, ctrl_cols, n_boot, rng)
    return dict(label=label, y=ycol, x=xcol, controls=",".join(ctrl_cols) or "(none)",
                n=len(df), k_controls=len(ctrl_cols), rho=r,
                ci_lo=lo, ci_hi=hi, p_parametric=p_par, df_parametric=dfree,
                p_permutation=p_perm, perm_exceedances=cnt, n_perm=n_perm,
                n_boot_ok=nok, n_boot_degenerate=nbad)


# ----------------------------------------------------------------------------------
def check_estimator_equivalence(panels):
    """Prove the generalised estimator == the published one when k == 1, and
    re-derive the manuscript's published curated / ProteinGym partials."""
    chk = {"max_abs_diff_k1": 0.0, "cases": [], "manuscript_rederivation": {}}
    for t in TRAJ:
        d = panels[t]
        for sub_name, sub in [("pooled_n79", d),
                              ("curated", d[d.source == "curated"]),
                              ("ProteinGym", d[d.source == "ProteinGym"])]:
            for y, x, c in [("r2_law", "eff_d", "nom_d"), ("r2_law", "nom_d", "eff_d"),
                            ("r2_law", "eff_d", "N"), ("r2_law", "eff_d", "r2_bb"),
                            ("r2_law", "eff_d", "p_encoded")]:
                ref = published_partial_spearman(sub[y].to_numpy(float),
                                                 sub[x].to_numpy(float),
                                                 sub[c].to_numpy(float))
                mine = partial_spearman_multi(sub[y].to_numpy(float),
                                              sub[x].to_numpy(float),
                                              [sub[c].to_numpy(float)])
                diff = abs(ref - mine)
                chk["max_abs_diff_k1"] = max(chk["max_abs_diff_k1"], float(diff))
                chk["cases"].append(dict(traj=t, panel=sub_name, y=y, x=x, control=c,
                                         published=float(ref), generalised=float(mine),
                                         abs_diff=float(diff)))
    assert chk["max_abs_diff_k1"] < 1e-12, chk["max_abs_diff_k1"]

    # manuscript headline partials, rebuilt with the imported published function
    for t in TRAJ:
        d = panels[t]
        cur = d[d.source == "curated"]
        pg = d[d.source == "ProteinGym"]
        chk["manuscript_rederivation"][t] = dict(
            curated_partial_effd=float(published_partial_spearman(
                cur.r2_law.values, cur.eff_d.values, cur.nom_d.values.astype(float))),
            curated_partial_nomd=float(published_partial_spearman(
                cur.r2_law.values, cur.nom_d.values.astype(float), cur.eff_d.values)),
            pg_partial_effd=float(published_partial_spearman(
                pg.r2_law.values, pg.eff_d.values, pg.nom_d.values.astype(float))),
            pg_partial_nomd=float(published_partial_spearman(
                pg.r2_law.values, pg.nom_d.values.astype(float), pg.eff_d.values)),
        )
    return chk


def load_panel():
    w = pd.read_csv(os.path.join(OUT, "encoded_width.csv"))
    panels = {}
    for t in TRAJ:
        p = pd.read_csv(os.path.join(WP1, "population_after_%s.csv" % t))
        ww = w[w.traj == t][["id", "p_encoded"]]
        m = p.merge(ww, on="id", how="left", validate="one_to_one")
        miss = m.loc[m.p_encoded.isna(), "id"].tolist()
        assert not miss, "missing encoded width: %s" % miss
        m["redundancy"] = m.eff_d / m.nom_d            # eff_d / nom_d in (0, 1]
        panels[t] = m.reset_index(drop=True)
    return panels


def summarise(rows, keys=("rho", "ci_lo", "ci_hi", "p_parametric", "p_permutation")):
    out = {}
    for k in keys:
        v = np.array([r[k] for r in rows], float)
        out[k + "_median"] = float(np.nanmedian(v))
        out[k + "_min"] = float(np.nanmin(v))
        out[k + "_max"] = float(np.nanmax(v))
    return out


def main():
    panels = load_panel()
    log = open(os.path.join(OUT, "task_ab.log"), "w")

    def say(s):
        print(s, flush=True)
        log.write(str(s) + "\n")
        log.flush()

    chk = check_estimator_equivalence(panels)
    json.dump(chk, open(os.path.join(OUT, "estimator_equivalence_check.json"), "w"), indent=2)
    say("estimator equivalence (k=1 vs published cdl.stats.partial_spearman): "
        "max |diff| = %.3e over %d cases  -> PASS" % (chk["max_abs_diff_k1"], len(chk["cases"])))
    for t in TRAJ:
        say("  manuscript re-derivation %s: %s" % (t, chk["manuscript_rederivation"][t]))

    # =============================== TASK A ======================================
    SPECS = [
        ("A0_raw_effd",            "r2_law", "eff_d", []),
        ("A0b_effd_given_nomd",    "r2_law", "eff_d", ["nom_d"]),
        ("A1_effd_given_N",        "r2_law", "eff_d", ["N"]),
        ("A2_effd_given_pencoded", "r2_law", "eff_d", ["p_encoded"]),
        ("A3_effd_given_r2bb",     "r2_law", "eff_d", ["r2_bb"]),
        ("A5_effd_given_all3",     "r2_law", "eff_d", ["N", "p_encoded", "r2_bb"]),
        ("A4_effd_given_all4",     "r2_law", "eff_d", ["N", "p_encoded", "r2_bb", "nom_d"]),
    ]
    rowsA = []
    for t in TRAJ:
        for i, (lab, y, x, c) in enumerate(SPECS):
            r = estimate(panels[t], lab, y, x, c, SEED + 1000 * i + TRAJ.index(t))
            r.update(traj=t, panel="pooled_n79")
            rowsA.append(r)
            say("[A %s %-24s pooled_n79 ] rho=%+.4f  95%%CI[%+.4f,%+.4f]  p_par=%.3e  p_perm=%.3e  n=%d k=%d"
                % (t, lab, r["rho"], r["ci_lo"], r["ci_hi"], r["p_parametric"],
                   r["p_permutation"], r["n"], r["k_controls"]))
    for t in TRAJ:
        for src, sub in panels[t].groupby("source"):
            sub = sub.reset_index(drop=True)
            for i, (lab, y, x, c) in enumerate(SPECS):
                if len(sub) - 2 - len(c) < 3:
                    continue
                r = estimate(sub, lab, y, x, c, SEED + 7000 + 1000 * i + TRAJ.index(t),
                             n_boot=4000, n_perm=50_000)
                r.update(traj=t, panel=src)
                rowsA.append(r)
                say("[A %s %-24s %-11s] rho=%+.4f  95%%CI[%+.4f,%+.4f]  p_par=%.3e  p_perm=%.3e  n=%d"
                    % (t, lab, src, r["rho"], r["ci_lo"], r["ci_hi"],
                       r["p_parametric"], r["p_permutation"], r["n"]))

    dfA = pd.DataFrame(rowsA)
    dfA.to_csv(os.path.join(OUT, "taskA_partial_correlations.csv"), index=False)
    summA = {}
    for panel in dfA.panel.unique():
        for lab in [s[0] for s in SPECS]:
            sel = dfA[(dfA.panel == panel) & (dfA.label == lab)]
            if len(sel) == 0:
                continue
            summA["%s|%s" % (panel, lab)] = dict(
                controls=sel.controls.iloc[0], n=int(sel.n.iloc[0]), n_traj=len(sel),
                **summarise(sel.to_dict("records")))
    json.dump(summA, open(os.path.join(OUT, "taskA_summary.json"), "w"), indent=2)

    # confound structure
    corr_rows = []
    cols = ["r2_law", "eff_d", "nom_d", "N", "p_encoded", "r2_bb", "redundancy"]
    for t in TRAJ:
        d = panels[t]
        for a, b in itertools.combinations(cols, 2):
            s = stats.spearmanr(d[a], d[b])
            corr_rows.append(dict(traj=t, a=a, b=b, spearman_rho=float(s.correlation),
                                  p=float(s.pvalue), n=len(d)))
    pd.DataFrame(corr_rows).to_csv(os.path.join(OUT, "taskA_pairwise_spearman.csv"),
                                   index=False)

    # =============================== TASK B ======================================
    SPECS_B = [
        ("B1_raw_nomd",                      "r2_law", "nom_d",      []),
        ("B2_nomd_given_effd",               "r2_law", "nom_d",      ["eff_d"]),
        ("B3_raw_redundancy",                "r2_law", "redundancy", []),
        ("B4_redundancy_given_effd",         "r2_law", "redundancy", ["eff_d"]),
        ("B5_nomd_given_effd_N_p_r2bb",      "r2_law", "nom_d",
         ["eff_d", "N", "p_encoded", "r2_bb"]),
    ]
    rowsB = []
    for t in TRAJ:
        for panel, d in [("pooled_n79", panels[t]),
                         ("curated", panels[t][panels[t].source == "curated"].reset_index(drop=True)),
                         ("ProteinGym", panels[t][panels[t].source == "ProteinGym"].reset_index(drop=True))]:
            for i, (lab, y, x, c) in enumerate(SPECS_B):
                if len(d) - 2 - len(c) < 3:
                    continue
                nb, npm = (N_BOOT, N_PERM) if panel == "pooled_n79" else (4000, 50_000)
                r = estimate(d, lab, y, x, c, SEED + 20000 + 1000 * i + TRAJ.index(t),
                             n_boot=nb, n_perm=npm)
                r.update(traj=t, panel=panel)
                rowsB.append(r)
                say("[B %s %-30s %-11s] rho=%+.4f CI[%+.4f,%+.4f] p_par=%.3e p_perm=%.3e n=%d"
                    % (t, lab, panel, r["rho"], r["ci_lo"], r["ci_hi"],
                       r["p_parametric"], r["p_permutation"], r["n"]))
    dfB = pd.DataFrame(rowsB)
    dfB.to_csv(os.path.join(OUT, "taskB_suppression.csv"), index=False)
    summB = {}
    for panel in dfB.panel.unique():
        for lab in [s[0] for s in SPECS_B]:
            sel = dfB[(dfB.panel == panel) & (dfB.label == lab)]
            if len(sel) == 0:
                continue
            summB["%s|%s" % (panel, lab)] = dict(
                controls=sel.controls.iloc[0], n=int(sel.n.iloc[0]),
                **summarise(sel.to_dict("records")))
    json.dump(summB, open(os.path.join(OUT, "taskB_summary.json"), "w"), indent=2)

    # residual-on-residual scatter (t3, pooled and per source)
    for t in TRAJ:
        d = panels[t]
        rl = stats.rankdata(d.r2_law)
        rn = stats.rankdata(d.nom_d)
        Z = np.column_stack([np.ones(len(d)), stats.rankdata(d.eff_d)])
        sc = pd.DataFrame(dict(
            traj=t, id=d.id, source=d.source, eff_d=d.eff_d, nom_d=d.nom_d,
            r2_law=d.r2_law, redundancy=d.redundancy,
            resid_rank_r2law_given_effd=_resid(rl, Z),
            resid_rank_nomd_given_effd=_resid(rn, Z)))
        sc.to_csv(os.path.join(OUT, "taskB_residual_scatter_%s.csv" % t), index=False)

    # eff_d strata
    strat = []
    for t in TRAJ:
        dd = panels[t].copy()
        dd["effd_bin"] = pd.qcut(dd.eff_d, 4, labels=["Q1", "Q2", "Q3", "Q4"])
        for b, sub in dd.groupby("effd_bin", observed=True):
            if len(sub) < 6:
                continue
            s1 = stats.spearmanr(sub.r2_law, sub.nom_d)
            s2 = stats.spearmanr(sub.r2_law, sub.redundancy)
            strat.append(dict(
                traj=t, effd_bin=str(b), n=len(sub),
                effd_lo=float(sub.eff_d.min()), effd_hi=float(sub.eff_d.max()),
                rho_r2law_nomd=float(s1.correlation), p_nomd=float(s1.pvalue),
                rho_r2law_redundancy=float(s2.correlation), p_redundancy=float(s2.pvalue),
                median_nomd=float(sub.nom_d.median()),
                median_redundancy=float(sub.redundancy.median()),
                median_r2law=float(sub.r2_law.median())))
    sdf = pd.DataFrame(strat)
    sdf.to_csv(os.path.join(OUT, "taskB_effd_strata.csv"), index=False)
    say("\neff_d strata:\n" + sdf.to_string(index=False))

    log.close()
    print("DONE")


if __name__ == "__main__":
    main()
