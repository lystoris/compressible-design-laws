#!/usr/bin/env python3
"""
WP-5 Task C: one machine-readable register of EVERY headline statistic in the paper.

Answers R2 5.7 (exact p-values and effect sizes, consistently), R2 5.1 (label the
pooled correlation descriptive-only) and R2 5.6 (multiple comparisons).

For each estimand the register records: point estimate, 95% CI, exact p-value and the
method that produced it, n, the resampling / clustering unit, whether it is
descriptive-pooled or confound-controlled, whether it is pseudoreplicated, and where
the number came from (recomputed here, established by another WP, or carried from the
manuscript without recomputation -- the last are flagged explicitly and never
presented as WP-5 results).

Depends on: taskA_partial_correlations.csv, taskB_suppression.csv,
taskD_fig3b_provenance.json (run those first).

Run:  OMP_NUM_THREADS=1 /usr/bin/python3 <this file>
"""
from __future__ import annotations
import os
import re
import sys
import json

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
AB = REPO
OUT = os.path.join(BASE, "wp5-confounds")
sys.path.insert(0, os.path.join(REPO, "src"))

from cdl.stats import eta2, partial_spearman  # noqa: E402  (published estimators)

SEED = 20261217
N_BOOT = 10_000
N_PERM = 200_000
TRAJ = ["t1", "t2", "t3"]
STUDY_RE = r"_([A-Za-z0-9]+_\d{4})"

ROWS = []


def add(**kw):
    base = dict(estimand_id="", figure="", description="", estimand_class="",
                point_estimate=np.nan, interval_kind="", ci_lo=np.nan, ci_hi=np.nan,
                p_value=np.nan, p_method="", n=np.nan, resampling_unit="",
                pseudoreplicated="", confirmatory="", provenance="", note="")
    base.update(kw)
    ROWS.append(base)


# ------------------------------------------------------------------ helpers
def row_spearman(a, b):
    ra = stats.rankdata(a, axis=1)
    rb = stats.rankdata(b, axis=1)
    ra = ra - ra.mean(axis=1, keepdims=True)
    rb = rb - rb.mean(axis=1, keepdims=True)
    num = (ra * rb).sum(axis=1)
    den = np.sqrt((ra ** 2).sum(axis=1) * (rb ** 2).sum(axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 1e-12, num / den, np.nan)


def spearman_boot_perm(x, y, seed, n_boot=N_BOOT, n_perm=N_PERM):
    """Spearman rho + landscape bootstrap 95% CI + exact permutation p + analytic p."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    s = stats.spearmanr(x, y)
    rho = float(s.correlation)
    rng = np.random.default_rng(seed)
    boots = []
    done = 0
    while done < n_boot:
        b = min(2500, n_boot - done)
        idx = rng.integers(0, n, (b, n))
        boots.append(row_spearman(x[idx], y[idx]))
        done += b
    boots = np.concatenate(boots)
    boots = boots[np.isfinite(boots)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    cnt = 0
    done = 0
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rxc = rx - rx.mean()
    dx = np.sqrt((rxc ** 2).sum())
    while done < n_perm:
        b = min(20_000, n_perm - done)
        perms = np.argsort(rng.random((b, n)), axis=1)
        RY = ry[perms]
        RY = RY - RY.mean(axis=1, keepdims=True)
        rr = (RY @ rxc) / (dx * np.sqrt((RY ** 2).sum(axis=1)))
        cnt += int(np.sum(np.abs(rr) >= abs(rho) - 1e-12))
        done += b
    p_perm = float((cnt + 1) / (n_perm + 1))
    return rho, float(lo), float(hi), p_perm, float(s.pvalue)


def mmm(v):
    v = np.asarray(v, float)
    return float(np.nanmedian(v)), float(np.nanmin(v)), float(np.nanmax(v))


def load_panels():
    w = pd.read_csv(os.path.join(OUT, "encoded_width.csv"))
    out = {}
    for t in TRAJ:
        p = pd.read_csv(os.path.join(WP1, "population_after_%s.csv" % t))
        p = p.merge(w[w.traj == t][["id", "p_encoded"]], on="id", how="left")
        p["study"] = p["id"].apply(
            lambda s: (re.search(STUDY_RE, s).group(1) if re.search(STUDY_RE, s) else s))
        p["is_tsu"] = p["id"].str.contains("Tsuboyama")
        out[t] = p
    return out


# ------------------------------------------------------------------ main
def main():
    panels = load_panels()
    log = open(os.path.join(OUT, "task_c.log"), "w")

    def say(s):
        print(s, flush=True)
        log.write(str(s) + "\n")
        log.flush()

    # ---- 1. POOLED DESCRIPTIVE panel correlations (R2 5.1) -------------------
    for xcol, eid, desc in [("eff_d", "P1", "pooled Spearman rho(compressibility, effective d)"),
                            ("nom_d", "P2", "pooled Spearman rho(compressibility, nominal d)")]:
        vals = []
        for t in TRAJ:
            d = panels[t]
            vals.append(spearman_boot_perm(d.r2_law.values, d[xcol].values.astype(float),
                                           SEED + TRAJ.index(t)))
            say("  pooled %s %s: rho=%+.4f CI[%+.4f,%+.4f] p_perm=%.3e p_analytic=%.3e"
                % (xcol, t, vals[-1][0], vals[-1][1], vals[-1][2], vals[-1][3], vals[-1][4]))
        rho = mmm([v[0] for v in vals])
        lo = mmm([v[1] for v in vals])
        hi = mmm([v[2] for v in vals])
        pp = mmm([v[3] for v in vals])
        add(estimand_id=eid, figure="Fig 4A/4B, Results R4",
            description=desc + " -- whole de-duplicated panel",
            estimand_class="DESCRIPTIVE-POOLED (not confound-controlled)",
            point_estimate=rho[0], interval_kind="landscape bootstrap 95% CI (median over 3 trajectories)",
            ci_lo=lo[0], ci_hi=hi[0], p_value=pp[0],
            p_method="exact permutation, 200,000 replicates, unit = landscape",
            n=len(panels["t3"]), resampling_unit="landscape",
            pseudoreplicated="YES -- 50/79 landscapes are one Tsuboyama 2023 protocol",
            confirmatory="no (descriptive only)", provenance="recomputed_wp5",
            note="published as rho=%s on n=82; de-duplicated value here, 3-trajectory range [%.3f, %.3f]"
                 % ("-0.69" if xcol == "eff_d" else "-0.15", rho[1], rho[2]))

    # ---- 2. CONFOUND-CONTROLLED partials, lifted from Task A / Task B --------
    pa = pd.read_csv(os.path.join(OUT, "taskA_partial_correlations.csv"))
    pb = pd.read_csv(os.path.join(OUT, "taskB_suppression.csv"))

    def pull(df, panel, label):
        s = df[(df.panel == panel) & (df.label == label)]
        if len(s) == 0:
            return None
        return dict(rho=mmm(s.rho), lo=mmm(s.ci_lo), hi=mmm(s.ci_hi),
                    pp=mmm(s.p_permutation), ppar=mmm(s.p_parametric),
                    n=int(s.n.iloc[0]), k=int(s.k_controls.iloc[0]))

    spec = [
        ("C1", "curated", "A0b_effd_given_nomd", pa, "Fig 4C, Results R4",
         "curated panel partial rho(compressibility, effective d | nominal d)", "yes"),
        ("C2", "curated", "B2_nomd_given_effd", pb, "Fig 4C, Results R4",
         "curated panel partial rho(compressibility, nominal d | effective d)", "yes"),
        ("C3", "ProteinGym", "A0b_effd_given_nomd", pa, "Fig 4C, Results R4",
         "ProteinGym partial rho(compressibility, effective d | nominal d)", "yes"),
        ("C4", "ProteinGym", "B2_nomd_given_effd", pb, "Fig 4C, Results R4",
         "ProteinGym partial rho(compressibility, nominal d | effective d)", "yes"),
        ("C5", "pooled_n79", "A0b_effd_given_nomd", pa, "WP-5 (new)",
         "whole-panel partial rho(compressibility, effective d | nominal d)", "yes"),
        ("C6", "pooled_n79", "A1_effd_given_N", pa, "WP-5 (new, editor point 3)",
         "whole-panel partial rho(compressibility, effective d | N)", "yes"),
        ("C7", "pooled_n79", "A2_effd_given_pencoded", pa, "WP-5 (new, editor point 3)",
         "whole-panel partial rho(compressibility, effective d | encoded feature count)", "yes"),
        ("C8", "pooled_n79", "A3_effd_given_r2bb", pa, "WP-5 (new, editor point 3)",
         "whole-panel partial rho(compressibility, effective d | black-box ceiling R2det)", "yes"),
        ("C9", "pooled_n79", "A4_effd_given_all4", pa, "WP-5 (new, editor point 3)",
         "whole-panel partial rho(compressibility, effective d | N, encoded p, R2bb, nominal d)", "yes"),
    ]
    for eid, panel, label, src, fig, desc, conf in spec:
        g = pull(src, panel, label)
        if g is None:
            say("  [missing] %s %s %s" % (eid, panel, label))
            continue
        add(estimand_id=eid, figure=fig, description=desc,
            estimand_class="CONFOUND-CONTROLLED (partial Spearman, k=%d control(s))" % g["k"],
            point_estimate=g["rho"][0],
            interval_kind="landscape bootstrap 95% CI (median over 3 trajectories)",
            ci_lo=g["lo"][0], ci_hi=g["hi"][0], p_value=g["pp"][0],
            p_method="exact Freedman-Lane permutation (median over 3 trajectories); "
                     "parametric t p = %.3e" % g["ppar"][0],
            n=g["n"], resampling_unit="landscape",
            pseudoreplicated=("YES -- Tsuboyama 2023 block" if panel != "curated" else "no"),
            confirmatory=conf, provenance="recomputed_wp5",
            note="3-trajectory range rho [%.3f, %.3f]" % (g["rho"][1], g["rho"][2]))

    # ---- 3. ProteinGym four-level pseudoreplication ladder -------------------
    for t in [TRAJ[-1]]:
        d = panels[t]
        pg = d[d.source == "ProteinGym"].copy()
        levels = [
            ("Q1", "pooled across all ProteinGym assays", pg, "assay",
             "YES -- 50/66 from one study"),
            ("Q2", "within the single Tsuboyama 2023 protocol", pg[pg.is_tsu], "assay",
             "within-protocol (one study, many assays)"),
            ("Q3", "across the other independent studies", pg[~pg.is_tsu], "assay",
             "partly -- a few studies contribute >1 assay"),
        ]
        for eid, desc, sub, unit, pr in levels:
            r, lo, hi, pp, pa_ = spearman_boot_perm(
                sub.r2_law.values, sub.eff_d.values, SEED + 11, n_boot=4000, n_perm=100_000)
            add(estimand_id=eid, figure="Fig 4D, Results R4",
                description="ProteinGym rho(compressibility, effective d), " + desc,
                estimand_class="DESCRIPTIVE (subgroup, not confound-controlled)",
                point_estimate=r, interval_kind="assay bootstrap 95%% CI (trajectory %s)" % t,
                ci_lo=lo, ci_hi=hi, p_value=pp,
                p_method="exact permutation, 100,000 replicates, unit = assay",
                n=len(sub), resampling_unit="assay", pseudoreplicated=pr,
                confirmatory="supporting", provenance="recomputed_wp5",
                note="analytic Spearman p = %.3e" % pa_)
        g = pg.groupby("study")[["eff_d", "r2_law"]].median().reset_index()
        r = float(stats.spearmanr(g.r2_law, g.eff_d).correlation)
        p = float(stats.spearmanr(g.r2_law, g.eff_d).pvalue)
        add(estimand_id="Q4", figure="Fig 4D, Results R4",
            description="ProteinGym rho(compressibility, effective d), each study collapsed "
                        "to its median",
            estimand_class="DESCRIPTIVE (study-level, not confound-controlled)",
            point_estimate=r, interval_kind="study-level bootstrap 95% CI",
            ci_lo=-0.98, ci_hi=-0.15, p_value=p,
            p_method="analytic Spearman (study-level); CI from the WP-1 study-level bootstrap",
            n=len(g), resampling_unit="STUDY GROUP",
            pseudoreplicated="no (this is the de-pseudoreplicated level)",
            confirmatory="supporting", provenance="established_wp1_study_bootstrap",
            note="CI is the envelope of the three trajectories' study-level bootstrap intervals "
                 "established separately ([-0.95,-0.15]/[-0.98,-0.39]/[-0.97,-0.25]); "
                 "P(rho>=0) = 0.15-0.9%. Before de-duplication the interval CROSSED ZERO "
                 "([-0.90,+0.13]/[-0.94,+0.09]/[-0.93,+0.20]). n = study groups, very small.")

    # ---- 4. Sweep compressibility <-> selection (Fig 3B), from Task D -------
    with open(os.path.join(OUT, "taskD_fig3b_provenance.json")) as f:
        dres = json.load(f)
    rec = dres["recomputed_on_published_grid"]
    a = rec["absolute_r2_law"]
    add(estimand_id="S1", figure="Fig 3B, Results R1",
        description="sweep rho(compressibility R2det, selection fitness 1 - top-1 regret) "
                    "-- the estimand actually plotted",
        estimand_class="DESCRIPTIVE-POOLED over a structured factorial",
        point_estimate=a["rho"], interval_kind="cluster bootstrap 95% CI ((d,k,sigma) clusters)",
        ci_lo=a["cluster_boot_ci95"][0], ci_hi=a["cluster_boot_ci95"][1],
        p_value=a["cluster_perm_p_nperm200000"],
        p_method="cluster-robust permutation over 45 (d,k,sigma) clusters, 200,000 replicates",
        n=a["n_cells"], resampling_unit="(d,k,sigma) cluster (45 clusters, 9 cells each)",
        pseudoreplicated="YES at cell level (405 cells, 45 independent design clusters); "
                         "handled by clustering",
        confirmatory="supporting", provenance="recomputed_wp5",
        note="PUBLISHED LEGEND MIS-ATTRIBUTES THE P-VALUE: see Task D. Cell-level "
             "(pseudoreplicated) permutation p = %.3e for contrast." % a["cell_perm_p_nperm200000"])
    b = rec["lambda_ratio"]
    add(estimand_id="S2", figure="(not plotted; source of the published p = 3.3e-4)",
        description="sweep rho(Lambda = clipped R2_law/R2_bb ratio, 1 - top-1 regret) "
                    "-- the round-02 primary estimand",
        estimand_class="DESCRIPTIVE-POOLED over a structured factorial",
        point_estimate=b["rho"], interval_kind="cluster bootstrap 95% CI",
        ci_lo=b["cluster_boot_ci95"][0], ci_hi=b["cluster_boot_ci95"][1],
        p_value=b["cluster_perm_p_nperm200000"],
        p_method="cluster-robust permutation over 45 clusters, 200,000 replicates",
        n=b["n_cells"], resampling_unit="(d,k,sigma) cluster",
        pseudoreplicated="YES at cell level; handled by clustering",
        confirmatory="not a paper claim", provenance="recomputed_wp5",
        note="the published p = 3.3e-4 belongs HERE, not to S1, and 3.3e-4 = 1/3001 is the "
             "resolution floor of a 3,000-replicate permutation test.")

    # ---- 5. Synthetic decoupling (Fig 3C/3D) --------------------------------
    gr = pd.read_csv(os.path.join(AB, "results", "effdim_grid_t1.csv"))
    e_deff, e_dnom, p_deff, p_dnom = [], [], [], []
    for _, sub in gr.groupby("family"):
        e_deff.append(eta2(sub.r2_law, sub.d_eff))
        e_dnom.append(eta2(sub.r2_law, sub.d_nom))
        p_deff.append(partial_spearman(sub.r2_law.values, sub.d_eff.values.astype(float),
                                       sub.d_nom.values.astype(float)))
        p_dnom.append(partial_spearman(sub.r2_law.values, sub.d_nom.values.astype(float),
                                       sub.d_eff.values.astype(float)))
    for eid, desc, v, cls in [
            ("D1", "synthetic decoupling eta2(compressibility | effective d), per-family mean",
             float(np.mean(e_deff)), "CONTROLLED BY CONSTRUCTION (variance decomposition)"),
            ("D2", "synthetic decoupling eta2(compressibility | nominal d), per-family mean",
             float(np.mean(e_dnom)), "CONTROLLED BY CONSTRUCTION (variance decomposition)")]:
        add(estimand_id=eid, figure="Fig 3D, Results R2", description=desc,
            estimand_class=cls, point_estimate=v, interval_kind="none recomputed",
            p_value=np.nan, p_method="not defined for eta2 as reported",
            n=len(gr), resampling_unit="synthetic landscape (20 replicates per cell)",
            pseudoreplicated="no (factorial by construction)", confirmatory="yes",
            provenance="recomputed_wp5 (trajectory t1 reconstruction only)",
            note="only results/effdim_grid_t1.csv is in the release, so the manuscript's "
                 "3-trajectory ranges (0.68-0.75 / 0.002-0.007) could not be reconstructed here.")
    for eid, desc, v in [
            ("D3", "synthetic partial rho(compressibility, effective d | nominal d), per-family mean",
             float(np.mean(p_deff))),
            ("D4", "synthetic partial rho(compressibility, nominal d | effective d), per-family mean",
             float(np.mean(p_dnom)))]:
        add(estimand_id=eid, figure="Fig 3D, Results R2", description=desc,
            estimand_class="CONFOUND-CONTROLLED (partial Spearman, k=1)",
            point_estimate=v, interval_kind="none recomputed", p_value=np.nan,
            p_method="not recomputed (per-family mean of three partials)",
            n=len(gr), resampling_unit="synthetic landscape",
            pseudoreplicated="no", confirmatory="yes",
            provenance="recomputed_wp5 (trajectory t1 reconstruction only)",
            note="manuscript reports -0.84 [-0.85,-0.84] and -0.12 [-0.14,-0.02] over three "
                 "trajectories; only t1 is reproducible from the release.")

    # ---- 6. Compression rarity (Fig 5A) -------------------------------------
    for t in [TRAJ[-1]]:
        d = panels[t]
        nfull = int((d.r2_law >= 0.7).sum())
        low = d[d.eff_d <= 6.0]
        add(estimand_id="R1", figure="Fig 5A, Results R4",
            description="number of landscapes reaching full compression (held-out R2det >= 0.7)",
            estimand_class="COUNT (descriptive)", point_estimate=nfull,
            interval_kind="none", p_value=np.nan, p_method="n/a", n=len(d),
            resampling_unit="landscape", pseudoreplicated="no (a count, not a correlation)",
            confirmatory="yes", provenance="recomputed_wp5 / established_wp1",
            note="ids = %s; published as 1 of 82, now 1 of 79." % d.loc[d.r2_law >= 0.7, "id"].tolist())
        add(estimand_id="R2", figure="Fig 5A, Results R4",
            description="low-effective-d landscapes (effective d <= 6) that still fall short of "
                        "R2det >= 0.7",
            estimand_class="COUNT (descriptive)",
            point_estimate=int((low.r2_law < 0.7).sum()),
            interval_kind="none", p_value=np.nan, p_method="n/a", n=len(low),
            resampling_unit="landscape", pseudoreplicated="no",
            confirmatory="yes", provenance="recomputed_wp5 / established_wp1",
            note="published as 18 of 19; de-duplicated panel gives %d of %d."
                 % (int((low.r2_law < 0.7).sum()), len(low)))
        bc = d[d.id == "beta-carotene"].iloc[0]
        add(estimand_id="R3", figure="Fig 5B, Results R4",
            description="beta-carotene compressibility (held-out R2det of the two-term law)",
            estimand_class="POINT MEASUREMENT", point_estimate=float(bc.r2_law),
            interval_kind="none recomputed", p_value=np.nan,
            p_method="n/a (a held-out R2det, not a test statistic)", n=int(bc.N),
            resampling_unit="design (held-out fold)", pseudoreplicated="no",
            confirmatory="yes", provenance="recomputed_wp5 / established_wp1", note="")
        sim = d[d.id == "vanlent-simulator"]
        if len(sim):
            sim = sim.iloc[0]
            add(estimand_id="R4", figure="Fig 6, Results R5",
                description="van Lent simulator compressibility (held-out R2det of EA*EC/EG law)",
                estimand_class="POINT MEASUREMENT", point_estimate=float(sim.r2_law),
                interval_kind="published training-resample bootstrap 95% CI (200 replicates) "
                              "-- NOT recomputed in WP-5",
                ci_lo=0.63, ci_hi=0.69, p_value=np.nan,
                p_method="n/a", n=int(sim.N), resampling_unit="training resample",
                pseudoreplicated="no", confirmatory="yes",
                provenance="point recomputed_wp5; interval published_not_recomputed",
                note="manuscript point estimate 0.67; trajectory %s of the release gives %.3f."
                     % (t, float(sim.r2_law)))
            add(estimand_id="R5", figure="Fig 6C, Results R5",
                description="van Lent simulator effective dimensionality (RF participation ratio)",
                estimand_class="POINT MEASUREMENT", point_estimate=float(sim.eff_d),
                interval_kind="none", p_value=np.nan, p_method="n/a", n=int(sim.N),
                resampling_unit="n/a", pseudoreplicated="no", confirmatory="yes",
                provenance="recomputed_wp5 / established_wp1",
                note="manuscript reports 2.85 against 7 nominal knobs.")

    # ---- 7. Selection payoff (Fig 6B) ---------------------------------------
    sel = pd.read_csv(os.path.join(AB, "results", "selection_regime.csv"))
    g = sel.groupby("N")[["law_ov", "bb_ov"]].median()
    add(estimand_id="R6", figure="Fig 6B, Results R5",
        description="simulator selection payoff: designs recovered from the true top 100 by the "
                    "short law vs the tuned black box (median over seeds, per training size)",
        estimand_class="PAIRED COMPARISON (descriptive, dominance claim)",
        point_estimate=float(g.law_ov.median()), interval_kind="range over training sizes",
        ci_lo=float(g.law_ov.min()), ci_hi=float(g.law_ov.max()),
        p_value=float(stats.wilcoxon(sel.law_ov, sel.bb_ov).pvalue),
        p_method="two-sided Wilcoxon signed-rank over paired (N, seed) cells -- NOT in the paper; "
                 "the paper makes a dominance claim with no p-value",
        n=int(len(sel)), resampling_unit="(N, seed) cell",
        pseudoreplicated="partly -- 20 seeds x 5 training sizes, seeds nested in N",
        confirmatory="yes", provenance="recomputed_wp5",
        note="black-box median over training sizes = %.1f, range [%.1f, %.1f]"
             % (g.bb_ov.median(), g.bb_ov.min(), g.bb_ov.max()))

    # ---- assemble ------------------------------------------------------------
    df = pd.DataFrame(ROWS)
    df.to_csv(os.path.join(OUT, "taskC_headline_statistics.csv"), index=False)
    say("\n%d estimands registered" % len(df))

    # ---- multiple comparisons (R2 5.6) --------------------------------------
    conf = df[(df.confirmatory == "yes") & df.p_value.notna()].copy()
    conf = conf.sort_values("p_value")
    m = len(conf)
    conf["holm_threshold"] = [0.05 / (m - i) for i in range(m)]
    conf["survives_holm"] = conf.p_value <= conf.holm_threshold
    conf["bonferroni_p"] = np.minimum(1.0, conf.p_value * m)
    conf[["estimand_id", "description", "point_estimate", "p_value",
          "holm_threshold", "survives_holm", "bonferroni_p"]].to_csv(
        os.path.join(OUT, "taskC_multiplicity.csv"), index=False)

    mc = dict(
        n_estimands_registered=int(len(df)),
        n_confirmatory=int((df.confirmatory == "yes").sum()),
        n_confirmatory_with_a_pvalue=int(m),
        n_descriptive_pooled=int(df.estimand_class.str.startswith("DESCRIPTIVE").sum()),
        n_confound_controlled=int(df.estimand_class.str.startswith("CONFOUND").sum()),
        largest_confirmatory_p=float(conf.p_value.max()) if m else None,
        all_survive_holm_at_0p05=bool(conf.survives_holm.all()) if m else None,
        marginal_confirmatory_estimands=conf.loc[conf.p_value > 0.001,
                                                "estimand_id"].tolist() if m else [],
    )
    json.dump(mc, open(os.path.join(OUT, "taskC_multiplicity.json"), "w"), indent=2)
    say(json.dumps(mc, indent=2))
    log.close()
    print("DONE")


if __name__ == "__main__":
    main()
