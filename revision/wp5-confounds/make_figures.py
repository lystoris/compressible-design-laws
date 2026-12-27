#!/usr/bin/env python3
"""WP-5 figures: the Task B suppression diagnostic (SI figure).

(a) eff_d vs nom_d on the panel -- the strong positive correlation that makes
    conditioning on eff_d turn residual nom_d into a redundancy axis.
(b) residual-on-residual scatter: resid(rank r2_law | rank eff_d) against
    resid(rank nom_d | rank eff_d). The slope IS the published +0.55 / +0.34.
(c) compressibility against the redundancy index eff_d / nom_d.
(d) within-stratum view: rho(r2_law, nom_d) and rho(r2_law, eff_d/nom_d) inside
    effective-d quartiles.

Run:  OMP_NUM_THREADS=1 /usr/bin/python3 <this file>
"""
from __future__ import annotations
import os

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# Paths resolve from this file's location, so the script runs from any checkout.
# REVROOT is revision/ (this subtree); REPO is the repository root.
_HERE = os.path.dirname(os.path.abspath(__file__))
REVROOT = os.path.dirname(_HERE)
REPO = os.path.dirname(REVROOT)
OUT = os.path.join(REVROOT, "wp5-confounds")
TRAJ = "t3"

sc = pd.read_csv(os.path.join(OUT, "taskB_residual_scatter_%s.csv" % TRAJ))
st = pd.read_csv(os.path.join(OUT, "taskB_effd_strata.csv"))
st = st[st.traj == TRAJ]

COL = {"curated": "#c44e52", "ProteinGym": "#4c72b0"}
fig, ax = plt.subplots(2, 2, figsize=(11, 9))

# (a) eff_d vs nom_d
a = ax[0, 0]
for s, g in sc.groupby("source"):
    a.scatter(g.nom_d, g.eff_d, s=28, alpha=.75, label=s, color=COL[s], edgecolor="none")
lim = [1, max(sc.nom_d.max(), sc.eff_d.max()) * 1.2]
a.plot(lim, lim, ls="--", c="gray", lw=1, label="eff_d = nom_d")
a.set_xscale("log")
a.set_yscale("log")
a.set_xlabel("nominal dimensionality")
a.set_ylabel("effective dimensionality")
r = stats.spearmanr(sc.eff_d, sc.nom_d)
a.set_title("(a) the two axes are strongly positively correlated\n"
            "Spearman rho = %+.3f (p = %.1e, n = %d)" % (r.correlation, r.pvalue, len(sc)))
a.legend(fontsize=8)
a.grid(alpha=.3)

# (b) residual-on-residual
a = ax[0, 1]
x = sc.resid_rank_nomd_given_effd.values
y = sc.resid_rank_r2law_given_effd.values
for s, g in sc.groupby("source"):
    a.scatter(g.resid_rank_nomd_given_effd, g.resid_rank_r2law_given_effd,
              s=28, alpha=.75, label=s, color=COL[s], edgecolor="none")
b1, b0 = np.polyfit(x, y, 1)
xs = np.linspace(x.min(), x.max(), 50)
a.plot(xs, b0 + b1 * xs, c="k", lw=1.6)
a.axhline(0, c="gray", lw=.7)
a.axvline(0, c="gray", lw=.7)
a.set_xlabel("residual rank(nominal d)  |  rank(effective d)\n"
             "right = more knobs than its effective d implies = REDUNDANT", fontsize=9)
a.set_ylabel("residual rank(compressibility) | rank(effective d)")
a.set_title("(b) the positive partial correlation, drawn\n"
            "Pearson r of residuals = %+.3f (= the partial rho)"
            % np.corrcoef(x, y)[0, 1], fontsize=11)
a.legend(fontsize=8)
a.grid(alpha=.3)

# (c) redundancy index
a = ax[1, 0]
for s, g in sc.groupby("source"):
    a.scatter(g.redundancy, g.r2_law, s=28, alpha=.75, label=s, color=COL[s],
              edgecolor="none")
a.set_xlabel("redundancy index  effective d / nominal d\n"
             "(left = most knobs inert; right = nearly every knob governs)")
a.set_ylabel("compressibility (held-out $R^2_{det}$)")
r = stats.spearmanr(sc.r2_law, sc.redundancy)
a.set_title("(c) redundancy, not knob count, is what helps\n"
            "Spearman rho = %+.3f (p = %.1e)" % (r.correlation, r.pvalue))
a.legend(fontsize=8)
a.grid(alpha=.3)

# (d) strata
a = ax[1, 1]
idx = np.arange(len(st))
a.bar(idx - .2, st.rho_r2law_nomd, width=.4, label=r"$\rho$(compressibility, nominal d)",
      color="#55a868")
a.bar(idx + .2, st.rho_r2law_redundancy, width=.4,
      label=r"$\rho$(compressibility, eff d / nom d)", color="#8172b3")
a.axhline(0, c="k", lw=.8)
a.set_xticks(idx)
a.set_xticklabels(["%s\neff d %.1f-%.1f\n(n=%d)" % (b, lo, hi, n) for b, lo, hi, n in
                   zip(st.effd_bin, st.effd_lo, st.effd_hi, st.n)], fontsize=8)
a.set_ylabel("Spearman rho within the stratum")
a.set_title("(d) inside narrow effective-d strata:\nmore redundancy means MORE compressible",
            fontsize=11)
a.legend(fontsize=8)
a.grid(alpha=.3, axis="y")

fig.suptitle("WP-5 Task B: why partial rho(compressibility, nominal d | effective d) is POSITIVE\n"
             "de-duplicated panel, n = %d landscapes, trajectory %s" % (len(sc), TRAJ),
             fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUT, "figS_wp5_suppression.png"), dpi=200)
print("wrote figS_wp5_suppression.png")

# ---- Task A: attenuation ladder -------------------------------------------------
pa = pd.read_csv(os.path.join(OUT, "taskA_partial_correlations.csv"))
order = ["A0_raw_effd", "A1_effd_given_N", "A2_effd_given_pencoded",
         "A0b_effd_given_nomd", "A3_effd_given_r2bb", "A5_effd_given_all3",
         "A4_effd_given_all4"]
labels = ["raw\n(no control)", "| N", "| encoded\nfeature count", "| nominal d",
          "| black-box\nceiling", "| N, p, ceiling", "| all four"]
fig2, axes = plt.subplots(1, 3, figsize=(13, 4.4), sharey=True)
for a, panel, nn in zip(axes, ["pooled_n79", "ProteinGym", "curated"], [79, 66, 13]):
    sub = pa[pa.panel == panel]
    xs, ys, lo, hi = [], [], [], []
    for i, lab in enumerate(order):
        s = sub[sub.label == lab]
        if len(s) == 0:
            continue
        xs.append(i)
        ys.append(s.rho.median())
        lo.append(s.ci_lo.median())
        hi.append(s.ci_hi.median())
    ys = np.array(ys)
    a.errorbar(xs, ys, yerr=[ys - np.array(lo), np.array(hi) - ys], fmt="o-",
               capsize=4, color="#4c72b0", lw=1.5)
    a.axhline(0, c="k", lw=.9)
    a.set_xticks(range(len(order)))
    a.set_xticklabels(labels, fontsize=7.5, rotation=45, ha="right")
    a.set_title("%s (n = %d)" % (panel, nn))
    a.grid(alpha=.3)
axes[0].set_ylabel(r"partial Spearman $\rho$(compressibility, effective d)")
fig2.suptitle("WP-5 Task A: effect of controlling for sample size, encoded feature count and "
              "overall predictability\n(median over three trajectories; bars = landscape "
              "bootstrap 95% CI)", fontsize=12)
fig2.tight_layout(rect=[0, 0, 1, 0.88])
fig2.savefig(os.path.join(OUT, "figS_wp5_taskA_ladder.png"), dpi=200)
print("wrote figS_wp5_taskA_ladder.png")
