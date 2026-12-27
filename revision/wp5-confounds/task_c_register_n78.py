"""Rebuild the confirmatory headline-statistics register on the FINAL panel.

Why: taskC_headline_statistics.csv was computed on the pre-audit panel
(n = 79, curated n = 13, smanski-nif included). Every confirmatory
confound-controlled estimand in it (C1-C9) therefore disagrees with the
numbers the revised manuscript reports, and the Holm-Bonferroni conclusion
drawn from it is about the wrong set of p-values.

This recomputes C1-C9 from taskA_partial_correlations_n78.csv using the
paper's reporting convention (median across the three trajectories for the
point estimate; widest interval; worst p for a positive claim) and redoes
the Holm-Bonferroni correction over the confirmatory family.

The synthetic estimands (D1-D4) and the point measurements (R1-R6) are not
recomputed here: D is synthetic and unaffected by the panel audit, and the
R counts were verified directly against population_after_*.csv.
"""
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
A = pd.read_csv(os.path.join(HERE, "taskA_partial_correlations_n78.csv"))

# (id, panel, ladder label, description)
SPEC = [
    ("C1", "curated",    "A0b_effd_given_nomd",
     "curated panel partial rho(compressibility, effective d | nominal d)"),
    ("C2", "curated",    "A7_nomd_given_effd",
     "curated panel partial rho(compressibility, nominal d | effective d)"),
    ("C3", "ProteinGym", "A0b_effd_given_nomd",
     "ProteinGym partial rho(compressibility, effective d | nominal d)"),
    ("C4", "ProteinGym", "A7_nomd_given_effd",
     "ProteinGym partial rho(compressibility, nominal d | effective d)"),
    ("C5", "pooled_n78", "A0b_effd_given_nomd",
     "whole-panel partial rho(compressibility, effective d | nominal d)"),
    ("C6", "pooled_n78", "A1_effd_given_N",
     "whole-panel partial rho(compressibility, effective d | N)"),
    ("C7", "pooled_n78", "A2_effd_given_pencoded",
     "whole-panel partial rho(compressibility, effective d | encoded feature count)"),
    ("C8", "pooled_n78", "A3_effd_given_r2bb",
     "whole-panel partial rho(compressibility, effective d | black-box ceiling R2det)"),
    ("C9", "pooled_n78", "A4_effd_given_all4",
     "whole-panel partial rho(compressibility, effective d | N, encoded p, R2bb, nominal d)"),
]

rows = []
for eid, panel, label, desc in SPEC:
    g = A[(A.panel == panel) & (A.label == label)]
    assert len(g) == 3, (eid, panel, label, len(g))
    # positive claim -> report the worst (largest) p across trajectories
    rows.append(dict(
        estimand_id=eid, panel=panel, description=desc, n=int(g.n.iloc[0]),
        k_controls=int(g.k_controls.iloc[0]),
        rho_median=float(np.median(g.rho)),
        rho_min=float(g.rho.min()), rho_max=float(g.rho.max()),
        ci_lo_widest=float(g.ci_lo.min()), ci_hi_widest=float(g.ci_hi.max()),
        p_parametric_worst=float(g.p_parametric.max()),
        p_permutation_worst=float(g.p_permutation.max()),
    ))
reg = pd.DataFrame(rows)

# Holm-Bonferroni over the confirmatory family, on the worst-case permutation p.
m = len(reg)
order = np.argsort(reg.p_permutation_worst.values)
crit = np.empty(m)
survives = np.empty(m, bool)
running = True
for rank, i in enumerate(order):
    c = 0.05 / (m - rank)
    crit[i] = c
    running = running and (reg.p_permutation_worst.values[i] <= c)
    survives[i] = running
reg["holm_rank"] = np.argsort(order) + 1
reg["holm_threshold"] = crit
reg["survives_holm"] = survives
reg.to_csv(os.path.join(HERE, "taskC_headline_statistics_n78.csv"), index=False)

print("=" * 108)
print("CONFIRMATORY REGISTER, FINAL PANEL (n = 78; curated n = 12; ProteinGym n = 66)")
print("Holm-Bonferroni over %d confirmatory estimands, worst-case permutation p" % m)
print("=" * 108)
print("%-4s %-11s %4s %3s %9s %-20s %11s %11s %-9s"
      % ("id", "panel", "n", "k", "rho_med", "widest 95% CI", "worst p", "holm thr", "survives"))
for _, r in reg.sort_values("p_permutation_worst").iterrows():
    print("%-4s %-11s %4d %3d %+9.3f  [%+.3f, %+.3f]  %11.2e %11.2e  %-9s"
          % (r.estimand_id, r.panel, r.n, r.k_controls, r.rho_median,
             r.ci_lo_widest, r.ci_hi_widest, r.p_permutation_worst,
             r.holm_threshold, "YES" if r.survives_holm else "NO"))
print()
ns = reg[~reg.survives_holm]
print("survive: %d of %d" % (int(reg.survives_holm.sum()), m))
if len(ns):
    print("do NOT survive:")
    for _, r in ns.iterrows():
        print("   %s  (%s, uncorrected worst p = %.4f)  %s"
              % (r.estimand_id, r.panel, r.p_permutation_worst, r.description))
surv = reg[reg.survives_holm].sort_values("p_permutation_worst")
print("largest surviving uncorrected p: %.4g (%s)"
      % (surv.p_permutation_worst.max(),
         surv.loc[surv.p_permutation_worst.idxmax(), "estimand_id"]))
json.dump({r.estimand_id: dict(rho=r.rho_median, ci=[r.ci_lo_widest, r.ci_hi_widest],
                               p=r.p_permutation_worst, n=int(r.n),
                               survives_holm=bool(r.survives_holm))
           for _, r in reg.iterrows()},
          open(os.path.join(HERE, "taskC_register_n78.json"), "w"), indent=2)
