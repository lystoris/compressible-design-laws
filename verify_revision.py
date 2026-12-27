#!/usr/bin/env python3
"""verify_revision.py -- headline-number gate for the REVISED manuscript.

`verify.py` checks the original submission's canon (13 curated datasets + 69
ProteinGym assays = 82 landscapes) against `results/`. The revised manuscript
analyses a different panel -- 12 curated + 66 ProteinGym = 78 landscapes, after
the de-duplication in `revision/wp1-panel-reconciliation/` and the exclusions in
`revision/wp2-pilot-validation/` -- so several of `verify.py`'s targets are no
longer the numbers the paper reports. This script is the gate for the revised
numbers: it recomputes each one from the artefacts in `revision/` and compares it
to the value printed in the manuscript.

Targets are the printed values. A check passes when the artefact reproduces the
printed number to the stated tolerance, so a silent drift between text and data
fails here rather than in review.

What this gate does and does not establish
------------------------------------------
It establishes that every headline number in the revised manuscript is present
in, and recomputable from, the deposited artefacts. It does NOT re-run the
searches that produced those artefacts: that is `revision/*/`'s own scripts,
which need `make data` and hours of compute. See REPRODUCING.md section 4.

Run: /usr/bin/python3 verify_revision.py
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd

# run from a bare checkout, with no install step
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

HERE = os.path.dirname(os.path.abspath(__file__))
REV = os.path.join(HERE, "revision")
RESULTS = os.path.join(HERE, "results")
FIGD = os.path.join(REV, "figure-data")

# (claim, got, expected, tol, status, source artefact). revision/build_claim_map.py
# reads these, so the claim-to-artefact map cannot drift from the gate.
rows: list[tuple[str, str, str, str, str, str]] = []


def check(claim, got, expected, tol=None, source=""):
    """Record one check. tol=None means an exact/string comparison."""
    if tol is None:
        ok = str(got) == str(expected)
        g, e = str(got), str(expected)
    else:
        ok = abs(float(got) - float(expected)) <= tol
        g, e = "%.4f" % float(got), "%.4f" % float(expected)
    rows.append((claim, g, e, "-" if tol is None else "%.4g" % tol,
                 "PASS" if ok else "FAIL", source))
    return ok


def rd(*parts):
    return pd.read_csv(os.path.join(*parts))


# --------------------------------------------------------------------------
# The audited 78-landscape panel.
# Defined by the estimator file minus smanski-nif. Selecting the panel any other
# way (for instance by the bootstrap file's own row set) silently analyses a
# different 78 landscapes.
# --------------------------------------------------------------------------
EST_ALL = rd(REV, "wp3-second-estimator", "per_landscape_estimators.csv")
AUDITED = set(EST_ALL.loc[EST_ALL.id != "smanski-nif", "id"])
check("audited panel size", len(AUDITED), 78, source="per_landscape_estimators.csv")
EST = EST_ALL[EST_ALL.id.isin(AUDITED)].reset_index(drop=True)

A78 = rd(REV, "wp5-confounds", "taskA_partial_correlations_n78.csv")
BOOT_ALL = rd(REV, "wp3-second-estimator", "bootstrap_ci_rf30.csv")
BOOT = BOOT_ALL[BOOT_ALL.id.isin(AUDITED)].reset_index(drop=True)
REG = rd(REV, "wp5-confounds", "taskC_headline_statistics_n78.csv")


def ladder(panel, label, field="rho", how="median"):
    g = A78[(A78.panel == panel) & (A78.label == label)]
    assert len(g) == 3, (panel, label, len(g))
    return {"median": np.median, "min": np.min, "max": np.max}[how](g[field].values)


# --- 1. The population relationship (Results, "The relationship holds...") --
S = "revision/wp5-confounds/taskA_partial_correlations_n78.csv"
check("pooled partial rho(compressibility, effective d)",
      ladder("pooled_n78", "A0_raw_effd"), -0.736, 0.0015, S)
check("pooled partial rho, trajectory minimum",
      ladder("pooled_n78", "A0_raw_effd", how="min"), -0.763, 0.0015, S)
check("pooled partial rho, widest CI lower bound",
      ladder("pooled_n78", "A0_raw_effd", "ci_lo", "min"), -0.890, 0.006, S)
check("pooled rho(compressibility, nominal d), raw",
      ladder("pooled_n78", "A6_raw_nomd"), -0.159, 0.0015, S)
check("nominal d partial on effective d (suppression)",
      ladder("pooled_n78", "A7_nomd_given_effd"), 0.363, 0.0015, S)
check("suppression partial, widest CI lower bound",
      ladder("pooled_n78", "A7_nomd_given_effd", "ci_lo", "min"), 0.180, 0.012, S)
check("curated panel rho, raw", ladder("curated", "A0_raw_effd"), -0.441, 0.0015, S)
check("curated panel partial rho | nominal d",
      ladder("curated", "A0b_effd_given_nomd"), -0.670, 0.0015, S)
check("curated panel partial rho | black-box ceiling",
      ladder("curated", "A3_effd_given_r2bb"), -0.158, 0.0015, S)

# --- 2. Uncertainty: the design-resampling bootstrap ----------------------
S = "revision/wp3-second-estimator/bootstrap_ci_rf30.csv"
check("bootstrap median relative CI width (%)",
      100 * BOOT.ci_width_rel.median(), 24.4, 0.06, S)
iu = np.triu_indices(len(BOOT), 1)
lo, hi = BOOT.ci_lo.values, BOOT.ci_hi.values
disjoint = int(((hi[iu[0]] < lo[iu[1]]) | (hi[iu[1]] < lo[iu[0]])).sum())
check("landscape pairs with non-overlapping CIs", disjoint, 2435, 0.5, S)
check("non-overlapping pairs (%)", 100 * disjoint / len(iu[0]), 81.1, 0.06, S)
check("landscapes where design resampling dominates trajectory spread",
      int((BOOT.ci_over_traj_range > 1).sum()), 73, 0.5, S)

# --- 3. Change of estimator ----------------------------------------------
check("Sobol surrogate median held-out R2det",
      EST.sobol_surrogate_r2_holdout.median(), 0.375, 0.0015,
      "revision/wp3-second-estimator/per_landscape_estimators.csv")

# --- 4. The confirmatory register (Holm-Bonferroni across nine estimands) --
S = "revision/wp5-confounds/taskC_headline_statistics_n78.csv"
check("registered estimands", len(REG), 9, source=S)
check("estimands surviving Holm-Bonferroni", int(REG.survives_holm.sum()), 7,
      source=S)
check("largest uncorrected p among survivors",
      REG[REG.survives_holm].p_permutation_worst.max(), 0.014, 0.0006, S)

# --- 5. The prospective pilot (WP-2) --------------------------------------
S = "revision/wp2-pilot-validation/stats.json"
with open(os.path.join(REV, "wp2-pilot-validation", "stats.json")) as f:
    PJ = json.load(f)
check("pilot replicates used", PJ["_meta"]["n_replicates_used"], 20, source=S)
check("pilot at 100 designs: single-pilot partial rho",
      PJ["prospective"]["p100"]["partial_replicatewise_median"], -0.568, 0.0015, S)
check("pilot at 200 designs: single-pilot partial rho",
      PJ["prospective"]["p200"]["partial_replicatewise_median"], -0.664, 0.0015, S)
check("pilot at 200 designs: replicate-averaged partial rho",
      PJ["prospective"]["p200"]["partial_pooled"], -0.704, 0.0015, S)

# The two pilot conditions run on different landscape sets -- 26 at 100 designs,
# 25 at 200 -- so each has its own matched retrospective baseline. Comparing the
# 200-design value against the 26-landscape baseline is the error this locks out.
from scipy import stats as _st  # noqa: E402

PS = rd(REV, "wp2-pilot-validation", "pilot_summary.csv")


def partial_spearman3(a, b, c):
    """Spearman partial correlation of a and b given c."""
    ra, rb, rc = (_st.rankdata(v) for v in (a, b, c))
    Z = np.column_stack([np.ones_like(rc), rc])
    res = lambda u: u - Z @ np.linalg.lstsq(Z, u, rcond=None)[0]  # noqa: E731
    return float(np.corrcoef(res(ra), res(rb))[0, 1])


S = "revision/wp2-pilot-validation/pilot_summary.csv"
s26 = PS[PS.cond == "p100"].drop_duplicates("landscape")
s25 = PS[PS.cond == "p200"].drop_duplicates("landscape")
check("pilot landscapes at 100 designs", len(s26), 26, source=S)
check("pilot landscapes at 200 designs", len(s25), 25, source=S)
r26 = partial_spearman3(s26.r2_law_full.values, s26.eff_d_full.values,
                        s26.nom_d_full.values)
r25 = partial_spearman3(s25.r2_law_full.values, s25.eff_d_full.values,
                        s25.nom_d_full.values)
check("matched retrospective baseline, the 26", r26, -0.650, 0.0015, S)
check("matched retrospective baseline, the 25", r25, -0.728, 0.0015, S)
# The Abstract gives the recovery as a percentage of each matched baseline.
check("recovery at 100 designs (%)",
      100 * PJ["prospective"]["p100"]["partial_replicatewise_median"] / r26,
      87, 0.5, S)
check("recovery at 200 designs (%)",
      100 * PJ["prospective"]["p200"]["partial_replicatewise_median"] / r25,
      91, 0.5, S)
check("prospective searches run", len(rd(REV, "wp2-pilot-validation",
                                         "pilot_raw.csv")), 2060,
      source="revision/wp2-pilot-validation/pilot_raw.csv")

# --- 6. Figures: every annotated value traces to its figure-data file ------
F2A = rd(FIGD, "fig2a_anchors.csv").set_index("id")
check("Fig 2A beta-carotene R2det", F2A.loc["beta-carotene", "r2_law"], 0.92, 0.0015,
      "revision/figure-data/fig2a_anchors.csv")
check("Fig 2A limonene R2det", F2A.loc["limonene", "r2_law"], 0.39, 0.0015,
      "revision/figure-data/fig2a_anchors.csv")
check("Fig 2A isoprenol R2det", F2A.loc["isoprenol", "r2_law"], 0.43, 0.0025,
      "revision/figure-data/fig2a_anchors.csv")
F2B = rd(FIGD, "fig2b_population.csv")
check("Fig 2B plots the audited panel", len(F2B), 78,
      source="revision/figure-data/fig2b_population.csv")
F4P = rd(FIGD, "fig4_population.csv")
check("Fig 4 plots the audited panel", len(F4P), 78,
      source="revision/figure-data/fig4_population.csv")
F5A = rd(FIGD, "fig5a_loweffd.csv")
check("Fig 5A low-effective-d landscapes plotted", len(F5A), 18,
      source="revision/figure-data/fig5a_loweffd.csv")
check("Fig 5A landscapes reaching R2det >= 0.7", int((F5A.r2_law >= 0.7).sum()), 1,
      source="revision/figure-data/fig5a_loweffd.csv")

# --- 7. Search sensitivity: the 31-configuration grid ---------------------
G = rd(REV, "wp4-search-sensitivity", "taskA_r2_by_config.csv")
C = rd(REV, "wp4-search-sensitivity", "taskA2_cost_prescreen.csv")
# The published settings appear in both files, so the alternatives number one
# fewer than the two files' configurations added together.
check("alternative search configurations",
      G.config.nunique() + C.config.nunique() - 1, 30,
      source="revision/wp4-search-sensitivity/taskA*.csv")
S12 = rd(REV, "si-tables", "TableS12_search_sensitivity.csv")
check("search configurations reported in Table S12",
      S12["Configuration"].nunique(), 31,
      source="revision/si-tables/TableS12_search_sensitivity.csv")

# --- 8. Panel composition --------------------------------------------------
FP = rd(REV, "wp1-panel-reconciliation", "final_panel.csv")
PG = rd(RESULTS, "proteingym_t3.csv")
n_pg = len(AUDITED & set(PG.id))
check("ProteinGym assays in the audited panel", n_pg, 66,
      source="results/proteingym_t3.csv")
check("curated landscapes in the audited panel", len(AUDITED) - n_pg, 12,
      source="revision/wp1-panel-reconciliation/final_panel.csv")

# --------------------------------------------------------------------------
if __name__ == "__main__":
    hdr = ("claim", "got", "expected", "tol", "status")
    w = [max([len(hdr[i])] + [len(str(r[i])) for r in rows]) for i in range(5)]
    print(" | ".join(h.ljust(w[i]) for i, h in enumerate(hdr)))
    print("-+-".join("-" * w[i] for i in range(5)))
    for r in rows:
        print(" | ".join(str(r[i]).ljust(w[i]) for i in range(5)))
    n_pass = sum(1 for r in rows if r[4] == "PASS")
    print("\n%d/%d checks passed" % (n_pass, len(rows)))
    sys.exit(0 if n_pass == len(rows) else 1)
