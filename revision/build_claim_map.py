#!/usr/bin/env python3
"""build_claim_map.py -- generate revision/claim-artefact-map.csv.

The Data Availability Statement promises a map giving, for every number and panel
in the revised manuscript, the result file and the script that produced it,
including which search engine was used where. This script writes that map.

It is generated rather than hand-maintained, and it is generated from the same
place the verification gate reads: every numeric row comes from
`verify_revision.py`'s own check list, so the map cannot drift from the gate. A
claim added to the gate without an entry in CLAIM_META below makes this script
fail rather than emit an undocumented row.

Run: /usr/bin/python3 revision/build_claim_map.py
"""
from __future__ import annotations

import csv
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

# --------------------------------------------------------------------------
# The three search engines. The manuscript's claims do not all come from one
# search: Referee 3 asked which was used where, and this is the answer.
# --------------------------------------------------------------------------
ENGINES = {
    "greedy": "cdl.compressibility.run_anchor -- greedy forward selection over the "
              "term library, node budget L=10, 5-fold held-out R2det",
    "depth": "cdl.depth_sr -- expression-DEPTH budget rather than a node budget; "
             "used only for the phase sweep (Figure 3 and Figure S1)",
    "grid": "cdl.compressibility.run_anchor with the gate bypassed -- used only for "
            "the synthetic decoupling grid, where every cell's library is known",
    "n/a": "no symbolic search: the quantity is a correlation, count or interval "
           "computed from values the searches above already produced",
}

# claim (exactly as verify_revision.py names it) -> (manuscript location, engine,
# producing script)
CLAIM_META = {
    "audited panel size":
        ("Results, 'The relationship holds across 78 real landscapes'; Table 1",
         "greedy", "revision/wp1-panel-reconciliation/final_panel.py"),
    "pooled partial rho(compressibility, effective d)":
        ("Abstract; Results; Figure 4A", "n/a",
         "revision/wp5-confounds/task_a_partials_n78.py"),
    "pooled partial rho, trajectory minimum":
        ("Results, trajectory range", "n/a",
         "revision/wp5-confounds/task_a_partials_n78.py"),
    "pooled partial rho, widest CI lower bound":
        ("Results, 95% CI across trajectories", "n/a",
         "revision/wp5-confounds/task_a_partials_n78.py"),
    "pooled rho(compressibility, nominal d), raw":
        ("Results; Figure 4B", "n/a",
         "revision/wp5-confounds/task_a_partials_n78.py"),
    "nominal d partial on effective d (suppression)":
        ("Results, 'Population law, partial correlations, and pseudoreplication'",
         "n/a", "revision/wp5-confounds/task_a_partials_n78.py"),
    "suppression partial, widest CI lower bound":
        ("Results, suppression 95% CI", "n/a",
         "revision/wp5-confounds/task_a_partials_n78.py"),
    "curated panel rho, raw":
        ("Results, curated panel", "n/a",
         "revision/wp5-confounds/task_a_partials_n78.py"),
    "curated panel partial rho | nominal d":
        ("Results, curated panel; Table S16 row C1", "n/a",
         "revision/wp5-confounds/task_a_partials_n78.py"),
    "curated panel partial rho | black-box ceiling":
        ("Results, predictability control", "n/a",
         "revision/wp5-confounds/task_a_partials_n78.py"),
    "bootstrap median relative CI width (%)":
        ("Results, 'The relationship survives a change of estimator'; Table S3",
         "greedy", "revision/wp3-second-estimator/propagate_bootstrap.py"),
    "landscape pairs with non-overlapping CIs":
        ("Results, design-resampling bootstrap", "n/a",
         "revision/wp3-second-estimator/propagate_bootstrap.py"),
    "non-overlapping pairs (%)":
        ("Results, design-resampling bootstrap", "n/a",
         "revision/wp3-second-estimator/propagate_bootstrap.py"),
    "landscapes where design resampling dominates trajectory spread":
        ("Results, design-resampling bootstrap", "n/a",
         "revision/wp3-second-estimator/propagate_bootstrap.py"),
    "Sobol surrogate median held-out R2det":
        ("Results, change of estimator; Table S10", "greedy",
         "revision/wp3-second-estimator/analyse_estimators.py"),
    "registered estimands":
        ("Results; Table S16", "n/a",
         "revision/wp5-confounds/task_c_register_n78.py"),
    "estimands surviving Holm-Bonferroni":
        ("Abstract; Results; Table S16", "n/a",
         "revision/wp5-confounds/task_c_register_n78.py"),
    "largest uncorrected p among survivors":
        ("Results, multiplicity correction; Table S16", "n/a",
         "revision/wp5-confounds/task_c_register_n78.py"),
    "pilot replicates used":
        ("Experimental Procedures, prospective pilot; Table S7", "greedy",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "pilot at 100 designs: single-pilot partial rho":
        ("Abstract; Results, prospective pilot; Figure 7A", "greedy",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "pilot at 200 designs: single-pilot partial rho":
        ("Results, prospective pilot; Figure 7A", "greedy",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "pilot at 200 designs: replicate-averaged partial rho":
        ("Results, prospective pilot", "greedy",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "pilot landscapes at 100 designs":
        ("Results, prospective pilot; Table S7", "n/a",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "pilot landscapes at 200 designs":
        ("Results, prospective pilot; Table S7", "n/a",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "matched retrospective baseline, the 26":
        ("Results, prospective pilot; SI S6", "greedy",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "matched retrospective baseline, the 25":
        ("Results, prospective pilot; SI S6", "greedy",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "recovery at 100 designs (%)":
        ("Abstract, 'recovering 87-91%'", "n/a",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "recovery at 200 designs (%)":
        ("Abstract, 'recovering 87-91%'", "n/a",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "prospective searches run":
        ("Results, 'independent searches'; Experimental Procedures", "greedy",
         "revision/wp2-pilot-validation/pilot_validation.py"),
    "Fig 2A beta-carotene R2det":
        ("Figure 2A; Table 1", "greedy",
         "revision/wp4-search-sensitivity/run_fig2.py"),
    "Fig 2A limonene R2det":
        ("Figure 2A; Table 1", "greedy",
         "revision/wp4-search-sensitivity/run_fig2.py"),
    "Fig 2A isoprenol R2det":
        ("Figure 2A; Table 1", "greedy",
         "revision/wp4-search-sensitivity/run_fig2.py"),
    "Fig 2B plots the audited panel":
        ("Figure 2B", "greedy", "revision/wp4-search-sensitivity/run_fig2.py"),
    "Fig 4 plots the audited panel":
        ("Figure 4A-D", "greedy", "revision/scripts/prep_figure_data.py"),
    "Fig 5A low-effective-d landscapes plotted":
        ("Figure 5A", "greedy", "revision/scripts/prep_figure_data.py"),
    "Fig 5A landscapes reaching R2det >= 0.7":
        ("Figure 5A; Results, 'Compression is rare and usually partial'", "greedy",
         "revision/scripts/prep_figure_data.py"),
    "alternative search configurations":
        ("Abstract, 'thirty alternative search configurations'; Table S12", "greedy",
         "revision/wp4-search-sensitivity/analyze_grid.py + analyze_grid2.py"),
    "search configurations reported in Table S12":
        ("Results, 'Thirty-one search configurations'; Table S12", "greedy",
         "revision/scripts/build_si_tables.py"),
    "ProteinGym assays in the audited panel":
        ("Results; Table S1", "greedy", "scripts/run_proteingym.py"),
    "curated landscapes in the audited panel":
        ("Results; Table 1", "greedy",
         "revision/wp1-panel-reconciliation/final_panel.py"),
}

# Panels and tables that display values rather than printing a single number.
# Each names the file a reader should open to check the panel.
DISPLAY_ROWS = [
    ("Figure 2A, four anchor landscapes", "Figure 2A",
     "revision/figure-data/fig2a_anchors.csv",
     "revision/wp4-search-sensitivity/run_fig2.py", "greedy"),
    ("Figure 2B, compressibility against effective d", "Figure 2B",
     "revision/figure-data/fig2b_population.csv",
     "revision/wp4-search-sensitivity/run_fig2.py", "greedy"),
    ("Figure 4A-B, partial correlation ladders", "Figure 4A-B",
     "revision/figure-data/fig4_partials.csv",
     "revision/scripts/prep_figure_data.py", "n/a"),
    ("Figure 4C, pseudoreplication control", "Figure 4C",
     "revision/figure-data/fig4_pseudorep.csv",
     "revision/scripts/prep_figure_data.py", "n/a"),
    ("Figure 4D, per-study breakdown", "Figure 4D",
     "revision/figure-data/fig4_population.csv",
     "revision/scripts/prep_figure_data.py", "greedy"),
    ("Figure 5A, low-effective-d landscapes", "Figure 5A",
     "revision/figure-data/fig5a_loweffd.csv",
     "revision/scripts/prep_figure_data.py", "greedy"),
    ("Figure 7A, prospective recovery", "Figure 7A",
     "revision/figure-data/fig7a_recovery.csv",
     "revision/scripts/prep_figure_data.py", "greedy"),
    ("Figure 7B, pilot against full-data agreement", "Figure 7B",
     "revision/figure-data/fig7b_agreement.csv",
     "revision/scripts/prep_figure_data.py", "greedy"),
    ("Figure 7C, prospective panel composition", "Figure 7C",
     "revision/figure-data/fig7c_prospective.csv",
     "revision/scripts/prep_figure_data.py", "n/a"),
    ("Figure S2A-C, curated panel, ladder, leave-one-out", "Figure S2",
     "revision/figure-data/figS2a_curated.csv, figS2b_ladder.csv, figS2c_loo.csv",
     "revision/scripts/prep_figure_data.py", "greedy"),
    ("Figure S3, budget and rarity", "Figure S3",
     "revision/figure-data/figS3_budget_rarity.csv",
     "revision/scripts/prep_figure_data.py", "greedy"),
    ("Figure S4, held-out predictions and law strings", "Figure S4",
     "revision/figure-data/figS4_heldout.csv, figS4_laws.csv",
     "revision/scripts/prep_figure_data.py", "greedy"),
    ("Figure 3A-B and Figure S1, the phase sweep", "Figure 3A-B, S1",
     "results/sweep_grid.csv + figures/data/fig2_effdim_pooled.csv",
     "scripts/run_sweep.py; scripts/build_figure_data.py", "depth"),
    ("Figure 3C-D, the synthetic decoupling grid", "Figure 3C-D",
     "results/effdim_grid_t1.csv + figures/data/fig2_eta2.csv",
     "scripts/run_decoupling.py (reconstruction; see REPRODUCING.md section 3)",
     "grid"),
    ("Figures 1 and 6", "Figures 1, 6",
     "results/ (original-submission canon) + figures/data/",
     "scripts/build_figure_data.py; scripts/run_simulator.py", "greedy"),
    ("Table 1, the curated panel", "Table 1",
     "revision/wp1-panel-reconciliation/final_panel.csv",
     "revision/wp1-panel-reconciliation/final_panel.py", "greedy"),
    ("Tables 2-4, estimator, model-class and search summaries", "Tables 2-4",
     "revision/si-tables/TableS6, TableS12, TableS14",
     "revision/scripts/build_si_tables.py", "greedy"),
]

SI_TABLE_SOURCES = {
    1: "revision/wp6-tables/TableS1_proteingym.csv",
    2: "revision/wp6-tables/TableS2_trajectories.csv",
    3: "revision/wp3-second-estimator/bootstrap_ci_rf30.csv",
    4: "revision/wp6-tables/curated_metadata.csv",
    5: "revision/wp1-panel-reconciliation/final_panel.csv",
    6: "revision/wp2-pilot-validation/pilot_summary.csv",
    7: "revision/wp2-pilot-validation/pilot_summary.csv",
    8: "revision/wp5-confounds/encoded_width.csv",
    9: "revision/wp3-second-estimator/failure_modes_summary.csv",
    10: "revision/wp3-second-estimator/per_landscape_estimators.csv",
    11: "revision/wp3-second-estimator/per_landscape_estimators.csv",
    12: "revision/wp4-search-sensitivity/taskA_r2_by_config.csv "
        "+ taskA2_cost_prescreen.csv",
    13: "revision/wp4-search-sensitivity/taskD_laws.csv",
    14: "revision/wp4-search-sensitivity/taskB_per_landscape.csv",
    15: "revision/wp4-search-sensitivity/taskD_heldout_predictions.csv",
    16: "revision/wp5-confounds/taskC_headline_statistics_n78.csv",
}


def load_gate():
    """Import verify_revision.py and return its recorded checks."""
    spec = importlib.util.spec_from_file_location(
        "verify_revision", os.path.join(REPO, "verify_revision.py"))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["verify_revision"] = mod
    spec.loader.exec_module(mod)
    return mod.rows


def main():
    gate = load_gate()
    missing = [c for c, *_ in gate if c not in CLAIM_META]
    if missing:
        raise SystemExit(
            "These gate checks have no entry in CLAIM_META, so the map would be "
            "incomplete:\n  " + "\n  ".join(missing))
    failed = [r[0] for r in gate if r[4] != "PASS"]
    if failed:
        raise SystemExit(
            "verify_revision.py is not green, so the map would record unverified "
            "numbers:\n  " + "\n  ".join(failed))

    out = os.path.join(HERE, "claim-artefact-map.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["kind", "claim_or_panel", "manuscript_location",
                    "value_as_published", "artefact", "producing_script",
                    "search_engine", "engine_description", "verified_by"])
        for claim, _got, expected, _tol, _st, artefact in gate:
            loc, eng, script = CLAIM_META[claim]
            w.writerow(["number", claim, loc, expected, artefact,
                        script, eng, ENGINES[eng], "verify_revision.py"])
        for panel, loc, artefact, script, eng in DISPLAY_ROWS:
            w.writerow(["panel", panel, loc, "(displayed, not a single value)",
                        artefact, script, eng, ENGINES[eng],
                        "verify_revision.py (panel size and annotated values)"
                        if "Figure" in loc else "build_si_tables.py"])
        for n, src in sorted(SI_TABLE_SOURCES.items()):
            w.writerow(["si_table", "Table S%d" % n, "Supplementary Information",
                        "(tabulated)",
                        "revision/si-tables/TableS%d_*.csv" % n,
                        "revision/scripts/build_si_tables.py <- %s" % src,
                        "greedy", ENGINES["greedy"],
                        "audit_si_numbers.py (34 checks)"])
    n_rows = len(gate) + len(DISPLAY_ROWS) + len(SI_TABLE_SOURCES)
    print("wrote %s" % os.path.relpath(out, REPO))
    print("  %d numeric claims (every check in verify_revision.py)" % len(gate))
    print("  %d displayed panels and tables" % len(DISPLAY_ROWS))
    print("  %d supplementary tables" % len(SI_TABLE_SOURCES))
    print("  %d rows in total" % n_rows)


if __name__ == "__main__":
    main()
