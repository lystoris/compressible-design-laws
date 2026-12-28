#!/usr/bin/env python3
"""Link checked values and figure panels to analysis files. Run from project root."""
from __future__ import annotations

import csv
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

# --------------------------------------------------------------------------
# The three search engines. The manuscript's claims do not all come from one
# search: the map identifies the method used for each estimate.
# --------------------------------------------------------------------------
ENGINES = {
    "greedy": "cdl.compressibility.run_anchor -- greedy forward selection over the "
              "term library, node budget L=10, 5-fold held-out R2det",
    "depth": "cdl.depth_sr -- expression-DEPTH budget rather than a node budget; "
             "used only for the phase sweep (Figure 3 and Figure S1)",
    "grid": "Archived synthetic trajectories, t1 reconstruction in scripts/run_decoupling.py",
    "log": "Log-flux simulator search up to ten terms. Archived selection runs for 6B.",
    "n/a": "no symbolic search: the quantity is a correlation, count or interval "
           "computed from values the searches above already produced",
}

# claim (exactly as verify.py names it) -> (manuscript location, engine,
# producing script)
CLAIM_META = {
    "audited panel size":
        ("Results; Table 1",
         "greedy", "analysis/wp1-panel-reconciliation/final_panel.py"),
    "pooled raw rho(compressibility, effective d)":
        ("Abstract; Results; Figure 4A", "n/a",
         "analysis/wp5-confounds/task_a_partials_n78.py"),
    "pooled raw rho, trajectory minimum":
        ("Results, trajectory range", "n/a",
         "analysis/wp5-confounds/task_a_partials_n78.py"),
    "pooled raw rho, widest CI lower bound":
        ("Results, 95% CI across trajectories", "n/a",
         "analysis/wp5-confounds/task_a_partials_n78.py"),
    "pooled rho(compressibility, nominal d), raw":
        ("Results; Figure 4B", "n/a",
         "analysis/wp5-confounds/task_a_partials_n78.py"),
    "nominal d partial on effective d (suppression)":
        ("Results, nominal count at fixed effective count",
         "n/a", "analysis/wp5-confounds/task_a_partials_n78.py"),
    "suppression partial, widest CI lower bound":
        ("Results, suppression 95% CI", "n/a",
         "analysis/wp5-confounds/task_a_partials_n78.py"),
    "curated panel rho, raw":
        ("Results, curated panel", "n/a",
         "analysis/wp5-confounds/task_a_partials_n78.py"),
    "curated panel partial rho | nominal d":
        ("Results, curated panel; Table S16 row C1", "n/a",
         "analysis/wp5-confounds/task_a_partials_n78.py"),
    "curated panel partial rho | black-box ceiling":
        ("Results, predictability control", "n/a",
         "analysis/wp5-confounds/task_a_partials_n78.py"),
    "bootstrap median relative CI width (%)":
        ("Results, estimator uncertainty; Table S11",
         "greedy", "analysis/wp3-second-estimator/propagate_bootstrap.py"),
    "landscape pairs with non-overlapping CIs":
        ("Results, row-resampling bootstrap", "n/a",
         "analysis/wp3-second-estimator/propagate_bootstrap.py"),
    "non-overlapping pairs (%)":
        ("Results, row-resampling bootstrap", "n/a",
         "analysis/wp3-second-estimator/propagate_bootstrap.py"),
    "landscapes where design resampling dominates trajectory spread":
        ("Results, row-resampling bootstrap", "n/a",
         "analysis/wp3-second-estimator/propagate_bootstrap.py"),
    "Sobol surrogate median held-out R2det":
        ("Results, change of estimator; Table S10", "greedy",
         "analysis/wp3-second-estimator/analyse_estimators.py"),
    "registered estimands":
        ("Results; Table S16", "n/a",
         "analysis/wp5-confounds/task_c_register_n78.py"),
    "estimands surviving Holm-Bonferroni":
        ("Abstract; Results; Table S16", "n/a",
         "analysis/wp5-confounds/task_c_register_n78.py"),
    "largest uncorrected p among survivors":
        ("Results, multiplicity correction; Table S16", "n/a",
         "analysis/wp5-confounds/task_c_register_n78.py"),
    "pilot replicates used":
        ("Methods, simulated pilots; Table S7", "greedy",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "pilot at 100 designs: single-pilot partial rho":
        ("Results, simulated pilots; Figure 7C", "greedy",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "pilot at 200 designs: single-pilot partial rho":
        ("Results, simulated pilots; Figure 7C", "greedy",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "pilot at 200 designs: replicate-averaged partial rho":
        ("Results, simulated pilots", "greedy",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "pilot landscapes at 100 designs":
        ("Results, simulated pilots; Table S7", "n/a",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "pilot landscapes at 200 designs":
        ("Results, simulated pilots; Table S7", "n/a",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "matched retrospective baseline, the 26":
        ("Results, simulated pilots; SI S6", "greedy",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "matched retrospective baseline, the 25":
        ("Results, simulated pilots; SI S6", "greedy",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "recovery at 100 designs (%)":
        ("SI S6", "n/a",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "recovery at 200 designs (%)":
        ("SI S6", "n/a",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "prospective searches run":
        ("Methods and SI S6", "greedy",
         "analysis/wp2-pilot-validation/pilot_validation.py"),
    "Fig 2A beta-carotene R2det":
        ("Figure 2A", "greedy",
         "analysis/wp4-search-sensitivity/run_fig2.py"),
    "Fig 2A limonene R2det":
        ("Figure 2A", "greedy",
         "analysis/wp4-search-sensitivity/run_fig2.py"),
    "Fig 2A isoprenol R2det":
        ("Figure 2A", "greedy",
         "analysis/wp4-search-sensitivity/run_fig2.py"),
    "Fig 2B plots the audited panel":
        ("Figure 2B", "greedy", "analysis/wp4-search-sensitivity/run_fig2.py"),
    "Fig 4 plots the audited panel":
        ("Figure 4A-D", "greedy", "analysis/scripts/prep_figure_data.py"),
    "Fig 5A low-effective-d landscapes plotted":
        ("Figure 5A", "greedy", "analysis/scripts/prep_figure_data.py"),
    "Fig 5A landscapes reaching R2det >= 0.7":
        ("Figure 5A; Results, 'Compression is rare and usually partial'", "greedy",
         "analysis/scripts/prep_figure_data.py"),
    "alternative search configurations":
        ("Table S12", "greedy",
         "analysis/wp4-search-sensitivity/analyze_grid.py + analysis/wp4-search-sensitivity/analyze_grid2.py"),
    "search configurations reported in Table S12":
        ("Results, 'Thirty-one search configurations'; Table S12", "greedy",
         "analysis/scripts/build_si_tables.py"),
    "ProteinGym assays in the audited panel":
        ("Results; Table S1", "greedy", "scripts/run_proteingym.py"),
    "curated landscapes in the audited panel":
        ("Results; Table 1", "greedy",
         "analysis/wp1-panel-reconciliation/final_panel.py"),
}

# Panels and tables that display values rather than printing a single number.
# Each names the file a reader should open to check the panel.
DISPLAY_ROWS = [
    ("Figure 2A, four anchor landscapes", "Figure 2A",
     "analysis/figure-data/fig2a_anchors.csv",
     "analysis/wp4-search-sensitivity/run_fig2.py", "greedy"),
    ("Figure 2B, equation versus flexible-model score", "Figure 2B",
     "analysis/figure-data/fig2b_population.csv",
     "analysis/wp4-search-sensitivity/run_fig2.py", "greedy"),
    ("Figure 4C, partial correlations", "Figure 4C",
     "analysis/figure-data/fig4_partials.csv",
     "analysis/scripts/prep_figure_data.py", "n/a"),
    ("Figure 4D, pseudoreplication control", "Figure 4D",
     "analysis/figure-data/fig4_pseudorep.csv",
     "analysis/scripts/prep_figure_data.py", "n/a"),
    ("Figure 4A-B, dimensionality and accuracy", "Figure 4A-B",
     "analysis/figure-data/fig4_population.csv",
     "analysis/scripts/prep_figure_data.py", "greedy"),
    ("Figure 5A, low-effective-d landscapes", "Figure 5A",
     "analysis/figure-data/fig5a_loweffd.csv",
     "analysis/scripts/prep_figure_data.py", "greedy"),
    ("Figure 7A, synthetic estimator recovery", "Figure 7A",
     "analysis/figure-data/fig7a_recovery.csv",
     "analysis/scripts/prep_figure_data.py", "greedy"),
    ("Figure 7B, estimator agreement", "Figure 7B",
     "analysis/figure-data/fig7b_agreement.csv",
     "analysis/scripts/prep_figure_data.py", "greedy"),
    ("Figure 7C, pilot recovery", "Figure 7C",
     "analysis/figure-data/fig7c_prospective.csv",
     "analysis/scripts/prep_figure_data.py", "n/a"),
    ("Figure S2A-C, curated panel, ladder, leave-one-out", "Figure S2",
     "analysis/figure-data/figS2a_curated.csv + analysis/figure-data/figS2b_ladder.csv + analysis/figure-data/figS2c_loo.csv",
     "analysis/scripts/prep_figure_data.py", "greedy"),
    ("Figure S3, budget and rarity", "Figure S3",
     "analysis/figure-data/figS3_budget_rarity.csv",
     "analysis/scripts/prep_figure_data.py", "greedy"),
    ("Figure S4, held-out predictions and law strings", "Figure S4",
     "analysis/figure-data/figS4_heldout.csv + analysis/figure-data/figS4_laws.csv",
     "analysis/scripts/prep_figure_data.py", "greedy"),
    ("3A-B and S1, sweep", "Figure 3A-B, S1", "results/sweep_grid.csv", "analysis/wp5-confounds/task_d_fig3b_provenance.py", "depth"),
    ("3C-D, archived grid", "Figure 3C-D", "results/plot-inputs/fig2_effdim_pooled.csv", "analysis/scripts/check_archives.py", "grid"),
    ("Study overview", "Figure 1", "analysis/figure-data/fig4_population.csv", "analysis/figures/fig1.R", "n/a"),
    ("Carotene", "Figure 5B", "results/plot-inputs/betacarotene_oof.csv", "analysis/figures/fig5.R", "greedy"),
    ("Library and transformation", "Figure 5C", "results/plot-inputs/fig4_poelwijk_probe.csv", "analysis/figures/fig5.R", "n/a"),
    ("Simulator", "Figure 6A", "results/sim_Ncurve.csv", "scripts/run_simulator.py", "log"),
    ("Selection", "Figure 6B", "analysis/archive/selection_regime.csv", "analysis/figures/fig6.R", "log"),
    ("Sensitivity", "Figure 6C", "results/plot-inputs/fig5_enzyme_sens.csv", "analysis/figures/fig6.R", "n/a"),
    ("Curated scores", "Table 1", "analysis/si-tables/TableS2_per_trajectory.csv", "analysis/scripts/build_si_tables.py", "greedy"),
    ("Correlation estimates", "Table 2", "analysis/si-tables/TableS6_confound_ladder.csv", "analysis/scripts/build_si_tables.py", "n/a"),
    ("Source uncertainty", "Results and SI", "analysis/wp5-confounds/source_bootstrap.csv", "analysis/scripts/source_bootstrap.py", "n/a"),
    ("Additional results", "Tables 3-4", "analysis/si-tables/TableS12_search_sensitivity.csv + analysis/si-tables/TableS14_model_class_comparison.csv", "analysis/scripts/build_si_tables.py", "n/a"),
]
import glob
SI_TABLE_SOURCES = {i: os.path.relpath(glob.glob(os.path.join(HERE, "si-tables", "TableS%d_*.csv" % i))[0],REPO) for i in range(1,17)}

def load_gate():
    """Import verify.py and return its recorded checks."""
    spec = importlib.util.spec_from_file_location(
        "verify", os.path.join(REPO, "verify.py"))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["verify"] = mod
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
            "verify.py is not green, so the map would record unverified "
            "numbers:\n  " + "\n  ".join(failed))

    out = os.path.join(HERE, "claim-artefact-map.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["kind", "claim_or_panel", "manuscript_location",
                    "target", "artefact", "producing_script",
                    "search_engine", "engine_description", "verified_by", "computed_from_files", "tolerance", "status"])
        for claim, _got, expected, _tol, _st, artefact in gate:
            loc, eng, script = CLAIM_META[claim]
            w.writerow(["number", claim, loc, expected, artefact,
                        script, eng, ENGINES[eng], "verify.py", _got, _tol, _st])
        for panel, loc, artefact, script, eng in DISPLAY_ROWS:
            w.writerow(["panel", panel, loc, "(displayed, not a single value)",
                        artefact, script, eng, ENGINES[eng],
                        "", "", "", "source link"])
        for n, src in sorted(SI_TABLE_SOURCES.items()):
            w.writerow(["si_table", "Table S%d" % n, "Supplementary Information",
                        "tabulated", src, "analysis/scripts/build_si_tables.py",
                        "various", "see table", "", "", "", "source link"])
    n_rows = len(gate) + len(DISPLAY_ROWS) + len(SI_TABLE_SOURCES)
    print("wrote %s" % os.path.relpath(out, REPO))
    print("  %d numeric claims (every check in verify.py)" % len(gate))
    print("  %d displayed panels and tables" % len(DISPLAY_ROWS))
    print("  %d supplementary tables" % len(SI_TABLE_SOURCES))
    print("  %d rows in total" % n_rows)


if __name__ == "__main__":
    main()
