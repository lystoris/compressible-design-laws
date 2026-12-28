#!/usr/bin/env python3
"""Build every Supporting Information table from verified round-01 artefacts.

Writes manuscript/si-tables/TableS<N>_<slug>.csv.  Nothing is written unless
every table builds and every validation passes.  The audited panel is defined
BY SET (78 landscapes; 12 curated), never by row count -- a count check cannot
detect a substitution, which is how the design-resampling bootstrap came to be
summarised over the wrong 78 landscapes (verification-notes 17).
"""
import sys, json, re
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats

# Paths resolve from this file's location, so the script runs from any checkout.
ROOT = Path(__file__).resolve().parents[1]   # revision/
NW   = ROOT
OUT  = ROOT / "si-tables"
DROP = "smanski-nif"
DROP_NEW = "NIF_ECOLI_Smanski_2014"

EST = pd.read_csv(NW / "wp3-second-estimator/per_landscape_estimators.csv")
AUDITED = set(EST.loc[EST.id != DROP, "id"])
assert len(AUDITED) == 78, len(AUDITED)
CURATED = set(EST.loc[(EST.id != DROP) & (EST.source == "curated"), "id"])
assert len(CURATED) == 12, (len(CURATED), sorted(CURATED))

tables, problems = {}, []


def partial_spearman(a, b, c):
    """cdl.stats.partial_spearman, verbatim: rank all three, OLS-residualise
    the first two on the third, then Pearson the residuals."""
    ra, rb, rc = [stats.rankdata(v) for v in (a, b, c)]
    Z = np.column_stack([np.ones_like(rc), rc])
    res = lambda u: u - Z @ np.linalg.lstsq(Z, u, rcond=None)[0]
    return float(np.corrcoef(res(ra), res(rb))[0, 1])


def add(num, slug, df, expect_rows=None, require=()):
    key = f"S{num}"
    if expect_rows is not None and len(df) != expect_rows:
        problems.append(f"Table {key}: {len(df)} rows, expected {expect_rows}")
    for col in require:
        if col not in df.columns:
            problems.append(f"Table {key}: missing column {col!r}")
        elif df[col].isna().any():
            problems.append(f"Table {key}: {int(df[col].isna().sum())} empty values in {col!r}")
    tables[num] = (f"TableS{num}_{slug}.csv", df)


# ---- S1  ProteinGym panel -------------------------------------------------
s1 = pd.read_csv(NW / "wp6-tables/TableS1_proteingym.csv")
add(1, "proteingym_panel", s1, 66, require=["Assay ID", "Study", "DOI"])

# ---- S2  Per-trajectory robustness, curated panel -------------------------
s2 = pd.read_csv(NW / "wp6-tables/TableS2_trajectories.csv")
assert (s2["Landscape ID"] == DROP_NEW).sum() == 1, "smanski row not found in S2"
s2 = s2[s2["Landscape ID"] != DROP_NEW].reset_index(drop=True)
# Referee 2 comment 4 asks that every column be defined, so no header is left
# as a code identifier.
s2 = s2.rename(columns={
    "R2det_t1": "Compressibility, trajectory 1",
    "R2det_t2": "Compressibility, trajectory 2",
    "R2det_t3": "Compressibility, trajectory 3",
    "effd_t1": "Effective d, trajectory 1",
    "effd_t2": "Effective d, trajectory 2",
    "effd_t3": "Effective d, trajectory 3"})
add(2, "per_trajectory", s2, 12)

# ---- S3  Curated panel provenance -----------------------------------------
meta = pd.read_csv(NW / "wp6-tables/curated_metadata.csv")
s3 = pd.DataFrame({
    "Landscape ID": meta.landscape_id,
    "Legacy ID": meta.legacy_id,
    "Status": np.where(meta.legacy_id == DROP, "removed (encoding; SI S2)", "analysed"),
    "Study": meta.study_first_author.astype(str) + " et al. " + meta.study_year.astype(str),
    "DOI": meta.study_doi,
    # A UniProt accession is meaningful only for the variant-library datasets.  The
    # pathway-design datasets are combinatorial assemblies of parts, not mutants of one
    # protein, so they carry no sequence accession and are identified by study DOI and
    # deposited data DOI instead (R2 comment 4.3 asks for "DOI or accession").
    "Accession type": meta.accession_type.fillna("none (pathway design)"),
    "Accession": meta.accession.fillna("not applicable; see study and data DOI"),
    "Deposited data": meta.data_source_url,
    "Organism": meta.organism,
    "Target": meta.target,
    "Phenotype measured": meta.phenotype_measured,
    "Units": meta.phenotype_units,
    "Scale": meta.phenotype_scale,
    "Assay": meta.assay_method,
    "Encoding": meta.encoding_detail,
    "De-duplicated against": meta.deduplicated_against.fillna("-"),
    "Source file": meta.data_source_file,
})
add(3, "curated_provenance", s3, 13, require=["Study", "DOI", "Accession"])

# ---- S4  De-duplication and removal: effect on every headline statistic ---
fp = pd.read_csv(NW / "wp1-panel-reconciliation/final_panel.csv")
stage_name = {"before": "as submitted", "after": "after de-duplication", "final": "final (audited)"}
s4 = fp.copy()
s4.insert(0, "Panel stage", s4.stage.map(lambda s: stage_name.get(s, s)))
s4 = s4.drop(columns=["stage"]).rename(columns={
    "traj": "Trajectory", "n_total": "n (pooled)", "n_curated": "n (curated)",
    "n_pg": "n (ProteinGym)", "pooled_rho_effd": "Pooled rho, effective d",
    "pooled_rho_nomd": "Pooled rho, nominal d",
    "pooled_partial_effd_given_nomd": "Pooled partial | nominal d",
    "pooled_partial_effd_given_N": "Pooled partial | N",
    "pooled_partial_effd_given_pencoded": "Pooled partial | encoded width",
    "pooled_partial_effd_given_ceiling": "Pooled partial | ceiling",
    "pooled_partial_effd_given_all4": "Pooled partial | all four",
    "n_pencoded": "n with encoded width",
    "pg_partial_effd": "ProteinGym partial, effective d",
    "pg_partial_nomd": "ProteinGym partial, nominal d",
    "cur_partial_effd": "Curated partial, effective d",
    "cur_partial_nomd": "Curated partial, nominal d",
    "cur_raw_rho": "Curated raw rho",
    # the twelve the first pass missed
    "cur_partial_effd_given_ceiling": "Curated partial | ceiling",
    "n_full_compressors": "Full compressors",
    "n_lowd": "Landscapes with effective d < 5",
    "n_lowd_compressing": "Of those, fully compressing",
    "pooled_rho_effd_p": "p, pooled rho, effective d",
    "pooled_rho_nomd_p": "p, pooled rho, nominal d",
    "pooled_partial_ceiling_p": "p, pooled partial | ceiling",
    "pooled_partial_all4_p": "p, pooled partial | all four",
    "cur_raw_p": "p, curated raw rho",
    "cur_partial_effd_p": "p, curated partial, effective d",
    "cur_partial_ceiling_p": "p, curated partial | ceiling",
    "pg_partial_effd_p": "p, ProteinGym partial, effective d"})
# nothing may ship as a bare code identifier
_raw = [c for c in s4.columns if re.fullmatch(r"[a-z0-9]+(_[a-z0-9]+)+", str(c))]
assert not _raw, "Table S4 still has code-style headers: %s" % _raw
s4.columns = [c.replace("p, ", "Parametric p, ") if c.startswith("p, ") else c for c in s4.columns]
add(4, "dedup_before_after", s4, 9)

# ---- S5  Study-level structure and pseudoreplication ----------------------
sb = json.loads((NW / "wp1-panel-reconciliation/study_bootstrap.json").read_text())
rows = []
for traj in ("t1", "t2", "t3"):
    for stage in ("before", "after"):
        b = sb[traj][stage]
        rows.append({
            "Trajectory": traj,
            "Panel stage": "as submitted" if stage == "before" else "after de-duplication",
            "Study groups": b["n_groups"], "Assays": b["n_assays"],
            "Study-collapsed rho": round(b["rho"], 4),
            "95% CI lower": round(b["ci95"][0], 4), "95% CI upper": round(b["ci95"][1], 4),
            "CI width": round(b["ci_width"], 4),
            "P(rho >= 0)": b["frac_boots_positive"],
            "Bootstrap resamples": b["boot_n"],
            "Most influential study (jackknife)": b["jackknife_top3"][0]["dropped"],
            "rho without it": round(b["jackknife_top3"][0]["rho"], 4),
        })
s5 = pd.DataFrame(rows)
add(5, "pseudoreplication", s5, 6)

# ---- S6  Confound ladder ---------------------------------------------------
lad = pd.read_csv(NW / "wp5-confounds/taskA_partial_correlations_n78.csv")
s6 = lad.rename(columns={
    "label": "Specification", "y": "Outcome", "x": "Predictor", "controls": "Controls",
    "n": "n", "k_controls": "Controls (k)", "rho": "rho", "ci_lo": "95% CI lower",
    "ci_hi": "95% CI upper", "p_parametric": "p (parametric)",
    "p_permutation": "p (permutation)", "n_perm": "Permutations",
    "traj": "Trajectory", "panel": "Panel"})
s6 = s6[["Panel", "Trajectory", "Specification", "Outcome", "Predictor", "Controls",
         "n", "rho", "95% CI lower", "95% CI upper", "p (parametric)",
         "p (permutation)", "Permutations"]]
add(6, "confound_ladder", s6, 81, require=["rho", "p (permutation)"])

# ---- S7  Prospective pilot -------------------------------------------------
ps = pd.read_csv(NW / "wp2-pilot-validation/pilot_summary.csv")
s7 = ps.rename(columns={
    "landscape": "Landscape", "cond": "Condition", "source": "Source", "encoding": "Encoding",
    "N_total": "N total", "N_avail": "N available (capped)", "nom_d_full": "Nominal d",
    "eff_d_full": "Effective d, full data", "r2_law_full": "Compressibility, full data",
    "r2_bb_full": "Black-box ceiling, full data", "n_pilot": "Pilot designs",
    "n_holdout": "Held-out designs", "n_rep": "Replicates",
    "eff_d_pilot_mean": "Effective d from pilot (mean)",
    "eff_d_pilot_sd": "Effective d from pilot (SD)",
    "eff_d_pilot_median": "Effective d from pilot (median)",
    "r2_holdout_mean": "Held-out compressibility (mean)",
    "r2_holdout_sd": "Held-out compressibility (SD)",
    "r2_holdout_median": "Held-out compressibility (median)",
    "eff_d_rel_bias": "Relative bias in effective d",
    "r2_holdout_minus_full": "Held-out minus full-data compressibility"})
keep = ["Landscape", "Condition", "Source", "Encoding", "N total", "N available (capped)",
        "Nominal d", "Effective d, full data", "Compressibility, full data",
        "Black-box ceiling, full data", "Pilot designs", "Held-out designs", "Replicates",
        "Effective d from pilot (mean)", "Effective d from pilot (SD)",
        "Effective d from pilot (median)", "Relative bias in effective d",
        "Held-out compressibility (mean)", "Held-out compressibility (SD)",
        "Held-out compressibility (median)", "Held-out minus full-data compressibility"]
add(7, "pilot_validation", s7[keep], 103)

# ---- S8  Encoding comparability -------------------------------------------
ew = pd.read_csv(NW / "wp5-confounds/encoded_width.csv")
missing = AUDITED - set(ew.id)
if missing:
    problems.append(f"Table S8: audited landscapes absent from encoded_width: {sorted(missing)[:4]}")
ew = ew[ew.id.isin(AUDITED)]
piv = ew.pivot_table(index=["id", "source"], columns="traj",
                     values="p_encoded", aggfunc="first").reset_index()
piv.columns = ["Landscape", "Source"] + [f"Encoded width ({c})" for c in piv.columns[2:]]
nd = ew.groupby("id").agg(nom_d_published=("nom_d_published", "first"),
                          nom_d_recomputed=("nom_d_recomputed", "first"),
                          N_published=("N_published", "first")).reset_index()
s8 = piv.merge(nd, left_on="Landscape", right_on="id").drop(columns=["id"]).rename(columns={
    "nom_d_published": "Nominal d (published)", "nom_d_recomputed": "Nominal d (recomputed)",
    "N_published": "N analysed"})
e = EST[EST.id.isin(AUDITED)][["id", "eff_d_published", "n_cols"]]
s8 = s8.merge(e, left_on="Landscape", right_on="id").drop(columns=["id"]).rename(columns={
    "eff_d_published": "Effective d", "n_cols": "Encoded columns"})
s8["Effective d <= nominal d"] = s8["Effective d"] <= s8["Nominal d (published)"] + 1e-9
if not s8["Effective d <= nominal d"].all():
    problems.append("Table S8: bound check failed -- effective d exceeds nominal d somewhere")
add(8, "encoding_comparability", s8, 78)

# ---- S9  Estimator failure modes ------------------------------------------
fm = pd.read_csv(NW / "wp3-second-estimator/failure_modes_summary.csv")
s9 = fm[["demo", "truth_eff_d_median", "d_nom_median", "n_median",
         "eff_d_rf_median", "eff_d_perm_median", "eff_d_varpart_median",
         "eff_d_sobol_median", "sobol_surrogate_r2_median",
         "bias_rf", "relbias_rf", "bias_perm", "bias_varpart"]].rename(columns={
    "demo": "Condition", "truth_eff_d_median": "True effective d",
    "d_nom_median": "Nominal d", "n_median": "Designs",
    "eff_d_rf_median": "Random forest", "eff_d_perm_median": "Grouped permutation",
    "eff_d_varpart_median": "Variance partition", "eff_d_sobol_median": "Sobol",
    "sobol_surrogate_r2_median": "Sobol surrogate held-out R2",
    "bias_rf": "Bias (RF)", "relbias_rf": "Relative bias (RF)",
    "bias_perm": "Bias (permutation)", "bias_varpart": "Bias (variance partition)"})
add(9, "failure_modes", s9, 32, require=["Condition"])

# ---- S10  Estimator comparison across the panel ---------------------------
e = EST[EST.id.isin(AUDITED)].reset_index(drop=True)
panels = {"Pooled panel": e, "ProteinGym": e[e.source == "ProteinGym"],
          "Curated": e[e.source == "curated"]}
cols = {"Published (random forest)": "eff_d_published", "Random forest, recomputed": "eff_d_rf",
        "Grouped permutation importance": "eff_d_perm", "Variance partition": "eff_d_varpart",
        "Sobol variance-based index": "eff_d_sobol"}
rows = []
for pname, pdf in panels.items():
    for ename, col in cols.items():
        d = pdf.dropna(subset=[col, "r2_law", "nom_d"])
        rho, p = stats.spearmanr(d[col], d.r2_law)
        part = partial_spearman(d.r2_law.values, d[col].values, d.nom_d.values)
        tp = 2 * stats.t.sf(abs(part) * np.sqrt((len(d) - 3) / max(1e-12, 1 - part ** 2)), len(d) - 3)
        agree, _ = stats.spearmanr(d[col], d.eff_d_published)
        rows.append({"Panel": pname, "Estimator": ename, "n": len(d),
                     "rho (compressibility vs effective d)": round(float(rho), 4),
                     "p": float(p),
                     "Partial rho | nominal d": round(part, 4), "Partial p": float(tp),
                     "Agreement with published (Spearman)": round(float(agree), 4)})
s10 = pd.DataFrame(rows)
add(10, "estimator_comparison", s10, 15)

# ---- S11  Per-landscape estimates with design-resampling intervals --------
boot = pd.read_csv(NW / "wp3-second-estimator/bootstrap_ci_rf30.csv")
missing = AUDITED - set(boot.id)
if missing:
    problems.append(f"Table S11: audited landscapes with no bootstrap interval: {sorted(missing)}")
boot = boot[boot.id.isin(AUDITED)]
s11 = e[["id", "source", "N", "nom_d", "n_cols", "eff_d_published", "eff_d_rf", "eff_d_perm",
         "eff_d_varpart", "eff_d_sobol", "sobol_surrogate_r2_holdout", "r2_law", "r2_bb"]].merge(
    boot[["id", "ci_lo", "ci_hi", "ci_width", "ci_width_rel", "boot_sd",
          "traj_min", "traj_max", "B"]], on="id", how="left")
s11 = s11.rename(columns={
    "id": "Landscape", "source": "Source", "N": "N analysed", "nom_d": "Nominal d",
    "n_cols": "Encoded columns", "eff_d_published": "Effective d (published)",
    "eff_d_rf": "Effective d (RF)", "eff_d_perm": "Effective d (permutation)",
    "eff_d_varpart": "Effective d (variance partition)", "eff_d_sobol": "Effective d (Sobol)",
    "sobol_surrogate_r2_holdout": "Sobol surrogate held-out R2",
    "r2_law": "Compressibility", "r2_bb": "Black-box ceiling",
    "ci_lo": "95% CI lower (design resampling)", "ci_hi": "95% CI upper (design resampling)",
    "ci_width": "CI width", "ci_width_rel": "CI width / estimate", "boot_sd": "Bootstrap SD",
    "traj_min": "Across-seed minimum", "traj_max": "Across-seed maximum",
    "B": "Bootstrap replicates"})
add(11, "per_landscape_effective_d", s11, 78,
    require=["95% CI lower (design resampling)", "95% CI upper (design resampling)"])

# ---- S12  Search configuration sensitivity --------------------------------
cfg = pd.read_csv(NW / "wp4-search-sensitivity/taskA_config_sensitivity.csv")
s12 = cfg.rename(columns={
    "stream": "Panel", "config": "Configuration", "selector": "Selection method",
    "library": "Term library", "budget": "Node budget", "n": "n",
    "rho_effd": "rho, effective d", "rho_effd_p": "p",
    "rho_nomd": "rho, nominal d",
    "partial_effd_given_nomd": "Partial | nominal d",
    "partial_effd_given_nomd_p": "Partial p",
    "partial_nomd_given_effd": "Nominal d partial | effective d",
    "partial_effd_given_ceiling": "Partial | ceiling",
    "partial_effd_given_nomd_ceiling": "Partial | nominal d and ceiling",
    "n_full_compressors": "Full compressors",
    "median_r2": "Median compressibility",
    "rho_vs_published_r2": "Agreement with published compressibility",
    "sec_total": "Runtime (s)"})
keep12 = ["Panel", "Configuration", "Selection method", "Term library", "Node budget", "n",
          "rho, effective d", "p", "rho, nominal d", "Partial | nominal d", "Partial p",
          "Nominal d partial | effective d", "Partial | ceiling",
          "Partial | nominal d and ceiling", "Full compressors", "Median compressibility",
          "Agreement with published compressibility", "Runtime (s)"]
# the six term-cost and prescreen configurations belong in the same table, so that
# the paper's "18 of all 30 alternatives" can be recomputed from the SI (batch 52)
cp = pd.read_csv(NW / "wp4-search-sensitivity/taskA2_cost_prescreen.csv")
cp = cp.rename(columns={
    "stream": "Panel", "config": "Configuration", "n": "n",
    "rho_effd": "rho, effective d", "rho_effd_p": "p",
    "partial_effd_given_nomd": "Partial | nominal d", "partial_p": "Partial p",
    "partial_effd_given_nomd_ceiling": "Partial | nominal d and ceiling",
    "n_full_compressors": "Full compressors", "median_r2": "Median compressibility",
    "rho_vs_published_r2": "Agreement with published compressibility"})
cp["Selection method"] = "greedy"
cp["Term library"] = "gate"
cp["Node budget"] = cp.Configuration.str.extract(r"L(\d+)").astype(float)
for _c in keep12:
    if _c not in cp.columns:
        cp[_c] = pd.NA
cp = cp[~cp.Configuration.str.startswith("PUBLISHED")]
s12 = pd.concat([s12[keep12], cp[keep12]], ignore_index=True)
add(12, "search_sensitivity", s12, 75 + 18)

# ---- S13  Representative laws ---------------------------------------------
lw = pd.read_csv(NW / "wp4-search-sensitivity/taskD_laws.csv")
s13 = lw.rename(columns={
    "id": "Landscape", "source": "Source", "eff_d": "Effective d", "nom_d": "Nominal d",
    "N": "N analysed", "library": "Term library", "r2_oof": "Held-out R2det (this run)",
    "r2_published": "Held-out R2det (published)", "n_terms": "Terms", "nodes": "Nodes",
    "n_vars": "Distinct variables", "operator_types": "Operator types",
    "train_r2_whole": "Training R2", "mean_fold_jaccard": "Mean fold-to-fold term overlap",
    "n_distinct_fold_laws": "Distinct laws across folds", "law": "Law"})
add(13, "representative_laws", s13, 14, require=["Law"])

# ---- S14  Model-class comparison -------------------------------------------
agg = pd.read_csv(NW / "wp4-search-sensitivity/taskB_aggregate.csv")
grad = pd.read_csv(NW / "wp4-search-sensitivity/taskB_gradient_by_model.csv")
g = grad[grad.stream.isin(["pooled", "pooled_n78"])] if "stream" in grad.columns else grad
g = g.groupby("model").agg({"rho_effd": "first", "rho_effd_p": "first",
                            "partial_effd_given_nomd": "first", "partial_p": "first"}).reset_index()
s14 = agg.merge(g, on="model", how="left").rename(columns={
    "model": "Model class", "n": "Landscapes", "mean_r2": "Mean held-out R2det",
    "median_r2": "Median held-out R2det", "n_r2_ge_0p7": "Full compressors (R2det >= 0.7)",
    "beats_sr": "Landscapes beating the symbolic law",
    "mean_delta_vs_sr": "Mean difference vs symbolic law",
    "median_delta_vs_sr": "Median difference vs symbolic law",
    "median_top1_regret": "Median top-1 regret",
    "better_top1_than_sr": "Better top-1 than symbolic law",
    "median_top100_overlap": "Median top-100 overlap",
    "better_top100_than_sr": "Better top-100 than symbolic law",
    "wilcoxon_p_vs_sr": "Wilcoxon p vs symbolic law",
    "rho_effd": "rho, effective d", "rho_effd_p": "p",
    "partial_effd_given_nomd": "Partial | nominal d", "partial_p": "Partial p"})
add(14, "model_class_comparison", s14, 6, require=["Model class"])

# ---- S15  Negative held-out scores, fold by fold --------------------------
# Restricted to the audited panel. The diagnostics file still carries
# smanski-nif, the dataset withdrawn during panel reconciliation; leaving it in
# made the table diagnose a landscape that appears nowhere in Table 1, and its
# fold laws print unfilled slots as "slot99=nan" -- which is exactly the
# formatting artefact Referee 2's comment 4 asks us to clear. Dropping it leaves
# the two entries whose compressibility interval reaches below zero, which is what
# the text says the table covers.
neg = pd.read_csv(NW / "wp6-tables/negative_r2_diagnostics.csv")
_dropped = sorted(set(neg.landscape) - set(EST.loc[EST.id != "smanski-nif", "id"]))
neg = neg[neg.landscape != "smanski-nif"].reset_index(drop=True)
assert not neg.astype(str).apply(lambda c: c.str.contains("=nan", na=False)).any().any(), \
    "Table S15 still contains '=nan' placeholders"
s15 = neg.rename(columns={
    "landscape": "Landscape", "trajectory": "Trajectory", "fold": "Fold",
    "n_train": "Training designs", "n_test": "Test designs", "terms": "Terms in law",
    "r2_train": "Training R2", "r2_fold_vs_own_mean": "Fold R2 vs the fold's own mean",
    "pred_min": "Predicted minimum", "pred_max": "Predicted maximum",
    "y_test_min": "Observed minimum", "y_test_max": "Observed maximum",
    "ssr_fold": "Fold squared error", "share_of_total_SStot": "Share of total variance"})
add(15, "negative_r2_folds", s15, 12)

# ---- S16  Register of headline statistics ---------------------------------
reg = pd.read_csv(NW / "wp5-confounds/taskC_headline_statistics_n78.csv")
s16 = reg.rename(columns={
    "estimand_id": "Estimand", "panel": "Panel", "description": "Description", "n": "n",
    "k_controls": "Controls (k)", "rho_median": "rho (median across trajectories)",
    "rho_min": "rho (minimum)", "rho_max": "rho (maximum)",
    "ci_lo_widest": "95% CI lower (widest)", "ci_hi_widest": "95% CI upper (widest)",
    "p_parametric_worst": "p (parametric, worst case)",
    "p_permutation_worst": "p (permutation, worst case)",
    "holm_rank": "Holm rank", "holm_threshold": "Holm threshold",
    "survives_holm": "Survives Holm-Bonferroni"})
s16.insert(1, "Resampling unit", "landscapes within panel")
add(16, "headline_register", s16, 9, require=["Estimand", "Survives Holm-Bonferroni"])

# ---- write -----------------------------------------------------------------
if problems:
    print("NOTHING WRITTEN -- %d validation problem(s):" % len(problems))
    for p in problems:
        print("  !!", p)
    sys.exit(1)

OUT.mkdir(parents=True, exist_ok=True)
for num in sorted(tables):
    name, df = tables[num]
    df.to_csv(OUT / name, index=False)
    print(f"  Table S{num:<2} {len(df):>4} rows x {len(df.columns):>2} cols  {name}")
print(f"\n{len(tables)} tables written to {OUT}")
