#!/usr/bin/env python3
"""Prepare tidy inputs for the four new revision figures.

Reads only verified artefacts under rounds/round-01/new-work and the built SI tables;
writes tidy CSVs to rounds/round-01/figures/data/.  Nothing is written unless every
assertion passes, so a partial or mis-specified panel can never reach a figure.
"""
import json
import sys
import numpy as np
import pandas as pd
from pathlib import Path
from scipy import stats

# Paths resolve from this file's location, so the script runs from any checkout.
REVROOT = Path(__file__).resolve().parents[1]   # revision/
REPO = REVROOT.parent                           # repository root
ROUND = REVROOT
NW = REVROOT
SIT = REVROOT / "si-tables"
OUT = REVROOT / "figure-data"
DROP = "smanski-nif"

out: dict[str, pd.DataFrame] = {}


def pspear(a, b, c):
    """Partial Spearman, cdl.stats.partial_spearman verbatim: rank, residualise on c, Pearson."""
    ra, rb, rc = [stats.rankdata(v) for v in (a, b, c)]
    Z = np.column_stack([np.ones_like(rc), rc])
    res = lambda u: u - Z @ np.linalg.lstsq(Z, u, rcond=None)[0]
    return float(np.corrcoef(res(ra), res(rb))[0, 1])


# ---------------------------------------------------------------- Figure 7A
raw = pd.read_csv(NW / "wp3-second-estimator/recovery_raw.csv")
assert len(raw) == 192, len(raw)
assert sorted(raw.d_eff_set.unique()) == [2, 3, 5, 9]
a = raw.melt(
    id_vars=["family", "d_eff_set", "rep"],
    value_vars=["eff_d_rf", "eff_d_perm", "eff_d_varpart", "eff_d_sobol"],
    var_name="estimator", value_name="estimate",
)
a["estimator"] = a.estimator.str.replace("eff_d_", "", regex=False)
assert a.estimate.notna().all()
out["fig7a_recovery.csv"] = a

# ---------------------------------------------------------------- Figure 7B
est = pd.read_csv(NW / "wp3-second-estimator/per_landscape_estimators.csv")
est = est[est.id != DROP].copy()
assert len(est) == 78, len(est)
# Agreement is against the PUBLISHED random-forest estimate, as the legend states and
# as Table S10 computes it -- not against the recomputed forest (they differ in the 4th dp).
b = est.melt(
    id_vars=["id", "source", "eff_d_published", "sobol_surrogate_r2_holdout"],
    value_vars=["eff_d_perm", "eff_d_varpart", "eff_d_sobol"],
    var_name="alt", value_name="alt_value",
)
b["alt"] = b.alt.str.replace("eff_d_", "", regex=False)
rho = {k: float(stats.spearmanr(est.eff_d_published, est[f"eff_d_{k}"]).statistic)
       for k in ("perm", "varpart", "sobol")}
for k, v in {"perm": 0.944, "varpart": 0.951, "sobol": 0.395}.items():
    assert abs(rho[k] - v) < 5e-4, (k, rho[k], v)
b["rho"] = b.alt.map(rho)
assert b.alt_value.notna().all()
out["fig7b_agreement.csv"] = b

# ---------------------------------------------------------------- Figure 7C
J = json.loads((NW / "wp2-pilot-validation/stats.json").read_text())
assert J["_meta"]["n_replicates_used"] == 20
psum = pd.read_csv(NW / "wp2-pilot-validation/pilot_summary.csv")
rows = []
for cond in ["p50", "frac10", "p100", "p200"]:
    p = J["prospective"][cond]
    s = psum[psum.cond == cond].drop_duplicates("landscape")
    # Retrospective baseline on exactly this condition's landscape set.
    base = pspear(s.r2_law_full.values, s.eff_d_full.values, s.nom_d_full.values)
    rows.append(dict(
        cond=cond, n_pilot=float(p["n_pilot_median"]), n_land=int(p["n_landscapes"]),
        single=p["partial_replicatewise_median"],
        single_lo=p["partial_replicatewise_p2_5"], single_hi=p["partial_replicatewise_p97_5"],
        repavg=p["partial_pooled"],
        repavg_lo=p["partial_pooled_ci"][0], repavg_hi=p["partial_pooled_ci"][1],
        retro_matched=base,
        passes=J["minimum_pilot_rule"]["evaluation"][cond]["passes"],
    ))
c = pd.DataFrame(rows)
assert abs(c.loc[c.cond == "p100", "retro_matched"].item() - (-0.6665)) < 1e-3
assert abs(c.loc[c.cond == "p200", "retro_matched"].item() - (-0.7376)) < 1e-3
assert c.loc[c.cond == "p200", "n_land"].item() == 25
out["fig7c_prospective.csv"] = c

# ---------------------------------------------------------------- Figure S2A / S2C
t2 = pd.read_csv(SIT / "TableS2_per_trajectory.csv")
assert len(t2) == 12, len(t2)
sa = pd.concat([
    pd.DataFrame(dict(landscape=t2["Landscape ID"], legacy=t2["Legacy ID"],
                      traj=f"t{i}", r2=t2[f"Compressibility, trajectory {i}"], eff_d=t2[f"Effective d, trajectory {i}"]))
    for i in (1, 2, 3)
], ignore_index=True)
assert sa.r2.notna().all() and sa.eff_d.notna().all()
out["figS2a_curated.csv"] = sa

loo = []
for traj, g in sa.groupby("traj"):
    g = g.reset_index(drop=True)
    full = float(stats.spearmanr(g.r2, g.eff_d).statistic)
    full_p = float(stats.spearmanr(g.r2, g.eff_d).pvalue)
    for i in range(len(g)):
        h = g.drop(index=i)
        loo.append(dict(traj=traj, dropped=g.legacy[i],
                        rho=float(stats.spearmanr(h.r2, h.eff_d).statistic),
                        p=float(stats.spearmanr(h.r2, h.eff_d).pvalue),
                        full_rho=full, full_p=full_p))
sc = pd.DataFrame(loo)
# On the AUDITED 12 (smanski-nif dropped) the most influential single point is
# beta-carotene, with the simulator second on every trajectory.  The pre-audit 13-landscape
# panel put the simulator first; that ordering is superseded (verification notes S19).
worst = sc.loc[sc.groupby("traj").rho.idxmax()]
assert (worst.dropped == "beta-carotene").all(), worst[["traj", "dropped"]].to_dict("records")
second = (sc[sc.dropped != "beta-carotene"].loc[
    sc[sc.dropped != "beta-carotene"].groupby("traj").rho.idxmax()])
assert (second.dropped == "vanlent-simulator").all() or \
    set(second.dropped) <= {"vanlent-simulator", "jervis-RBS", "avgfp"}, \
    second[["traj", "dropped"]].to_dict("records")
# The raw association is already non-significant on all three trajectories, before
# any landscape is dropped (p = 0.075, 0.226, 0.152).
fp = sc.groupby("traj").full_p.first()
assert (fp > 0.05).all(), fp.to_dict()
assert abs(fp["t1"] - 0.0754) < 1e-3 and abs(fp["t3"] - 0.1517) < 1e-3, fp.to_dict()
out["figS2c_loo.csv"] = sc

# ---------------------------------------------------------------- Figure S2B
lad = pd.read_csv(SIT / "TableS6_confound_ladder.csv")
keep = ["A0_raw_effd", "A0b_effd_given_nomd", "A3_effd_given_r2bb", "A4_effd_given_all4"]
sb = lad[(lad.Panel == "curated") & (lad.Specification.isin(keep))].copy()
assert len(sb) == 12, len(sb)
sb["spec"] = pd.Categorical(sb.Specification, categories=keep, ordered=True)
assert sb["95% CI lower"].notna().all()
out["figS2b_ladder.csv"] = sb

# ---------------------------------------------------------------- Figure S3
cfg = pd.read_csv(NW / "wp4-search-sensitivity/taskA_r2_by_config.csv")
assert cfg.id.nunique() == 78 and len(cfg) == 1872, (cfg.id.nunique(), len(cfg))
s3 = (cfg.assign(full=cfg.r2 >= 0.7)
         .groupby(["selector", "library", "budget"], as_index=False)
         .agg(n_full=("full", "sum"), n=("full", "size")))
assert (s3.n == 78).all()
g = s3[(s3.selector == "greedy") & (s3.library.isin(["inter", "inter_nl"]))]
assert g[g.budget <= 10].n_full.max() == 1, g[g.budget <= 10].n_full.tolist()
assert set(g[g.budget == 14].n_full) <= {3, 5} and set(g[g.budget == 20].n_full) <= {4, 5}
out["figS3_budget_rarity.csv"] = s3

# ---------------------------------------------------------------- Figure S4
hp = pd.read_csv(NW / "wp4-search-sensitivity/taskD_heldout_predictions.csv")
laws = pd.read_csv(SIT / "TableS13_representative_laws.csv")
assert hp.id.nunique() == 14, hp.id.nunique()
out["figS4_heldout.csv"] = hp
out["figS4_laws.csv"] = laws

# ---------------------------------------------------------------- Figure 2 (regenerated)
# The submitted Figure 2 mixed rounds: panel A came from round-03 anchor_table.csv while
# panel B already used the audited population.  Both panels are now built from the audited
# 78, as SI S5 states.  fig3_population.csv is read-only input from the analysis repo; its
# r2_law and r2_bb agree with per_landscape_estimators.csv to the last digit on all 78.
POP = pd.read_csv(REPO / "figures" / "data" / "fig3_population.csv")
pop = POP[POP.id.isin(set(est.id))].copy()
assert len(pop) == 78, len(pop)
chk = est.merge(POP[["id", "r2_law", "r2_bb"]], on="id", suffixes=("_e", "_p"))
assert np.abs(chk.r2_law_e - chk.r2_law_p).max() == 0, "panel B disagrees with the estimator file"
assert np.abs(chk.r2_bb_e - chk.r2_bb_p).max() == 0
assert set(pop.domain) == {"protein", "metabolic", "simulator"}, set(pop.domain)
out["fig2b_population.csv"] = pop[["id", "domain", "r2_law", "r2_bb", "eff_d", "N"]]

ANCHORS = ["beta-carotene", "isoprenol", "limonene", "tryptophan"]
a2 = pop[pop.id.isin(ANCHORS)].copy()
assert len(a2) == 4, sorted(a2.id)
a2["lam"] = a2.r2_law / a2.r2_bb
# The claim the panel makes: a high ratio can sit on a low absolute score.
assert a2.loc[a2.id == "isoprenol", "lam"].item() > 0.9
assert a2.loc[a2.id == "isoprenol", "r2_law"].item() < 0.5
assert a2.loc[a2.id == "tryptophan", "lam"].item() < 0, "tryptophan ratio is no longer negative"
out["fig2a_anchors.csv"] = a2[["id", "r2_law", "r2_bb", "lam"]]

# ------------------------------------------------- Figures 4 and 5 (regenerated)
# Both read fig3_population.csv in the submitted build, which carries 82 rows: their
# images therefore showed the pre-de-duplication panel while their legends had already
# been restated to 78.  Figure 4 also hard-coded "n == 82", rho = -0.69 and -0.15 as
# in-figure text, and its panel D named "all 69" and "15 other studies".
assert np.abs(pop.eff_d.values - est.set_index("id").loc[pop.id].eff_d_published.values).max() < 5e-3
out["fig4_population.csv"] = pop[["id", "domain", "eff_d", "nom_d", "r2_law", "r2_bb", "N"]]

PART = pd.read_csv(NW / "wp5-confounds/taskA_partial_correlations_n78.csv")
AXIS = {"A0b_effd_given_nomd": "effective d", "A7_nomd_given_effd": "nominal d"}
pc = PART[PART.label.isin(AXIS) & PART.panel.isin(["curated", "ProteinGym"])].copy()
pc["axis"] = pc.label.map(AXIS)
pc["stream"] = pc.panel.replace({"curated": "curated panel", "ProteinGym": "ProteinGym"})
assert len(pc) == 12, len(pc)          # 2 labels x 2 streams x 3 trajectories
out["fig4_partials.csv"] = pc[["stream", "axis", "traj", "rho", "n"]]

pooled = PART[PART.panel == "pooled_n78"]
ann = pd.DataFrame([
    dict(panel="effective d", rho=pooled.loc[pooled.label == "A0_raw_effd", "rho"].median(),
         lo=pooled.loc[pooled.label == "A0_raw_effd", "rho"].min(),
         hi=pooled.loc[pooled.label == "A0_raw_effd", "rho"].max(), n=78),
    dict(panel="nominal d", rho=pooled.loc[pooled.label == "A6_raw_nomd", "rho"].median(),
         lo=pooled.loc[pooled.label == "A6_raw_nomd", "rho"].min(),
         hi=pooled.loc[pooled.label == "A6_raw_nomd", "rho"].max(), n=78),
])
assert abs(ann.loc[0, "rho"] - (-0.7358)) < 5e-4, ann.loc[0, "rho"]
assert abs(ann.loc[1, "rho"] - (-0.1586)) < 5e-4, ann.loc[1, "rho"]
out["fig4_annot.csv"] = ann

DR = json.loads((NW / "wp1-panel-reconciliation/dedup_report.json").read_text())
tiers = {}
for t in ("t1", "t2", "t3"):
    for row in DR["after"][t]["pseudorep"]:
        tiers.setdefault(row["level"], []).append(row["rho"])
TIER_N = {"pooled (all 66)": 66, "Tsuboyama within-protocol": 50,
          "12 other studies": 16, "study-collapsed": 13}
assert set(tiers) == set(TIER_N), (sorted(tiers), sorted(TIER_N))
ps = pd.DataFrame([dict(level=k, rho=float(np.median(v)), n=TIER_N[k]) for k, v in tiers.items()])
for lvl, want in (("pooled (all 66)", -0.868), ("Tsuboyama within-protocol", -0.902),
                  ("12 other studies", -0.738), ("study-collapsed", -0.764)):
    got = ps.loc[ps.level == lvl, "rho"].item()
    assert abs(got - want) < 6e-4, (lvl, got, want)
out["fig4_pseudorep.csv"] = ps

low = pop[pop.eff_d <= 6]
# The legend says 18-20 landscapes depending on trajectory, exactly one reaching 0.7.
assert 18 <= len(low) <= 20, len(low)
assert int((low.r2_law >= 0.7).sum()) == 1, int((low.r2_law >= 0.7).sum())
out["fig5a_loweffd.csv"] = low[["id", "domain", "eff_d", "r2_law"]]

# ---------------------------------------------------------------- write
OUT.mkdir(parents=True, exist_ok=True)
for name, df in out.items():
    df.to_csv(OUT / name, index=False)
    print(f"  {name:28s} {len(df):6d} rows x {df.shape[1]:2d} cols")
print(f"\nwrote {len(out)} files to {OUT}")
print(f"estimator agreement rho: " + ", ".join(f"{k}={v:.3f}" for k, v in rho.items()))
print("fig7c:")
print(c[["cond", "n_pilot", "n_land", "single", "repavg", "retro_matched", "passes"]].to_string(index=False))
