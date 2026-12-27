# WP-1 findings: panel reconciliation and de-duplication

Closes Editor 2.1, Editor 2.2, R2 2.5, R2 2.6, R2 4.6. Feeds R2 5.2 and R3 2.1.

All numbers below come from code in this directory, run on the de-duplicated panel.
Scripts: `dedup_population.py`, `study_bootstrap.py`, `dedup_direction.py`.
Artefacts: `dedup_report.{md,json}`, `study_bootstrap.{md,json}`,
`dedup_direction.{md,csv,json}`, `population_{before,after}_t{1,2,3}.csv`,
`encoding_comparison.csv`.

---

## 1. The editor was right: three datasets were double-counted

Editor point 2 named Sarkisyan's avGFP, Wu's GB1 and "maybe Bryant/Sinai's AAV capsid".
All three are confirmed duplicates. The ProteinGym panel and the curated panel each
contained them:

| ProteinGym assay | curated row |
|---|---|
| `GFP_AEQVI_Sarkisyan_2016` | `avgfp` |
| `CAPSD_AAV2S_Sinai_2021` | `aav` |
| `SPG1_STRSG_Wu_2016` | `gb1` |

`poelwijk` was checked and is **not** duplicated.

**The true panel is n = 79, not 82** (13 curated + 66 ProteinGym). Every count, figure
and table in the manuscript needs this correction; the audit list is in WP-6's
`consistency-audit.md`.

## 2. De-duplication strengthens every headline number

Median [min, max] over the three random-seed trajectories:

| statistic | before (n=82) | after (n=79) |
|---|---|---|
| pooled ρ(compressibility, effective d) | −0.695 [−0.721, −0.687] | **−0.742** [−0.770, −0.735] |
| pooled ρ(compressibility, nominal d) | −0.152 [−0.174, −0.147] | −0.181 [−0.202, −0.174] |
| curated partial ρ(eff d \| nom d) | −0.705 [−0.724, −0.622] | −0.705 [−0.724, −0.622] |
| curated partial ρ(nom d \| eff d) | +0.550 [+0.509, +0.601] | +0.550 [+0.509, +0.601] |
| ProteinGym partial ρ(eff d \| nom d) | −0.819 [−0.821, −0.801] | **−0.882** [−0.884, −0.866] |
| ProteinGym partial ρ(nom d \| eff d) | +0.332 [+0.301, +0.345] | +0.338 [+0.302, +0.352] |

The curated partials are unchanged because the duplicates were removed from the
ProteinGym side, leaving the curated 13 intact.

**Why this is not cherry-picking, and how to say so in the letter.** The three
landscapes were identified by *dataset identity* — matching assay identifiers against
curated dataset names — not by inspecting their residuals, and they were named by the
editor before we looked at the effect of removing them. The authors did not choose
which points to drop; the editor did. This is worth stating plainly, because
"de-duplication improved all your numbers" is otherwise an obvious thing for a
returning referee to be suspicious of.

## 3. It does not matter which copy we keep

We kept the curated copy and dropped the ProteinGym assay. The alternative — keep the
ProteinGym copy, drop the curated row (13 → 10 curated) — gives essentially the same
answer, so the de-duplication is not doing argumentative work:

| variant | n | pooled ρ(effective d) |
|---|---|---|
| no de-duplication | 82 | −0.695 [−0.721, −0.687] |
| keep curated (adopted) | 79 | −0.742 [−0.770, −0.735] |
| keep ProteinGym | 79 | −0.740 [−0.765, −0.737] |

Full table including both panels' partials in `dedup_direction.md`.

## 4. The study-label bug is cosmetic — the analysis was always correct

Editor point 2's second half is right that Table S1 labels non-Tsuboyama entries by
organism code (`AEQVI`, `HUMAN`, `YEAST`, …) rather than by study, which blocks
verification of the pseudoreplication analysis.

**But the bug is in the table generator only, not in the analysis.**

- `tables/make_tables.py` (line ~115) uses `i.split("_")[1]` → organism code. Display only.
- `scripts/build_figure_data.py` (line ~132) uses `d["id"].str.extract(r"_([A-Za-z0-9]+_\d{4})")`
  → proper study labels. **This is what the analysis actually ran.**

Re-running that regex over the 69 assay identifiers returns exactly 15 distinct
non-Tsuboyama studies (Aakre_2015, Araya_2012, Chen_2023, Ding_2023, Faure_2021,
Melamed_2013, Olson_2014, Pokusaeva_2019, Sarkisyan_2016, Seuma_2022, Sinai_2021,
Somermeyer_2022, Staller_2018, Weng_2022, Wu_2016) and 16 study-collapsed groups —
matching the manuscript exactly.

So the published pseudoreplication numbers stand; only the table display was wrong.
WP-6 fixes the generator. The response letter should say this explicitly rather than
letting the editor assume the analysis was compromised.

## 5. Pseudoreplication, four levels, recomputed (t3)

| level | n before | ρ before | n after | ρ after |
|---|---|---|---|---|
| pooled | 69 | −0.780 | 66 | −0.853 |
| Tsuboyama within-protocol | 50 | −0.896 | 50 | −0.896 |
| other studies | 19 | −0.468 | 16 | −0.715 |
| study-collapsed | 16 | −0.438 | 13 | −0.764 |

## 6. ⚠ The honest caveat: the study-collapsed estimate is imprecise

This is the finding the authors most need to see, and it cuts against a confident
reading of §5. Study-level bootstrap, 10,000 replicates, resampling **study groups**
rather than assays (this is what R2 5.2 asked for):

| traj | | n groups | ρ | 95% CI | P(ρ ≥ 0) |
|---|---|---|---|---|---|
| t1 | before | 16 | −0.476 | [−0.904, **+0.132**] | 0.064 |
| t1 | after | 13 | −0.714 | [−0.949, −0.153] | 0.009 |
| t2 | before | 16 | −0.532 | [−0.937, **+0.089**] | 0.047 |
| t2 | after | 13 | −0.830 | [−0.978, −0.390] | 0.002 |
| t3 | before | 16 | −0.438 | [−0.931, **+0.197**] | 0.090 |
| t3 | after | 13 | −0.764 | [−0.967, −0.250] | 0.004 |

Two things follow.

**(a) As submitted, the most conservative estimate was not distinguishable from zero.**
The published study-collapsed ρ = −0.438 had a bootstrap CI crossing zero. Had a
referee asked for this interval, the paper's own most-conservative number would not
have supported the claim. It does now, but only after de-duplication.

**(b) Even after de-duplication the interval is very wide** (width 0.59–0.80). At 13
study groups the point estimate is poorly determined: −0.76 is consistent with
anything from −0.25 to −0.97. **The revised manuscript should report the interval and
should not lean on the point estimate.** Recommended phrasing: the study-collapsed
association is negative in every trajectory and excludes zero, but its magnitude is
imprecisely estimated at this number of independent studies.

Reassuringly, no single study carries it — leave-one-study-out moves ρ by at most
0.15, and dropping Araya_2012 *strengthens* it to −0.85/−0.94/−0.92, so Araya is the
weakest-fitting study rather than a driver.

## 7. Effective d never exceeds nominal d (answers R2 2.5)

R2 asked us to "explain any cases where estimated d_eff exceeds nominal d". Checked
all 79 rows across all three trajectories: **there are none, and there cannot be.**
The participation ratio 1/Σpᵢ² over design-variable groups is bounded above by the
number of groups, with equality only under a perfectly uniform importance
distribution. State the bound in the Methods; it answers the question completely.

## 8. ~~The duplicates answer R2 2.6 on encoding comparability~~ — **WITHDRAWN, see below**

**This section was wrong and is retained only so the error is traceable.** It claimed the three
duplicated landscapes were the same assay under two *different* encodings (curated design-matrix
vs ProteinGym mutation-list), and concluded that effective dimensionality is encoding-invariant
while compressibility is not.

WP-4 tested the premise directly and it is false. For GB1 the two loaders build **byte-identical
design matrices** — 76 columns either way, `design_matrices_identical = True` at every
trajectory and cap. There is no encoding difference to compare.

**The entire difference is the subsample cap**, 2,000 for the curated pipeline against 1,500 for
ProteinGym, which alone reproduces the published pair exactly:

| traj | cap 2000 (curated) | cap 1500 (ProteinGym) | published pair |
|---|---|---|---|
| t2 | +0.0295 | −0.3866 | +0.030 / −0.387 ✓ |
| t3 | −0.1139 | −0.4565 | −0.114 / −0.457 ✓ |

**The real finding is more serious than the one it replaces: per-landscape compressibility near
the cap is dominated by subsampling noise.** Over 20 random subsamples GB1's compressibility has
**SD 0.187, range [−0.488, +0.298]** at n = 1500 (15 of 20 seeds negative), falling to SD 0.067
at n = 2000. A single trajectory's compressibility for such a landscape is not a stable quantity,
and the revision should say so rather than quoting one number per landscape as if it were.

**Consequence for R2 2.6.** The referee asked whether d_eff is comparable across one-hot and
mutation-list encodings. The honest answer is now simpler: **both pipelines use the same one-hot
encoding**, so the panel contains no such contrast to report. The two drivers differ in their
subsample cap, not in how they encode. Say that plainly and document both caps.

## 9. Compression stays rare

- Full compressors (R²det ≥ 0.7): 1 → 1 (β-carotene only)
- Landscapes with effective d ≤ 6: 19 → 18, of which fully compressing: 1 → 1

The "necessary but not sufficient" conclusion is unaffected.

---

## Outstanding in this package

- **R3 2.1** — regenerate Figure 2 on the unified round-08 pipeline (decision D-4), so
  the tryptophan value appears once rather than as 0.33 in Figure 2A and −0.27 in
  Table 1. Blocked on nothing; queued behind the ProteinGym re-run for CPU.
- Feed §6's intervals into WP-5 so the statistics table carries one consistent set.
- Feed §8 into WP-4 as a worked example of encoding-dependent search outcomes.
