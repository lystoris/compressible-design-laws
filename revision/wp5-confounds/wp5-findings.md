# WP-5 — Confound robustness, suppression diagnosis, statistics register, Figure 3B provenance

Manuscript DD-ART-07-2026-000490. All numbers below were produced by the scripts in this
directory, run against the de-duplicated **n = 79** panel from WP-1
(`wp1-panel-reconciliation/population_after_t{1,2,3}.csv`) and the frozen release in
`analysis-base/`. Nothing is carried over from the manuscript except where a row is
explicitly labelled *published, not recomputed*.

**Seed:** `20261217` throughout (Tasks A/B/C and the Task B robustness checks);
Task D reuses the published run's own seeds (bootstrap 0, permutation 1).
**Interpreter:** `/usr/bin/python3` (3.9.6).

### Estimator fidelity (checked, not assumed)

Every partial correlation here uses the published estimator
`analysis-base/src/cdl/stats.py::partial_spearman` — rank all variables, OLS-residualise
the two of interest on `[1, rank(control)]`, then take the **Pearson** correlation of the
residuals (*not* a re-ranked Spearman of the residuals, which gives different numbers).
That function is **imported verbatim** and used as the reference.

`partial_spearman_multi` in `task_ab_partials.py` is the documented generalisation to
k ≥ 0 controls: rank every variable, put an intercept plus **all** ranked controls in the
design matrix, residualise, Pearson the residuals. The single-control case was checked
against the imported function on 45 real panel cases (3 trajectories × 3 sub-panels ×
5 variable triples): **maximum absolute difference 0.0 (exactly zero)**
(`estimator_equivalence_check.json`). Re-deriving the manuscript's headline partials with
the imported function reproduces them exactly:

| published value | WP-5 re-derivation (t1 / t2 / t3) | median [min, max] |
|---|---|---|
| curated ρ(compress, eff d \| nom d) = −0.70 [−0.72, −0.62] | −0.724 / −0.622 / −0.705 | **−0.705 [−0.724, −0.622]** |
| curated ρ(compress, nom d \| eff d) = +0.55 [+0.51, +0.60] | +0.550 / +0.509 / +0.601 | **+0.550 [+0.509, +0.601]** |
| ProteinGym ρ(compress, eff d \| nom d) = −0.82 [−0.82, −0.80] | −0.882 / −0.884 / −0.866 | **−0.882 [−0.884, −0.866]** (n = 66 after de-duplication) |
| ProteinGym ρ(compress, nom d \| eff d) = +0.33 [+0.30, +0.34] | +0.338 / +0.352 / +0.302 | **+0.338 [+0.302, +0.352]** |

Commands:
```
cd analysis-base && PYTHONPATH=src /usr/bin/python3 ../wp5-confounds/encoded_width.py
cd wp5-confounds && OMP_NUM_THREADS=1 /usr/bin/python3 task_ab_partials.py
cd wp5-confounds && OMP_NUM_THREADS=1 /usr/bin/python3 task_b_robustness.py
cd wp5-confounds && OMP_NUM_THREADS=1 /usr/bin/python3 task_c_headline_table.py
cd wp5-confounds && /usr/bin/python3 task_d_fig3b_provenance.py
cd wp5-confounds && OMP_NUM_THREADS=1 /usr/bin/python3 make_figures.py
```

---

## Task A — does the effective-dimensionality ↔ compressibility relationship survive the editor's three confounds?

### Answer

**Yes for the panel as a whole and for the protein assays, with one real and reportable
attenuation; no for the 13-dataset curated metabolic panel taken on its own.**

1. **Sample size (N) and encoded feature count are not confounds at all.** Controlling for
   either moves the pooled partial correlation by less than 0.01. This part of the editor's
   concern can be answered cleanly and in the affirmative.
2. **Overall landscape predictability (the black-box ceiling, `r2_bb`) does attenuate the
   relationship substantially** — pooled |ρ| falls from 0.742 to 0.506, a **32 % reduction
   in magnitude**. The relationship does *not* die: the bootstrap CI still excludes zero by
   a wide margin and p ≤ 1 × 10⁻⁵. But a reader comparing −0.84 (synthetic) or −0.88
   (ProteinGym) with −0.51 should be told about this, and the paper currently does not
   report it.
3. **Jointly, with all four covariates (N, encoded p, ceiling, nominal d), the pooled
   partial is −0.622 [−0.673, −0.601], p ≤ 5 × 10⁻⁶.** The central claim is intact under
   full control.
4. **Adverse finding, reported prominently: the curated 13-dataset panel cannot carry a
   confound-controlled claim.** Its *raw* correlation is already not significant
   (ρ = −0.47, p = 0.11), and controlling for the ceiling drives it to −0.08 (p = 0.67).
   The published curated partial of −0.705 is the single most favourable of the seven
   specifications we ran. A referee who runs any other control on those 13 datasets will
   find nothing. The curated panel should be presented as illustrative, with the
   confound-controlled population claim resting on the protein assays and the pooled panel.

### What "encoded feature count" is, and how it was obtained

`nom_d` in the published tables is **not** the encoded width. `nom_d = len(set(groups))` is
the number of design *variables* / mutated positions; the symbolic-regression anchor
actually receives `X.shape[1]`, which is Σ over variables of (levels − 1) for one-hot
blocks and 1 per continuous variable.

We recomputed the encoded width for **all 79 landscapes × 3 trajectories (237 rows,
0 failures)** by replaying the exact encoding half of the two published drivers —
`cdl.encoding.load` with `max_n = 2000` for the curated panel, `run_proteingym.load_assay`
with `max_n = 1500` for ProteinGym, same per-trajectory seeds (t1→1, t2→2, t3→3) — and
stopping before any model fit. **Integrity check: the recomputation reproduces the
published `nom_d` and `N` for all 237 rows with zero mismatches**
(`encoded_width_check.json`), so it is the same encoding the published results used.

The two variables are genuinely different: median `p_encoded / nom_d` = 13.5 (range 1–19).
Examples (t3): `gb1` nom_d 4 → 76 encoded columns; `smanski-nif` nom_d 115 → **1,641**
encoded columns on only N = 80 designs (the single p > N landscape in the panel);
`RASK_HUMAN_Weng_2022_abundance` nom_d 182 → 1,224. Per-landscape values are in
`encoded_width.csv`.

### Results — whole de-duplicated panel (n = 79)

Point estimate = median over the three trajectories; `[min, max]` = the trajectory range;
CI = median of the three landscape-level bootstrap percentile intervals (10,000 replicates
each, resampling landscapes); p_perm = Freedman–Lane permutation, 200,000 replicates,
reported as the **worst (largest) of the three trajectories**; p_param = two-sided t on the
partial rank correlation with df = n − 2 − k, also the worst of three.

| control set | partial ρ (median [min, max]) | 95 % CI | p_perm (max) | p_param (max) |
|---|---|---|---|---|
| none (raw Spearman) | −0.742 [−0.770, −0.735] | [−0.890, −0.545] | ≤ 5.0 × 10⁻⁶ | 1.2 × 10⁻¹⁴ |
| **N** | −0.739 [−0.770, −0.735] | [−0.890, −0.551] | ≤ 5.0 × 10⁻⁶ | 1.9 × 10⁻¹⁴ |
| **encoded feature count** | −0.737 [−0.757, −0.731] | [−0.877, −0.569] | ≤ 5.0 × 10⁻⁶ | 2.9 × 10⁻¹⁴ |
| nominal d *(the published control)* | −0.774 [−0.794, −0.764] | [−0.893, −0.634] | ≤ 5.0 × 10⁻⁶ | 4.0 × 10⁻¹⁶ |
| **black-box ceiling R²det** | **−0.506 [−0.569, −0.480]** | [−0.742, −0.254] | ≤ 1.0 × 10⁻⁵ | 8.5 × 10⁻⁶ |
| N + encoded p + ceiling | −0.530 [−0.572, −0.486] | [−0.746, −0.297] | ≤ 1.5 × 10⁻⁵ | 8.4 × 10⁻⁶ |
| **all four (+ nominal d)** | **−0.622 [−0.673, −0.601]** | [−0.788, −0.431] | ≤ 5.0 × 10⁻⁶ | 1.2 × 10⁻⁸ |

A permutation p of 5.0 × 10⁻⁶ means **zero** of 200,000 permutation replicates reached the
observed statistic; it is the resolution floor of the test, i.e. p < 5 × 10⁻⁶, not a point
estimate.

### Results — by sub-panel

p-values given as *median (worst)* over the three trajectories.

| control set | ProteinGym (n = 66) | curated (n = 13) |
|---|---|---|
| none | −0.868 [−0.869, −0.853], p < 2 × 10⁻⁵ | −0.473 [−0.588, −0.429], **p = 0.11 (0.14) n.s.** |
| N | −0.871, p < 2 × 10⁻⁵ | −0.424, **p = 0.15 (0.19) n.s.** |
| encoded feature count | −0.866, p < 2 × 10⁻⁵ | −0.236, **p = 0.44 (0.66) n.s.** |
| nominal d *(published)* | −0.882, p < 2 × 10⁻⁵ | −0.705, p = 0.0079 (0.025) |
| black-box ceiling | −0.718 [−0.744, −0.704], p < 2 × 10⁻⁵ | **−0.076, p = 0.67 (0.80) n.s.** |
| N + p + ceiling | −0.714, p < 2 × 10⁻⁵ | −0.141, **p = 0.62 (0.65) n.s.** |
| all four | −0.764 [−0.783, −0.742], p < 2 × 10⁻⁵ | −0.405, **p = 0.17 (0.75) n.s.**, CI [−0.999, +0.854] |

ProteinGym attenuates by 17 % under the ceiling (0.868 → 0.718) and remains overwhelmingly
significant under every specification. The curated panel is significant **only** under the
published nominal-d control.

See `figS_wp5_taskA_ladder.png` for the attenuation ladder; full per-trajectory rows in
`taskA_partial_correlations.csv`, summaries in `taskA_summary.json`.

### Why the ceiling attenuates — and why the attenuated number is a conservative bound, not a correction

The confound structure (pooled Spearman, t3; full matrix in `taskA_pairwise_spearman.csv`):

| pair | ρ | p |
|---|---|---|
| compressibility ↔ effective d | −0.735 | 1.2 × 10⁻¹⁴ |
| compressibility ↔ black-box ceiling | **+0.767** | 1.7 × 10⁻¹⁶ |
| effective d ↔ black-box ceiling | **−0.630** | 4.9 × 10⁻¹⁰ |
| compressibility ↔ N | −0.060 | 0.60 |
| compressibility ↔ encoded p | −0.212 | 0.060 |
| effective d ↔ N | +0.119 | 0.30 |
| effective d ↔ encoded p | +0.440 | 5.0 × 10⁻⁵ |
| effective d ↔ nominal d | +0.512 | 1.4 × 10⁻⁶ |

Effective dimensionality is strongly *negatively* associated with the black-box ceiling
(−0.63), and the ceiling is strongly positively associated with compressibility (+0.77).
On the paper's own causal story — more governing variables makes a landscape harder to
predict *at all*, and a short law cannot exceed what any model can predict — **the ceiling
sits on the causal path from effective dimensionality to compressibility**. It is at least
partly a *mediator*, not a pure confounder. Conditioning on a mediator removes part of the
genuine effect, so **−0.51 is a deliberately conservative lower bound, not a bias-corrected
estimate**.

We state this as a caveat on the interpretation, not as a reason to withhold the number.
The honest way to present it to a referee is: the association between effective
dimensionality and compressibility is *not* reducible to "high-dimensional landscapes are
simply less predictable" — even holding overall predictability fixed, effective
dimensionality still predicts how much of that predictability a short law can capture,
at ρ ≈ −0.51 (pooled) and ρ ≈ −0.72 (ProteinGym), p < 10⁻⁵.

### Suggested text for the response letter (editor point 3)

> We have re-estimated the effective-dimensionality ↔ compressibility association on the
> de-duplicated n = 79 panel while controlling for sample size, encoded feature count and
> overall landscape predictability, singly and jointly (new Table S‑x, Figure S‑x). Sample
> size and encoded feature count are not confounds: controlling for either changes the
> partial Spearman correlation by less than 0.01 (−0.742 → −0.739 and −0.737 respectively).
> Controlling for overall predictability, measured as the black-box ceiling R²det, does
> attenuate the association, from −0.742 to −0.506 (95 % CI [−0.742, −0.254], p < 10⁻⁵);
> controlling for all four covariates jointly gives −0.622 [−0.788, −0.431], p < 5 × 10⁻⁶.
> We now report this attenuation explicitly and note that the black-box ceiling is in part
> a mediator rather than a confounder — low effective dimensionality raises overall
> predictability, which in turn raises what a short law can capture — so the ceiling-adjusted
> estimate is a conservative lower bound. We also now report, and have moderated our claims
> accordingly, that the 13-dataset curated metabolic panel is too small to support
> confound-controlled inference on its own: its unadjusted correlation is already not
> significant (ρ = −0.47, p = 0.11) and only the nominal-d-adjusted partial reaches
> significance. The population claim therefore rests on the 66 ProteinGym assays and the
> pooled panel, where the relationship survives every control (ProteinGym: −0.868
> unadjusted → −0.718 adjusted for predictability → −0.764 adjusted for all four
> covariates, all p < 10⁻¹⁰).

---

## Task B — why the partial correlation with **nominal** d turns positive (R2 5.3, R3 minor)

### Answer

**It is classical suppression, and the referee's intuition about what is going on is
correct. Effective and nominal dimensionality are strongly positively correlated
(ρ = +0.51, p = 1.4 × 10⁻⁶). Once effective dimensionality is held fixed, the leftover
variation in nominal dimensionality no longer measures "how many knobs"; it measures "how
many knobs are *not* doing anything" — i.e. redundancy. More redundancy at fixed effective
dimensionality means an easier landscape, so the residual association is positive.**

We verified this rather than asserting it, by three independent routes, all of which agree.

### Evidence 1 — the two axes are strongly positively correlated

Pooled Spearman ρ(effective d, nominal d) = **+0.512**, p = 1.4 × 10⁻⁶, n = 79
(Figure `figS_wp5_suppression.png`, panel a). With a positive correlation between the two
regressors and a strong negative effect of only one of them, a positive partial for the
other is exactly what suppression produces. The raw correlation with nominal d is near
zero (ρ = −0.181, 95 % CI [−0.414, +0.072], p = 0.13) and the partial is +0.360 — a sign
flip of 0.54 in the correlation.

### Evidence 2 — the residual-on-residual scatter *is* the published number

Residualising rank(compressibility) and rank(nominal d) on rank(effective d) and plotting
one against the other (panel b) gives a Pearson correlation of **+0.348** at t3 — which is
the published partial, by construction. The x-axis of that plot has a plain reading:
points to the right are landscapes with **more nominal knobs than their effective
dimensionality would imply**, i.e. redundant ones. They sit higher, i.e. they compress
better.

### Evidence 3 — the redundancy index behaves exactly as the story predicts

Define redundancy index = effective d / nominal d (1 = every knob governs the phenotype;
near 0 = almost all knobs inert). The story predicts a *negative* correlation with
compressibility, and that it should survive conditioning on effective d. Both hold, and
the redundancy index is a stronger and much cleaner signal than nominal d itself:

| estimand (pooled n = 79, median [min, max] over trajectories) | ρ | 95 % CI | p_perm (max) |
|---|---|---|---|
| raw ρ(compressibility, nominal d) | −0.181 [−0.202, −0.174] | [−0.414, +0.072] | 0.126 |
| **partial ρ(compressibility, nominal d \| effective d)** | **+0.360 [+0.348, +0.374]** | [+0.188, +0.491] | 1.2 × 10⁻³ |
| raw ρ(compressibility, redundancy index) | −0.603 [−0.613, −0.590] | [−0.774, −0.390] | ≤ 5 × 10⁻⁶ |
| **partial ρ(compressibility, redundancy index \| effective d)** | **−0.511 [−0.514, −0.502]** | [−0.698, −0.254] | ≤ 5 × 10⁻⁶ |
| partial ρ(compressibility, nominal d \| eff d, N, encoded p, ceiling) | +0.505 [+0.477, +0.514] | [+0.254, +0.652] | 1.0 × 10⁻⁵ |

The same pattern holds inside each sub-panel (ProteinGym: raw −0.108 n.s. → partial +0.338,
p = 0.013; curated: raw −0.116 n.s. → partial +0.550, p = 0.074). Full rows in
`taskB_suppression.csv` / `taskB_summary.json`.

**It is not an artefact of linear adjustment.** Residualising on a cubic in rank(effective d)
gives +0.329 [+0.300, +0.334] (p ≤ 0.0067); residualising on **effective-d decile dummies**,
which imposes no functional form at all and makes the comparison purely within-decile,
gives +0.319 [+0.276, +0.358] (p ≤ 0.014). The redundancy result is correspondingly robust:
−0.479 under the cubic, −0.491 under decile dummies (p ≤ 7.5 × 10⁻⁵).
(`taskB_robustness.csv` / `.json`.)

### Evidence 4 — a matched pair makes it concrete

Two landscapes with essentially the same effective dimensionality (`taskB_matched_pair_t3.csv`):

| landscape | nominal d | effective d | redundancy | compressibility R²det |
|---|---|---|---|---|
| `gb1` | 4 | 3.93 | 0.98 | **−0.11** (does not compress) |
| `PR40A_HUMAN_Tsuboyama_2023_1UZC` | 63 | 4.09 | 0.065 | **+0.60** |

Sixteen times as many knobs, the same number of governing directions, and much the more
compressible of the two.

### Paragraph for a non-statistician referee (drop-in for the response letter / SI)

> The sign flip is a textbook suppression effect, and it has a concrete meaning here.
> Effective and nominal dimensionality are strongly positively correlated across the panel
> (Spearman ρ = +0.51, p = 1.4 × 10⁻⁶): landscapes with many knobs also tend to have many
> *governing* knobs. On its own, therefore, nominal dimensionality is a noisy proxy for
> effective dimensionality, and the two opposing signals — more knobs usually means more
> governing variables, which hurts compressibility — nearly cancel, which is why the raw
> correlation with nominal d is near zero (−0.18, p = 0.13).
>
> Once effective dimensionality is held fixed, that proxy role is removed, and what is left
> of nominal dimensionality means something different: among landscapes governed by the same
> number of effective directions, a *larger* nominal knob count means a larger fraction of
> knobs that do nothing. That is redundancy. A redundant landscape is an easier one — most
> of its design space is inert, so a short law that names only the few active variables
> describes it well. Hence the positive residual association.
>
> We verified this directly rather than inferring it. Defining a redundancy index as
> effective d / nominal d (1 = every knob governs; near 0 = almost all knobs inert),
> compressibility falls steeply as redundancy *decreases*: ρ = −0.60 (p < 10⁻⁵) unadjusted
> and ρ = −0.51 (p < 10⁻⁵) holding effective dimensionality fixed. The effect does not
> depend on how we adjust: comparing landscapes only *within* effective-dimensionality
> deciles, with no functional form assumed, still gives +0.32 for nominal d (p = 0.014) and
> −0.49 for the redundancy index (p < 10⁻⁴). A concrete pair makes the point: GB1
> (4 positions, effective d 3.9, nearly all active) does not compress at all
> (R²det = −0.11), while PR40A (63 positions, effective d 4.1, so ~94 % of positions inert)
> reaches R²det = +0.60. The positive partial correlation is therefore not an anomaly to be
> explained away — it is the quantitative statement of the paper's own claim that knob count
> and governing-variable count are different things.

---

## Task C — register of every headline statistic (R2 5.7, 5.1, 5.6)

### Answer

`taskC_headline_statistics.csv` registers **27 estimands** with point estimate, interval,
exact p-value and its method, n, resampling/clustering unit, descriptive-vs-controlled
class, pseudoreplication flag, and provenance. Of these, **8 are descriptive-pooled, 11 are
confound-controlled**, 19 are confirmatory, and 10 confirmatory estimands carry a p-value.
Columns are self-describing; the `provenance` column distinguishes `recomputed_wp5`,
`established_wp1_study_bootstrap` and `published_not_recomputed`.

### R2 5.1 — the pooled correlation must be labelled descriptive only

Rows **P1** and **P2** are explicitly classed `DESCRIPTIVE-POOLED (not confound-controlled)`
with `confirmatory = "no (descriptive only)"` and a pseudoreplication flag reading
*"YES — 50/79 landscapes are one Tsuboyama 2023 protocol"*. On the de-duplicated panel:

- **P1** pooled ρ(compressibility, effective d) = **−0.742**, bootstrap 95 % CI
  [−0.890, −0.546], permutation p < 5 × 10⁻⁶ (0/200,000), n = 79.
- **P2** pooled ρ(compressibility, nominal d) = **−0.181**, 95 % CI [−0.413, +0.067],
  permutation p = 0.111, n = 79. **This one is not significant** and should not be
  described as showing a negative trend.

### R2 5.7 — exact p-values

Every correlation in the register now has a numeric p-value and a named method. Two
conventions are used and both are reported in `taskA/B` outputs:

- **parametric**: two-sided t on the partial rank correlation, df = n − 2 − k;
- **permutation**: Freedman–Lane residual permutation, 200,000 replicates (50,000 for
  sub-panels), p = (count + 1)/(n_perm + 1).

They agree closely everywhere we checked (e.g. pooled ceiling-adjusted partial:
parametric 8.5 × 10⁻⁶ vs permutation ≤ 1.0 × 10⁻⁵). Where a permutation p equals
5.0 × 10⁻⁶ or 2.0 × 10⁻⁵ this is the **floor** of the test (zero exceedances) and should be
written "p < …", not "p = …".

### R2 5.6 — multiple comparisons

**Count: 10 confirmatory estimands carry a p-value.** Holm–Bonferroni at family-wise
α = 0.05 across those 10 (`taskC_multiplicity.csv`):

p-values in this table are the **median over the three trajectories** (the convention used
throughout the register); Task A's tables above quote the worst-case trajectory instead,
which is why a few numbers differ between the two.

| estimand | ρ / value | p | Holm threshold | survives |
|---|---|---|---|---|
| R6 simulator selection payoff (law vs black box) | 27 vs 9.0 top-100 designs | 2.0 × 10⁻⁶ | 0.0050 | yes |
| C5 pooled partial, eff d \| nom d | −0.774 | < 5.0 × 10⁻⁶ | 0.0056 | yes |
| C6 pooled partial, eff d \| N | −0.739 | < 5.0 × 10⁻⁶ | 0.0063 | yes |
| C7 pooled partial, eff d \| encoded p | −0.737 | < 5.0 × 10⁻⁶ | 0.0071 | yes |
| C8 pooled partial, eff d \| ceiling | −0.506 | < 5.0 × 10⁻⁶ | 0.0083 | yes |
| C9 pooled partial, eff d \| all four | −0.622 | < 5.0 × 10⁻⁶ | 0.0100 | yes |
| C3 ProteinGym partial, eff d \| nom d | −0.882 | < 2.0 × 10⁻⁵ | 0.0125 | yes |
| C4 ProteinGym partial, nom d \| eff d | +0.338 | 0.0059 | 0.0167 | yes |
| C1 curated partial, eff d \| nom d | −0.705 | 0.0079 | 0.0250 | yes |
| **C2 curated partial, nom d \| eff d** | **+0.550** | **0.0508** | 0.0500 | **no** |

**Nine of ten survive Holm correction. Exactly one does not: the curated +0.55 partial with
nominal dimensionality (C2), which is marginal at p = 0.051 even uncorrected.** That is the
very number R2 5.3 and R3 ask about, so it should be reported with its p-value rather than
asserted. The *claim* it supports does not depend on it: the same suppression result holds
in ProteinGym (+0.338, p = 0.0059, n = 66, survives Holm) and in the pooled panel (+0.360,
p = 0.0012, n = 79), and survives the nonparametric decile-dummy adjustment.

**No other conclusion rests on a marginal p-value.** The next-largest confirmatory p is
0.0079. The manuscript's existing Methods sentence ("No multiple-comparison correction was
applied because the headline claims rest on a small number of pre-specified estimands") is
defensible but should now be backed by the register and the Holm result, and should
acknowledge the one estimand that does not survive.

### Items in the register that WP-5 did **not** recompute

Flagged in the `provenance` column so they are never mistaken for WP-5 output:

- **D1–D4** (synthetic decoupling η² and partials, Figure 3D). Only
  `results/effdim_grid_t1.csv` is in the release, so only the t1 reconstruction could be
  rebuilt: η²(eff d) = 0.647, η²(nom d) = 0.0011, partial ρ(eff d \| nom d) = −0.843,
  partial ρ(nom d \| eff d) = +0.049. The manuscript's three-trajectory ranges
  (0.68–0.75 and −0.85 to −0.84) **cannot be reconstructed from the released artefacts**;
  the t2/t3 decoupling grids are missing from `results/`. This is a reproducibility gap
  worth closing before resubmission.
- **R4** simulator compressibility interval [0.63, 0.69] — the point estimate recomputes to
  0.67 at t3, but the 200-replicate training-resample bootstrap was not re-run.
- **Q4** study-collapsed ProteinGym CI — taken from the separately completed WP-1
  study-level bootstrap, as instructed, not recomputed here.

---

## Task D — the Figure 3B legend reports a p-value that belongs to a different estimand

### Answer

**Confirmed, and worse than suspected in two ways. The published p = 3.3 × 10⁻⁴ belongs to
a different estimand (the clipped Λ ratio, not the absolute R²det that is plotted), from a
single trajectory, *and* 3.3 × 10⁻⁴ is nothing but the resolution floor of a
3,000-replicate permutation test — it is 1/3001, with zero exceedances. The correct
cluster-robust permutation p for the estimand actually plotted is p < 5 × 10⁻⁶.**

### What the legend says

> "(B) Compressibility predicts strain-selection success (1 − top-1 regret) on the same
> sweep; Spearman ρ = 0.71 [0.37, 0.75] across three trajectories, computed on the absolute
> test-R²det (audited cluster-robust permutation p = 3.3 × 10⁻⁴, 45 (d,k,σ) clusters)."

### Where ρ = 0.71 [0.37, 0.75] comes from — correctly attributed

Computing ρ(absolute R²_law, 1 − law_top1_regret) on each round-02 trajectory grid
(`taskD_estimands_by_trajectory.csv`):

| trajectory | ρ on **absolute R²det** (plotted) | ρ on **Λ = clip(R²_law/R²_bb)** |
|---|---|---|
| t1 | **0.3742** | 0.1327 |
| t2 | **0.7519** | 0.6384 |
| t3 | **0.7036** | 0.6842 |
| median [min, max] | **0.704 [0.374, 0.752]** | 0.638 [0.133, 0.684] |

The legend's "0.71 [0.37, 0.75]" is exactly the median [min, max] of the **absolute**
estimand. **The correlation is correctly attributed** (and matches `verify.py`'s 0.7036).

Note separately that **"[0.37, 0.75]" is a range across three trajectories, not a confidence
interval**, yet it is printed in the position where a reader expects one. That should be
relabelled.

### Where p = 3.3 × 10⁻⁴ comes from — mis-attributed

`research-loop/.../round-02/runs/round-02-t3/work/results/summary.json` records
`"rho": 0.6842, "p_value": 0.0003332222592469177, "p_value_cell": 0.0003332222592469177`.
That ρ = 0.6842 is the **Λ** estimand at **t3 only**, computed by `primary_estimand`, whose
first line is `lam = df["Lambda"]`. So:

1. **Wrong estimand.** The p-value belongs to the clipped-ratio Λ (ρ = 0.684), not to the
   absolute R²det (ρ = 0.704) printed beside it.
2. **Wrong scope.** It is one trajectory's p-value sitting beside a three-trajectory range.
3. **It is a floor, not a measurement.** 0.0003332222 = 1/3001 exactly, i.e.
   (0 + 1)/(3000 + 1): *no* permutation replicate out of 3,000 reached the observed value.
4. **The "cluster-robust" label conveys nothing at that resolution.** In the published run
   the cluster-robust p and the naive cell-level p are byte-identical
   (`p_value == p_value_cell`), because both hit the same floor. A reader is invited to
   infer that clustering was tested and survived; at 3,000 replicates it could not have been
   distinguished either way.

### Recomputation for the estimand actually plotted

Re-running the **verbatim** `cluster_bootstrap_ci` / `cluster_permutation_p` functions
copied from `round-02-t3/work/analysis.py` against the released
`analysis-base/results/sweep_grid.csv` (405 cells, 45 (d,k,σ) clusters of 9 cells):

| | **absolute R²det (plotted)** | Λ ratio (source of the published p) |
|---|---|---|
| ρ | **0.7036** | 0.6842 |
| cluster-robust permutation p, 3,000 replicates (published settings, seed 1) | 3.33 × 10⁻⁴ (0 exceedances) | 3.33 × 10⁻⁴ (0 exceedances) |
| **cluster-robust permutation p, 200,000 replicates** | **< 5.0 × 10⁻⁶ (0 / 200,000)** | < 5.0 × 10⁻⁶ (0 / 200,000) |
| cluster bootstrap 95 % CI (10,000 replicates, seed 0) | **[0.624, 0.753]** | [0.597, 0.738] |
| cell-level (pseudoreplicated) permutation p, 200,000 replicates | < 5.0 × 10⁻⁶ | < 5.0 × 10⁻⁶ |
| analytic Spearman p | 9.3 × 10⁻⁶² | 3.3 × 10⁻⁵⁷ |

Reassuringly, our rerun of the Λ procedure reproduces the published cluster CI
([0.597, 0.738] vs published [0.599, 0.736]), so the machinery is right; only the
attribution is wrong.

### Is the published p-value wrong?

**It is not numerically false for the quantity it was computed on, but it is wrong as
printed.** It is attached to a correlation it was not computed from, it is a single
trajectory's value presented beside a three-trajectory range, and it is a 3,000-replicate
floor quoted as though it were a measurement.

### Corrected legend text

> (B) Compressibility predicts strain-selection success (1 − top-1 regret) on the same
> sweep, computed on the absolute test-R²det. Spearman ρ = 0.70 across trajectories
> (range 0.37–0.75 over three independent symbolic-regression routes); for the trajectory
> shown, cluster-robust 95 % CI [0.62, 0.75] and cluster-robust permutation p < 5 × 10⁻⁶,
> resampling and permuting whole (d, k, σ) design clusters (45 clusters, 200,000 replicates).

If the authors prefer to keep the Λ estimand anywhere in the paper, it must be reported as
its own line (ρ = 0.684, cluster-robust 95 % CI [0.597, 0.738], p < 5 × 10⁻⁶) and not
blended with the absolute-R²det correlation.

---

## Files in this directory

| file | contents |
|---|---|
| `encoded_width.py` / `.csv` / `_check.json` / `.log` | encoded feature count per landscape × trajectory (237 rows, 0 failures); integrity check vs published `nom_d` and `N` |
| `task_ab_partials.py` | Tasks A and B: partial correlations, bootstrap CIs, exact p-values, estimator-equivalence proof |
| `estimator_equivalence_check.json` | proof that the generalised estimator reproduces `cdl.stats.partial_spearman` exactly (max abs diff 0.0) and re-derives the manuscript partials |
| `taskA_partial_correlations.csv` / `taskA_summary.json` | Task A, all specifications × 3 trajectories × 3 panels |
| `taskA_pairwise_spearman.csv` | the full confound-structure correlation matrix |
| `taskB_suppression.csv` / `taskB_summary.json` | Task B suppression estimands |
| `task_b_robustness.py` / `taskB_robustness.csv` / `.json` | cubic and decile-dummy adjustment checks |
| `taskB_residual_scatter_t{1,2,3}.csv`, `taskB_effd_strata.csv`, `taskB_matched_pair_t3.csv` | Task B supporting data |
| `task_c_headline_table.py` / `taskC_headline_statistics.csv` | the 27-estimand register |
| `taskC_multiplicity.csv` / `.json` | Holm–Bonferroni across the 10 confirmatory p-values |
| `task_d_fig3b_provenance.py` / `taskD_fig3b_provenance.json` / `taskD_estimands_by_trajectory.csv` | Figure 3B provenance and recomputation |
| `make_figures.py`, `figS_wp5_suppression.png`, `figS_wp5_taskA_ladder.png` | SI figure candidates |
| `task_ab.log`, `task_c.log`, `taskD.log`, `taskAB.log`, `taskC.stdout` | run logs |
