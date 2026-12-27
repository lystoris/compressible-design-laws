# WP-4 — search sensitivity, interpretable baselines, and the Figure 2 discrepancy

Answers to Referee 2 comment 3, Referee 2 comment 6.3, and Referee 3 comment 2.1.
Panel: n = 78 (12 curated + 66 ProteinGym), trajectory **t3** throughout, taken from
`../wp1-panel-reconciliation/population_after_t3.csv` with `smanski-nif` removed.
Every number below comes from code in this directory that was actually run; none is
carried over from the manuscript.

**Engine.** The published search (`cdl.compressibility.greedy_sr_fit`) fits one
`LinearRegression` per candidate term per greedy step, which is too slow for a grid on
one core. WP-4 re-implements it with incremental Gram–Schmidt, so each greedy step costs
two matrix products. The re-implementation is *verified*, not assumed:
`engine_verification.csv` shows **term-for-term agreement with the published greedy on
8/8 landscapes** and, across the whole grid, the published configuration reproduces WP-1's
`r2_law` for **77 of 78 landscapes within 3-decimal rounding**. The single exception is
`RASK_HUMAN_Weng_2022_binding-DARPin_K55` (WP-4 0.388328 vs published 0.389, |Δ| =
0.00067), a near-tie between candidate terms broken differently by the two linear-algebra
paths. Its effect on the headline is in the fourth decimal: pooled ρ(compressibility,
effective d) = −0.7309 (WP-4) vs −0.7302 (WP-1); pooled partial ρ | nominal d = −0.7637
vs −0.7625. Everything else in this package is internally consistent, since every
configuration including the published one was recomputed by the same engine.

---

## Headline

1. **The effective-dimensionality gradient survives every one of the 30 search
   configurations tested, on both streams.** Pooled ρ(compressibility, effective d) stays
   in [−0.794, −0.634]; pooled partial ρ | nominal d in [−0.831, −0.660]; ProteinGym
   partial ρ | nominal d in [−0.928, −0.787]. The largest p-value over all 30
   configurations is 4.6e−10 for the pooled raw ρ and 6.6e−11 for the pooled partial
   (ProteinGym: 1.2e−14 and 8.1e−15). Under the most adversarial control available
   (nominal d *and* the black-box ceiling jointly) the pooled partial stays in
   [−0.751, −0.453], with a largest p-value of 3.9e−05. **No configuration overturns the
   sign, and none brings it near zero.**
2. **The published configuration is among the weakest, not the strongest.** 15 of the 24
   configurations in the main grid give a *more* negative pooled partial than the
   published L = 10 cell (−0.7637). Of the 9 weaker cells, six are the large-budget
   (L ≥ 14) ones, two are linear-only at L = 8 and L = 10, and one — `greedy|inter|L10`
   (−0.7634) — is indistinguishable from the published cell because it *is* the published
   cell for the 73 landscapes whose gate selects `inter`. The published settings are
   conservative with respect to the paper's own claim.
3. **Adverse — "compression is rare" is a statement about L = 10, not about the
   landscapes.** Holding the published gate-selected library fixed and moving only the
   budget, the count of landscapes reaching R²det ≥ 0.7 is 1 at L = 4, 6, 8 and 10
   (β-carotene only), **4 at L = 14** (β-carotene 0.96, `F7YBW8_MESOW_Aakre_2015` 0.72,
   `PHOT_CHLRE_Chen_2023` 0.71, `vanlent-simulator` 0.70) and **5 at L = 20** (those four
   plus `poelwijk` 0.83). Under a uniform term-cost schedule at L = 10 there are four. The
   *gradient* is robust; the *rarity of full compression* is a property of the budget and
   must be stated as such.
4. **Adverse — the law's R² is far more stable than the law itself.** Across the 24
   configurations the median per-landscape change in R²det is 0.179 (mean 0.203), and
   three landscapes change sign. Within the published configuration, the recovered law is
   a *different expression in each cross-validation fold* for 9 of the 14 landscapes
   examined in depth; `limonene` returns five laws sharing essentially no terms (mean
   pairwise Jaccard 0.04) while its R²det is a perfectly stable +0.390.
5. **Referee 3's Figure 2 discrepancy is resolved exactly, and the briefed explanation was
   wrong.** The +0.33 tryptophan value comes from a `log10` transform applied to
   tryptophan's five features and to no other dataset in round-03 — not from the
   `frac_binary` gate, which is *on* in both configurations. See Task E.
6. **Adverse — the keystone landscape's published value is a property of the term library.**
   The `frac_binary < 0.5` gate suppresses ratio terms on binary designs. On 71 of the 73
   affected landscapes that costs nothing (median ΔR²det exactly 0.000), but `poelwijk` —
   the paper's "proven sparse" keystone — goes from **+0.318 to +0.590 at the published
   budget** when they are allowed, and to +0.831 at L = 20. See Task C.
7. **Adverse — a plain linear model beats the symbolic law on 74 of 78 landscapes**
   (mean ΔR²det +0.167, Wilcoxon p = 9.0e−12) and finds more of the true top-100 designs on
   66 of 78. It uses a median of 41 parameters against the law's 3 terms, so the comparison
   is not complexity-matched — but Referee 2 names linear models as an interpretable
   baseline, so the claim must be narrowed to compression into a ≤ 10-node closed-form
   expression. Supportively, the four landscapes where the law *does* win all have
   effective d ≤ 4.02. And **the gradient is not specific to symbolic regression**: a
   depth-3 decision tree shows it more strongly (partial ρ −0.853) than the symbolic search
   does (−0.764). See Task B.
8. **Also corrected: the GB1 "two encodings" case is one encoding and two subsample
   caps.** See the Task A addendum.

---

## Task A — does the gradient survive the search configuration?

### What was varied

| axis | values | where |
|---|---|---|
| node budget L | 4, 6, 8, 10, 14, 20 | `run_grid.py` |
| term library | `linear` (main effects), `inter` (+ pairwise products; the published choice for binary/one-hot data), `inter_nl` (+ reciprocals, squares, ratios; the published choice for continuous data) | `run_grid.py` |
| selection method | greedy forward selection; LASSO-path selection truncated to the same budget | `run_grid.py` |
| selection method (deep) | + exhaustive over all budget-feasible 1- and 2-term models; + greedy capped at 2 terms as the like-for-like control | `run_deep_selection.py` |
| term costs | published (variable 1, other operators 3, +1 per term); `uniform` (every term 1); `steep` (non-linear 5) | `run_grid2.py` |
| prescreen | top-20, top-40 (published), top-80 | `run_grid2.py` |

Full-panel grids: 24 configurations × 78 landscapes (`run_grid.py`, 23.6 core-minutes) and
6 × 78 (`run_grid2.py`, 4.2 min). The selection-method axis that needs an exhaustive
search was run on the 14-landscape deep subset spanning the whole effective-dimensionality
range (1.26 → 105.87); that scope was agreed with the authors.

Effective and nominal dimensionality and the black-box ceiling are **not** recomputed per
configuration — they are properties of the landscape and its encoding, not of the symbolic
search — so WP-1's values are reused. This is also what makes the ceiling a usable control
here: it cannot move when the term library moves.

### Budget × library × selection (n = 78, trajectory t3)

Extremes of each estimand over the 24 configurations; the full table is
`taskA_config_sensitivity.csv` and `taskA_summary.md`.

| estimand | published cell | best over configs | worst over configs | all p < 0.05? |
|---|---|---|---|---|
| pooled ρ(compressibility, eff d) | −0.731 | −0.794 (`lasso\|inter\|L10`) | −0.634 (`greedy\|linear\|L20`) | yes (all < 1e-10) |
| pooled partial ρ(eff d \| nom d) | −0.764 | −0.831 (`lasso\|inter_nl\|L6`) | −0.660 (`greedy\|linear\|L20`) | yes (all < 1e-10) |
| pooled partial ρ(eff d \| nom d, ceiling) | −0.645 | −0.751 | −0.453 | yes |
| ProteinGym partial ρ(eff d \| nom d) | −0.867 | −0.928 (`lasso\|inter\|L6/L10`) | −0.787 (`greedy\|linear\|L20`) | yes |
| full compressors (R²det ≥ 0.7) | 1 | 1 (all L ≤ 10) | 5 (`greedy\|inter_nl\|L14`, `L20`) | — |
| rank correlation of the R² vector with the published one | 1.000 | 0.991 | 0.881 | — |

The ordering is systematic: **the smaller the budget, the stronger the gradient.** At
L = 4–6 the search can afford two or three terms, so only the landscapes with genuinely
low effective dimensionality score at all and the correlation tightens; at L = 20 even
high-dimensional landscapes pick up partial fits and the gradient loosens (but does not
vanish). The term library matters least of the three axes *for the population statistic*:
at fixed L, swapping `inter` for `inter_nl` moves the pooled partial by ≤ 0.01. It is not
negligible for individual landscapes, though — it moves `poelwijk` by +0.271 at L = 10
(Task C).

### Term costs and prescreen (n = 78)

| config | pooled ρ(eff d) | pooled partial \| nom d | full compressors | median R² | mean ΔR² vs published |
|---|---|---|---|---|---|
| **published** (cost 1/3, L10, top-40) | −0.730 | −0.762 | 1 | +0.329 | — |
| cost = steep, L10 | −0.784 | −0.808 | 1 | +0.318 | −0.008 |
| cost = uniform, L4 | −0.733 | −0.763 | 1 | +0.296 | −0.030 |
| cost = uniform, L6 | −0.711 | −0.742 | 1 | +0.327 | +0.004 |
| cost = uniform, L10 | −0.714 | −0.708 | **4** | +0.388 | +0.063 |
| prescreen = top-20 | −0.735 | −0.765 | 1 | +0.317 | −0.004 |
| prescreen = top-80 | −0.729 | −0.771 | 1 | +0.331 | +0.005 |

(The "published" reference row here uses WP-1's recorded `r2_law` values, hence −0.730 /
−0.762 rather than the −0.731 / −0.764 of WP-4's own recomputation in the table above; the
0.00067 difference on a single landscape that causes this is documented under "Engine".)

### Selection method, deep subset (n = 14)

`taskA_selection.csv`, `logs/taskA_selection_t3.log`, shards `shards/taskAsel_t3_*.json`.

- **Greedy's myopia costs essentially nothing.** Exhaustive search over *every*
  budget-feasible 1- and 2-term model beats greedy-capped-at-two-terms on 7 of 14
  landscapes, with a mean held-out difference of **−0.003** — i.e. on average the
  exhaustive optimum of the training objective generalises no better. On `limonene` it
  generalises much worse (−0.194 vs +0.355): the better training pair is an overfit.
- **But a different selection rule does find materially better short laws on some
  landscapes.** LASSO-path selection beats greedy at L = 10 on 4 of 14, including
  β-carotene (+0.946 vs +0.920), `limonene` (+0.539 vs +0.390) and `pca-paperA` (+0.530 vs
  +0.380). Exhaustive two-term search more than doubles `pca-paperA` (**+0.787 vs
  +0.380**). For individual landscapes the published numbers are therefore a lower bound on
  landscape compressibility, which is exactly Referee 2's point 3.4 — see "concession"
  below.
- Over the deep subset the mean R² of greedy at L = 10 (+0.354) is still the highest of
  the L = 10 selectors (lasso +0.347, exhaustive-2 +0.299, greedy-2 +0.302).

### Addendum — the GB1 case is subsampling, not encoding

The brief described GB1 as "the same landscape under two encodings … at identical
effective dimensionality". That is not what the two rows are. `run_gb1_subsample.py`
establishes:

- `data/cleaned/gb1.csv` and `data/proteingym/.../SPG1_STRSG_Wu_2016.csv` hold the **same**
  149,360 mutants with the same scores, and `cdl.encoding.load(enc="mutation_list")` and
  `run_proteingym.load_assay` build the **same** per-position one-hot. At matched cap and
  seed the two loaders give **byte-identical design matrices** (`identical_X = True` in all
  6 cells of `gb1_loader_vs_cap.csv`) and identical R² to 4 dp.
- The whole difference is the subsample cap: 2000 (curated driver) vs 1500 (ProteinGym
  driver). The cap alone reproduces the published pair exactly — t3: −0.1139 at 2000
  (panel: −0.114) and −0.4565 at 1500 (ProteinGym: −0.457); t2: +0.0295 (+0.030) and
  −0.3866 (−0.387).
- The real finding is **sampling variance**: over 20 subsample seeds GB1's compressibility
  has mean −0.107, **SD 0.187**, range [−0.488, +0.298] at n = 1500, and mean +0.008,
  SD 0.067, range [−0.129, +0.147] at n = 2000.

So GB1 still serves Referee 2's landscape-vs-search distinction — the landscape is fixed
and the measurement moves — but the mechanism is the sample, not the encoding, and the
revision should say so. Consequence for the panel: for a landscape whose compressibility
is near zero, a single 1,500-row subsample pins R²det only to about ±0.2 (1 SD). The
three-trajectory medians in WP-1 mitigate this, and the gradient is unaffected because
such landscapes sit at the same end of the ranking either way.

---

## Task B — symbolic regression vs simple interpretable baselines

Identical held-out splits (the published `KFold(5, shuffle=True, random_state=0)`),
identical top-40 prescreen refitted on each training fold, identical `cdl.stats.r2_det` on
pooled out-of-fold predictions. Selection metrics use `cdl.selection` imported verbatim.
`taskB_per_landscape.csv`, `taskB_aggregate.csv`, `taskB_gradient_by_model.csv`,
`taskB_summary.md`.

Coverage: **n = 78** for symbolic regression, OLS and both trees; **n = 29** for LASSO
with interactions, and **n = 4** for the published SVR ceiling (see "What was scoped down").

### Fit — the adverse result leads

| model | complexity actually used | mean R²det | median | R² ≥ 0.7 | beats SR | mean Δ vs SR | Wilcoxon p vs SR |
|---|---|---|---|---|---|---|---|
| symbolic law (published) | median 3 terms, exactly 10 nodes | +0.326 | +0.328 | 1 | — | — | — |
| **OLS on screened main effects** | **median 41 parameters** | **+0.493** | **+0.514** | **6** | **74/78** | **+0.167** | **9.0e−12** |
| decision tree, depth 3 | ≤ 8 leaves | +0.311 | +0.299 | 3 | 19/78 | −0.015 | 5.4e−06 |
| decision tree, depth 5 | ≤ 32 leaves | +0.359 | +0.356 | 5 | 61/78 | +0.032 | 1.2e−05 |
| LASSO + interactions (n = 29) | **median 116 non-zero coefficients** (range 6–302) | −0.333 | +0.189 | 3 | 11/29 | −0.668 | 3.1e−02 |

**A plain linear model on the same screened features beats the bounded-complexity symbolic
law on 74 of 78 landscapes, by a mean of 0.167 in R²det.** If the revision claims these
landscapes "do not compress into interpretable laws", a referee can reply that an additive
model — which Referee 2 names as interpretable — does substantially better. The claim has
to be stated as what it is: a claim about compression into a **≤ 10-node closed-form
expression**, not about interpretable models in general.

Two qualifications that are not excuses but are load-bearing:

- The comparison is **not complexity-matched**. The OLS baseline uses a median of 41 free
  parameters against the law's median of 3 terms. The honest reading is that these
  landscapes are far more *additive* than they are *compressible-to-five-terms* — which is
  consistent with the paper's own mechanism, since effective dimensionality measures how
  many variables carry signal, not how non-linear the response is.
- **LASSO with interactions is not an interpretable baseline as configured.** Tuned by
  cross-validation for predictive accuracy it selects a median of **116 non-zero
  coefficients** (up to 302), and it is wildly unstable — **11 of its 29 landscapes score
  below zero**, including `avgfp` −4.33, `CSN4_MOUSE` −3.78 and `aav` −3.01, against a
  median of +0.189. It does not match the symbolic laws: it is significantly *worse* on the
  paired median (p = 0.031) while being far less readable. On this evidence the paper's
  framing does **not** need to change on account of sparse regression with interactions.

### The supportive half of the same result

The four landscapes where the symbolic law **beats** OLS are:

| landscape | effective d | symbolic law | OLS |
|---|---|---|---|
| β-carotene | 1.26 | +0.920 | +0.888 |
| vanlent-simulator | 2.85 | +0.670 | +0.375 |
| F7YBW8_MESOW_Aakre_2015 | 3.96 | +0.649 | +0.390 |
| poelwijk | 4.02 | +0.318 | +0.141 |

All four have effective d ≤ 4.02. Nine of the 78 landscapes sit at or below that value;
the law wins on 4 of those 9 and on **0 of the remaining 69**. So the short symbolic law is
competitive only in the low-effective-dimensionality regime — which is exactly the regime
the paper's thesis predicts, and is worth stating positively in the revision.

### Selection — does a recovered law pick better designs?

Top-1 regret (lower is better) and top-100 overlap (higher is better) on the same
out-of-fold predictions.

| model | median top-1 regret | better than SR | median top-100 overlap | better than SR |
|---|---|---|---|---|
| symbolic law | 0.905 | — | 15.5 | — |
| OLS | **0.584** | 45/78 | **42.0** | **66/78** |
| tree depth 3 | 0.990 | 24/78 | 11.0 | 25/78 |
| tree depth 5 | 0.833 | 31/78 | 15.0 | 35/78 |
| LASSO + interactions (n = 29) | 1.015 | 7/29 | 39.0 | 19/29 |

**The law does not select better than the baselines either**: OLS finds more of the true
top-100 on 66 of 78 landscapes. The paper should not claim a selection advantage for the
law over simple interpretable models on this panel.

On the four landscapes where the published SVR ceiling was recomputed, fit rank and
selection rank genuinely disagree, which is Referee 2 comment 6's point: on `tryptophan`
the law has a *worse* fit than the black box (−0.269 vs +0.133) but a *better* top-100
overlap (65 vs 45) and lower top-1 regret (0.503 vs 0.646). The black box wins on top-1
regret overall (median 0.179 on those four) but loses to the law on top-100 overlap on all
four. The disagreement is real; with n = 4 it is an illustration, not evidence.

### Is the effective-dimensionality gradient specific to symbolic regression? No.

| model | n | ρ(R²det, effective d) | p | partial ρ \| nominal d | p |
|---|---|---|---|---|---|
| **tree depth 3** | 78 | **−0.831** | 4.5e−21 | **−0.853** | 7.0e−23 |
| tree depth 5 | 78 | −0.772 | 1.3e−16 | −0.792 | 1.0e−17 |
| symbolic law | 78 | −0.731 | 3.0e−14 | −0.764 | 6.7e−16 |
| LASSO + interactions | 29 | −0.744 | 3.8e−06 | −0.602 | 7.1e−04 |
| OLS (41 parameters) | 78 | −0.504 | 2.6e−06 | −0.495 | 4.8e−06 |

Every model class shows the gradient, and a depth-3 decision tree shows it *more strongly*
than the symbolic search does. It is weakest for the one model with enough capacity to be
additive in 40 variables. This is the cleanest statement of what the paper has actually
found: **effective dimensionality governs how well any low-complexity model can describe a
landscape, and the symbolic search is one instance of a low-complexity model rather than a
special case.** It is a strengthening of the mechanism and a narrowing of the novelty
claim, and the revision is better off saying it than having a referee say it.

Corroboration from three independent directions: `poelwijk` and `vanlent-simulator` reach
R²det ≥ 0.7 under a depth-3 tree, under a depth-5 tree, and under the symbolic search at
L = 20 — while the published L = 10 search puts them at +0.318 and +0.670. Three model
classes agree these two landscapes are highly predictable from a few variables; only the
10-node symbolic budget says otherwise.

## Task C — justifying the published settings

| setting | verdict | evidence |
|---|---|---|
| **L = 10** | **Binding, and decisive for one claim.** Justified for the gradient; concede for the rarity claim. | All 14 deep-subset laws use *exactly* 10 nodes — the budget is the active constraint everywhere, never slack. The gradient is stable over L ∈ [4, 20] (pooled partial −0.828 → −0.696), but the full-compressor count goes 1 → 5 between L = 10 and L = 14. There is no internal criterion in the paper that picks 10 over 14. |
| **Term costs (1 for a variable, 3 otherwise, +1 per term)** | **Arbitrary, and it does not matter.** Concede the schedule, show the robustness. | `uniform` at L = 4 — the closest match to the 3–5 terms the published schedule actually buys — gives pooled partial −0.763 vs −0.762 and the same single compressor (mean ΔR² −0.030). `steep` gives −0.808. All cells keep the gradient at p < 1e-10. |
| **Greedy forward selection** | **Justified on evidence.** | Exhaustive search over all budget-feasible ≤2-term models, at matched term count, gives a mean held-out change of −0.003 on the deep subset. Greedy is not leaving systematic performance on the table; and where exhaustive wins in-sample it sometimes overfits badly. |
| **`frac_binary < 0.5` gate** | **Justified on average; wrong for the keystone landscape. Its stated rationale is one-third false.** | See the dedicated subsection below. |
| **top-40 prescreen** | **Justified cleanly.** | top-20 and top-80 change the mean R² by −0.004 and +0.005, with rank correlations of 0.995 and 0.992 against the published R² vector; the pooled partial moves from −0.762 to −0.765 / −0.771. The prescreen is a compute-saving device with no material effect. |

### The `frac_binary < 0.5` gate in detail

The gate is defended in `run_panel.py` by this comment:

> nonlinear (reciprocal/ratio) terms only make sense for CONTINUOUS design vars; on
> binary/one-hot features 1/x and x/x' are degenerate.

Two of the three claims are right and one is wrong. On a binary column, `1/x` with the
published `1e-6` guard is an affine function of `x` and `x²` equals `x`, so both are exactly
collinear with the main effect and contribute zero gain — the comment is correct for them.
But `x_i/x_j` is **not** degenerate: with the guard it takes the value 0 when `x_i = 0`,
≈1 when both are 1, and 1e6 when `x_i = 1, x_j = 0`. It is therefore a (numerically ugly)
basis function for the asymmetric conjunction `x_i ∧ ¬x_j`, which the `inter` library
cannot express at all — `x_i*x_j` only gives the symmetric conjunction. The gate switches
these conjunction features off for **73 of the 78** panel landscapes.

Measured consequence (`taskA_r2_by_config.csv`, the 73 gate-off landscapes, L = 10):

| | value |
|---|---|
| mean ΔR²det from enabling reciprocal/ratio terms | **+0.004** |
| median ΔR²det | **+0.000** |
| landscapes improved by > 0.05 | **2 of 73** |
| largest gain | **`poelwijk` +0.271** (0.318 → 0.590) |
| second largest | `gb1` +0.079 (−0.114 → −0.035) |
| largest loss | `isoprenol` −0.110 (0.432 → 0.322) |

So the gate is a sound default — it costs nothing at all on 71 of 73 landscapes, which is
why the population statistics barely move (pooled partial −0.764 → −0.772) — **but it is
badly wrong for `poelwijk`, the paper's keystone "proven sparse" landscape.** With ratio
terms enabled, poelwijk's recovered law at the published budget becomes
`b4/b2 + b9/b4 + b2` (R²det +0.590), and at L = 20 it reaches +0.831 and becomes a full
compressor. The keystone's published 0.318 is a property of the term library, not of the
landscape.

Recommendation: state the gate's real scope (it suppresses `1/x` and `x²`, which are
genuinely degenerate on binary data, *and* asymmetric conjunctions, which are not), report
poelwijk under both libraries, and consider adding explicit conjunction terms rather than
relying on guarded division to express them.

**Disclose:** `run_decoupling.py` (the synthetic grid) bypasses the gate with
`allow_nonlinear=True` forced, so the synthetic grid and the real panel do not use
identical term libraries. For the 66 ProteinGym assays `frac_binary = 1.00` exactly, so
the gate and `run_proteingym.py`'s hard-coded `allow_nonlinear=False` agree — those two
code paths are equivalent, not inconsistent.

### Was the same budget used across metabolic, protein and simulator datasets?

**Within the population analysis (Table 1), yes — read from the code, not assumed.**
`L_STAR = 10`, `topk = 40` and `N_OUTER = 5` are module constants in
`cdl/compressibility.py` used identically by `scripts/run_panel.py` (metabolic + protein
curated, including `vanlent-simulator`) and `scripts/run_proteingym.py`.

Three qualifications, all from the code:

1. **The subsample cap is not uniform.** `run_panel.py` defaults to `max_n = 2000`;
   `run_proteingym.py` to `max_n = 1500`. `run_panel.py`'s own comment records that the
   paper's Methods say 1,500 and is "stale". This is the sole cause of the GB1 discrepancy
   above. Five curated landscapes are scored on a 2,000-row random subsample of a much
   larger enumeration (`vanlent-simulator` 279,936 → 2,000; `gb1` 149,360 → 2,000; `avgfp`
   51,714 → 2,000; `aav` 42,328 → 2,000; `poelwijk` 8,192 → 2,000).
2. **The paper's other figures use two further engines with different complexity
   budgets.** `cdl/depth_sr.py` (Figure S1 sweep) budgets expression *depth* (grid 1–3)
   with `max_terms = 4`, a KRR ceiling and outer-4/inner-3 nested CV. `cdl/sim_engine.py`
   (Figure 6 simulator selection) uses an OMP term-count Pareto with `MAX_TERMS = 10`, an
   RF ceiling, and **log-transformed features and log flux** (`sim_engine.py:55, 228`). So
   `vanlent-simulator` is scored twice in the paper by two different searches on two
   different parameterisations — the same class of inconsistency as the tryptophan case in
   Task E. Not re-run here (out of WP-4 scope); flagged for disclosure.
3. The `frac_binary` gate bypass in `run_decoupling.py`, above.

### Missing data and replicate aggregation

`taskC_data_handling.csv` (12 curated + 5 ProteinGym landscapes).

- **Missing data is not a live issue.** No cleaned curated file has a missing phenotype, so
  the pipeline's `dropna(subset=["phenotype"])` never fires, and **zero non-finite cells**
  appear in any of the 17 encoded design matrices. Worth stating explicitly because
  `cdl.compressibility._design` silently maps non-finite term values to 0.0 — a real
  hazard that happens not to be triggered by this panel.
- **Replicates are not aggregated, and for one landscape that matters.** Three landscapes
  contain duplicate design rows. `jervis-RBS` has 60 rows but only **43 unique designs**
  (max multiplicity 3), so under the published 5-fold split **43.3 % of held-out rows have
  their exact design in the training fold**; its +0.540 is partly replicate recall, and
  collapsing replicates to their mean gives **+0.501**. `tryptophan`: 291 unique of 307,
  7.2 % leakage, aggregated −0.349 vs −0.269. `vanlent-pCA`: 397 of 403, 1.7 %, +0.479 vs
  +0.493. The other 14 landscapes have no duplicate designs and a leakage rate of exactly
  zero. Recommended: report `jervis-RBS` with a footnote, or score it on aggregated
  replicates.

---

## Task D — representative laws, held-out predictions, interpretability

`taskD_laws.csv`, `taskD_laws.json`, `taskD_heldout_predictions.csv` (per-row observed vs
out-of-fold predicted, for figure use), `taskD_interpretability.csv`. Published
configuration; the 14-landscape deep subset. Every out-of-fold R² reproduces WP-1's panel
value exactly.

### The laws

| landscape | eff d | R²det | law (refit on all rows) |
|---|---|---|---|
| β-carotene | 1.26 | +0.920 | `+129 +132*C −4.8e−05*C/B +21.9*A*C` |
| pca-paperA | 2.07 | +0.380 | `+0.0504 +0.0735*p7_C4H −0.0634*p1_ENO2*p11_ARO7 +0.0345*p5_PAL1*p7_C4H` |
| RL20_AQUAE | 2.11 | +0.645 | `−2.59 +1.55*p19_wt +0.685*p9_wt −1.23*p9_D −1.04*p9_H −1.04*p9_Q` |
| vanlent-simulator | 2.85 | +0.670 | `+0.00433 +0.261*EA/EG +0.172*EC/EG +0.0904*EE` |
| tryptophan | 3.39 | −0.269 | `+159 −311*(1/TKL1) +0.0425*TAL1 −1.02e−05*TAL1²` |
| gb1 | 3.93 | −0.114 | `+0.052 +0.342*p267_wt +1.22*p265_W*p267_L +0.926*p280_G*p267_L` |
| poelwijk | 4.02 | +0.318 | `+0.893 −0.516*b9 +0.605*b2*b9 −0.309*b2 −0.203*b4` |
| PHOT_CHLRE | 4.53 | +0.661 | `+0.321 +0.397*p46_wt*p30_wt +0.287*p59_wt*p30_wt +0.219*p6_S` |
| limonene | 6.17 | +0.390 | `−10.6 −0.332*Q40322² −2.85*Q40322*Q9FD86 +15*Q40322` |
| isoprenol | 12.10 | +0.432 | `+190 +114*PP_0815 +126*PP_0812 +130*PP_0528 +103*PP_0813 +95.2*PP_0814` |
| DLG4_HUMAN | 14.31 | +0.412 | `−1.46 +0.547*p324_wt*p323_wt +0.531*p363_wt*p335_wt +0.19*p359_L` |
| SPG1_STRSG | 25.80 | +0.303 | `−9.71 +2.93*p267_wt*p257_wt +2.97*p253_wt*p269_wt +2.5*p278_wt` |
| avgfp | 80.81 | +0.102 | `−0.973 +1.17*p83_wt*p100_wt +1.32*p85_wt*p74_wt +1.3*p27_wt` |
| D7PM05_CLYGR | 105.87 | +0.099 | `−2.36e4 +1.24e4*p97_wt*p186_wt +1.31e4*p65_wt*p69_wt +1.27e4*p224_wt` |

(`p<n>_wt` is the encoder's `p<n>__` column: *no mutation at that position*.)

Two readable observations. First, every high-effective-dimensionality protein law has the
same shape — two products of wild-type indicators plus one wild-type indicator — i.e. "the
phenotype holds up when these few positions are left alone". That is interpretable but
nearly contentless, and it is why the R² is 0.10. Second, β-carotene's `C/B` term carries a
coefficient of −4.8e−05: it consumes 4 of the 10 nodes and contributes almost nothing. The
budget is spent, not necessarily used.

### A definition of "human-interpretable" for the revision (R2 6.3)

A recovered law is human-interpretable iff:

- **C1 size** ≤ 5 additive terms;
- **C2 budget** ≤ 10 nodes on the published cost schedule;
- **C3 variables** ≤ 5 distinct design variables;
- **C4 operators** drawn from {+, ×, ÷, x², 1/x};
- **C5 stability** the same law is recovered from independent resamples of the same
  landscape.

C1–C4 are satisfied by **14/14** landscapes — necessarily, because the published search
enforces them by construction. They cannot discriminate, and a definition built only from
them is vacuous. **C5 is the criterion that bites, and the manuscript does not currently
check it.** Measured two ways across the five published CV folds:

| stability measure | passes |
|---|---|
| C5a term-set stability (mean pairwise Jaccard of selected terms ≥ 0.5) | **5/14** |
| C5b operator-template stability (identical multiset of operator types in every fold) | **10/14** |

Examples. `isoprenol` recovers the identical five terms in all five folds (Jaccard 1.00).
`poelwijk` recovers `b9 + b2*b9 + b2 + b4` in four of five. `avgfp` has a term-set Jaccard
of 0.09 but an identical template in every fold — the *shape* is stable while which
positions fill it is not. `limonene` fails both: five folds, five laws, mean Jaccard 0.04,
four distinct templates, while its R²det is a stable +0.390. Even β-carotene — the one full
compressor and the paper's worked example — returns three distinct templates across folds,
so the published law `C + C/B + A*C` is one of three forms the search returns depending on
which rows it sees (its *variable* set, all of A, B, C, is stable, inevitably at d = 3).

Recommendation: adopt C1–C5 as the definition, report C5a and C5b per landscape in the SI,
and describe a law as "recovered" only when C5 holds. This converts a reviewer objection
into a reportable result, and it is honest about the nine landscapes where the R² is
reproducible but the law is not.

---

## Task E — Figure 2 regenerated, and the tryptophan discrepancy resolved (R3 2.1)

### What the two numbers are

Figure 2A's input is `compressible-design-laws/figures/data/anchor_table.csv`, which
`figures/R/fig2.R` documents as the committed round-03-t3 anchor output. Table 1's value
comes from the audited round-08 pipeline. Round-03's own driver
(`research-loop/.../round-03/runs/round-03-t3/work/analysis.py:330`) contains:

```python
Xt = np.log10(np.clip(Xt, 1e-9, None))   # log10 promoter strengths
```

applied to tryptophan and to **no other anchor**.

### The mechanism, verified rather than asserted

`fig2_tryptophan_bisect.csv` — round-08 engine, crossing features (raw vs log10) with the
term library (gate on vs off):

| features | library | R²det (law) | R²det (ceiling) | law recovered (fold 0) |
|---|---|---|---|---|
| raw (round-08, audited) | `inter_nl` — **published gate** | **−0.2687** | 0.1333 | `1/TKL1 + TKL1 + TKL1²` |
| raw | `inter` (gate forced off) | +0.0669 | 0.1333 | `TAL1 + TAL1*TKL1 + PCK1*CDC19` |
| **log10 (round-03, Fig 2A)** | `inter_nl` | **+0.3296** | **0.3815** | `TAL1*PFK1 + 1/TKL1 + TKL1` |
| log10 | `inter` | +0.1298 | 0.3815 | `TAL1*PFK1 + PCK1*TKL1 + CDC19` |

The log10 cell reproduces Figure 2A's +0.3296 and 0.3815 **exactly**, and its recovered law
matches the committed `example_law` string character-for-character
(`TAL1*PFK1 + 1/TKL1 + TKL1`). The raw cell reproduces Table 1's −0.269.

**The briefed explanation was wrong and should not go into the response letter.** The
`frac_binary < 0.5` gate is *on* in both configurations — tryptophan's five features are
continuous, `frac_binary = 0.00`, so reciprocal and ratio terms are enabled under round-08
as well. Two independent arguments settle it: (i) the black-box ceiling also moved
(0.3815 → 0.1333), and no term-library change can touch the SVR, whereas a feature
transform changes the RBF kernel's geometry; (ii) turning the gate off *raises* tryptophan
to +0.0669 rather than lowering it. The cause is the per-dataset `log10`, full stop.

Corroboration: the other three anchors, which round-03 did **not** transform, reproduce
bit-for-bit under round-08 — β-carotene 0.9199 and limonene 0.3896, with their law strings
also identical (`C + C/B + A*C`; `Q40322_MENSP/ERG8_YEAST + 1/KIME_YEAST + Q9FD86_STAAU`),
and isoprenol 0.4322. Only the ceiling of isoprenol differs (0.4493 vs 0.4564), from a
second, minor protocol difference: round-03 prescreened isoprenol to top-30
(`ISO_TOPK = 30`), the audited pipeline to top-40.

Note the log10 choice is scientifically defensible — promoter strengths span orders of
magnitude — so this is not an error so much as an **undocumented, dataset-specific
preprocessing step that the Methods do not state**, and which happens to decide whether
tryptophan looks compressible. Under D-4 the revision unifies on the audited round-08
pipeline (no per-dataset transforms), so tryptophan is −0.269 everywhere.

### Consequence for Figure 2A's message

Panel A argues that a ratio-to-black-box metric hides incompressibility. Regenerated on
round-08 (`fig2a_anchor_table_round08.csv`), **isoprenol carries that argument best**:
R²det 0.4322 with a ratio to ceiling of 0.962 — a landscape that does not compress while
the ratio metric says it almost fully does. β-carotene remains the high-absolute control
(0.9199, ratio 0.943). Tryptophan no longer illustrates the point, because its ceiling
collapses with it (ratio −2.02, clipped to 0). The panel should be rebuilt around
isoprenol and limonene (0.3896, ratio 0.623).

### Deliverables

- `fig2a_anchor_table_round08.csv` — Figure 2A regenerated, with the canonical values and
  the delta against them in the same file.
- `fig2b_population_round08.csv` — Figure 2B regenerated on the reconciled n = 78 panel
  (the canonical `fig3_population.csv` has n = 82). Note the committed file names are
  offset from the rendered figure numbers (`fig3_population.csv` feeds Figure **2**b),
  which is part of what R3 2.1 asks to be fixed.
- `fig2_oof_predictions.csv` — held-out predictions vs observations for the four anchors.
- `fig2_tryptophan_bisect.csv`, `fig2_tryptophan_laws.json` — the bisect and per-fold laws.
- `claim-artefact-map.csv` — 13 rows mapping each panel/claim to its source artefact,
  engine, settings, regenerated value and status.

---

## What was scoped down, and why

The machine was saturated throughout (load average ~50 on 10 cores; four of the user's
Docker containers pinned to cores 0–7 and WP-3 running concurrently), so every run used
`n_jobs=1` with BLAS threads pinned to 1. What that cost:

1. **One trajectory, not three.** Every configuration was run at t3 (subsample seed 3)
   only. The grid holds the trajectory fixed deliberately, so that the variation observed
   is attributable to the search configuration and not to resampling; WP-1 already
   establishes trajectory stability for the published configuration across t1/t2/t3. The
   GB1 addendum is the one place where resampling variance is measured directly, and it is
   large for near-zero-compressibility landscapes — so a reader should not assume the
   per-landscape R² values here are reproducible to better than ~0.1 on landscapes of that
   kind. Re-running the 30-configuration grid at t1 and t2 would cost about another hour
   of core time and is the first thing to add if the authors want it.
2. **Exhaustive selection on 14 landscapes, not 78.** Exhaustive search is over 1- and
   2-term models only (beyond 2 terms the combinatorics are not affordable here), and was
   run on the deep subset spanning effective d from 1.26 to 105.87. Because every pair of
   cost-3 terms already fits once L ≥ 8, the exhaustive cell is budget-sensitive only up
   to L = 8, so it was run at L ∈ {6, 10}; L = 10, 14 and 20 are identical for a two-term
   model.
3. **LASSO with interactions covers 29 landscapes, not 78.** It is the slowest baseline by
   two orders of magnitude: the cross-validated LASSO path over 820 interaction features
   took 50–100 s per landscape against about 1 s for symbolic regression, OLS and both
   trees together, and it stalled for more than 20 minutes of CPU on
   `GCN4_YEAST_Staller_2018` (nominal d 44, effective d 40.5), where the run was stopped.
   The remaining 49 landscapes were therefore run with `--no-lasso`, which is why
   symbolic regression, OLS, tree-3 and tree-5 cover all 78 while LASSO covers 29. The 29
   are the 12 curated landscapes plus the first 17 ProteinGym assays alphabetically, and
   they span effective d from 1.26 to 105.87, so they are not selected on any quantity
   related to the outcome. The LASSO conclusion (unstable, over 100 non-zero coefficients,
   significantly worse than the law on the paired median) is consistent across all 29 and
   would not plausibly reverse; but it is a subset result and should be reported as one.
4. **The published black-box ceiling was recomputed on 4 landscapes, not 78.** The
   selection comparison against the SVR (Referee 2 comment 6) needs the published
   48-point SVR tuning grid, which costs 144 SVR fits per fold. It completed for
   β-carotene, `pca-paperA`, `limonene` and `tryptophan` and was then stopped so the
   78-landscape baseline comparison could finish; the job was abandoned part-way through
   `vanlent-simulator`. Note also that top-100 overlap is uninformative for N ≤ 100 (it
   saturates at N), so for three of those four landscapes only top-1 regret is meaningful.
   The SVR ceilings themselves are unaffected by the search configuration, so WP-1's
   `r2_bb` is used as a control throughout Task A without re-running it.
5. **Not re-run at all:** `cdl/depth_sr.py` (Figure S1) and `cdl/sim_engine.py`
   (Figure 6). Both are outside WP-4's remit; their differing complexity budgets are
   documented in Task C and in `claim-artefact-map.csv` for disclosure rather than
   reproduction.

## Reproducing this package

All runs: `n_jobs=1`, BLAS threads pinned to 1, `nice`d, trajectory t3 (subsample seed 3),
published `KFold(5, shuffle=True, random_state=0)`. From this directory with
`PYTHONPATH=../analysis-base/src:../analysis-base/scripts`:

```
/usr/bin/python3 verify_engine.py                      # engine equivalence (run first)
/usr/bin/python3 run_grid.py --traj t3                 # Task A main grid   (24 min)
/usr/bin/python3 run_grid2.py --traj t3                # costs + prescreen  (4 min)
/usr/bin/python3 run_deep_selection.py --traj t3       # selection methods  (2 min)
/usr/bin/python3 run_baselines.py --traj t3 --subset all          # Task B
/usr/bin/python3 run_baselines.py --traj t3 --subset <deep ids> --with-blackbox
/usr/bin/python3 run_laws.py --traj t3                 # Task D
/usr/bin/python3 run_dataprops.py --traj t3            # Task C data handling
/usr/bin/python3 run_fig2.py                           # Task E
/usr/bin/python3 run_gb1_subsample.py                  # GB1 addendum
/usr/bin/python3 analyze_grid.py --traj t3 && /usr/bin/python3 analyze_grid2.py --traj t3
/usr/bin/python3 analyze_selection.py --traj t3
/usr/bin/python3 analyze_baselines.py --traj t3 && /usr/bin/python3 analyze_laws.py
```

Every long run shards to `shards/` and resumes; `logs/` holds the progress logs.
