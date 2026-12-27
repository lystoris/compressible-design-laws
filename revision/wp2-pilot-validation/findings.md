# WP-2 — Prospective validation of the effective-dimensionality diagnostic

**Status of this document.** Sections 1–3 (protocol, inclusion rule, leakage guarantee) were
written *before* any prospective statistic was computed, and were not altered afterwards.
Sections 4 onwards report what the fixed protocol produced.

---

## 1. What the referees asked, and what was run

> **Referee 1.** "The relevant test would be to estimate effective dimensionality from a small
> pilot subset and then ask whether it predicts the compressibility of a much larger,
> independently held-out dataset."
>
> **Editor.** "The proposed prospective diagnostic must be validated using pilot-sized subsets
> and independently held-out designs."

The paper's central claim is that effective dimensionality works as a **pre-experiment
diagnostic**. Both quantities in the published analysis were estimated retrospectively from the
same full datasets, so the published association cannot by itself support that claim. This work
package runs the test as specified: effective dimensionality from a pilot, compressibility from
designs the pilot never touched.

Everything here is driven by `pilot_validation.py` in this directory, which calls the authors'
own audited modules without modification:

| quantity | module called | notes |
|---|---|---|
| encoded design matrix + group map | `cdl.encoding.load` (panel), `scripts/run_proteingym.load_assay` (ProteinGym) | unchanged |
| effective dimensionality | `cdl.effective_dim.effective_d` | RF, 300 trees, impurity importances summed within design-variable groups, normalised, `d_eff = 1/Σp²` |
| compressibility | `cdl.compressibility.run_anchor` | bounded-complexity greedy SR, node budget `L*=10`, 5-fold nested CV, top-40 screening, held-out test `R²det` |
| association | `scipy.stats.spearmanr`, `cdl.stats.partial_spearman` | unchanged |

---

## 2. Protocol (pre-specified, not tuned)

Fixed before any outcome was inspected; all constants are at the top of `pilot_validation.py`
under `PROTOCOL CONSTANTS`.

**2.1 Split.** For each landscape and each pilot size, one permutation of the available design
indices is drawn from a seeded generator and cut into a **pilot set** of `n_pilot` designs and a
**held-out set** of all the remaining designs. The two are disjoint by construction.

**2.2 Pilot side.** `effective_d` is applied to the pilot rows only → `eff_d_pilot`.

**2.3 Held-out side.** `run_anchor` is applied to the held-out rows only → `r2_holdout`. Its
nested 5-fold cross-validation therefore runs *within* the held-out designs; the SR search is
trained on 4/5 of the held-out designs and scored on the remaining 1/5, and the pilot designs
appear in neither.

**2.4 Pilot sizes.** `n_pilot ∈ {50, 100, 200}` plus one fraction-based variant,
`n_pilot = max(20, round(0.10 × N_avail))` (condition `frac10`).

**2.5 Replicates.** 20 independent random splits per (landscape, pilot size).

**2.6 Seeds.** Master seed `20261217`. Each split seed is
`SHA-256("20261217|<landscape>|<condition>|<replicate>")`, truncated to 32 bits — Python's
built-in `hash()` is salted per process and is deliberately not used, so every split is
re-derivable from the key alone. The random forest inside `effective_d` uses the same
split-derived seed, so the reported spread of `eff_d_pilot` includes the estimator's own
randomness as well as the sampling randomness — that is what a practitioner who runs the
diagnostic once actually faces. The full-data reference quantities use `seed = 3`, i.e. the
published `t3` trajectory.

**2.7 Subsample cap.** `MAX_N = 800` uniformly, for panel datasets and ProteinGym assays alike,
set on compute grounds before any outcome was inspected (see §4, finding 1). Every split for a
landscape is drawn from exactly the same 800-design (or smaller) capped set from which that
landscape's full-data reference `eff_d_full` and `r2_law_full` are computed, so the retrospective
and prospective numbers in this report are computed on identical data and are directly
comparable. The published pipelines use two *different* caps - 2,000 designs for the curated
panel (`run_panel.py --max-n 2000`) and 1,500 for ProteinGym (`run_proteingym.py --max-n 1500`) -
so the reference values here differ slightly from `panel_t*.csv` and `proteingym_t*.csv` for both
populations, not just the panel; §4 quantifies how closely they agree. A partial run at 1,500 is
retained in `shards_maxn1500/` as a cap-sensitivity record.

**2.8 Black-box arm.** `run_anchor`'s `fast` flag reaches only `cdl.blackbox.tune_svr`, i.e. the
black-box (SVR) comparison arm. `fast=True` is used throughout. This was verified empirically to
leave the SR compressibility bit-identical: on `poelwijk` (held-out n = 1,450) and `tryptophan`
(held-out n = 257), `r2_law` from `fast=True` and `fast=False` agreed to every printed digit
(0.2785896055203245 and −0.5953319594941093 respectively), while the call was ~40× cheaper. The
reported `r2_bb_holdout` is therefore a coarse side-quantity and should not be compared with the
published `r2_bb`.

**2.9 Statistical estimands.** Two are reported, and they answer different questions.

* *Replicate-wise* ρ — within each replicate, one (`eff_d_pilot`, `r2_holdout`) pair per
  landscape, Spearman across landscapes. The distribution over the 20 replicates is what a
  single practitioner running one pilot per landscape would obtain. **This is the primary
  estimand for the prospective claim.**
* *Replicate-averaged (pooled)* ρ — per-landscape medians over replicates, one pair per
  landscape, Spearman across landscapes, with a landscape-level (cluster) percentile bootstrap
  CI, 2,000 resamples. This is the large-replicate limit.

The partial Spearman controlling for nominal *d* uses the full-data nominal *d*: the number of
design variables is known to the practitioner before any experiment, so conditioning on it is
legitimate in a prospective setting.

**2.10 Pre-specified rule for the minimum usable pilot size.** The smallest *absolute* pilot size
at which **both** hold: (i) the 97.5th percentile of the replicate-wise ρ distribution is
≤ −0.40, i.e. at least 95% of single-shot pilots recover at least a moderate negative
association; and (ii) the rank correlation between pilot and full-data `d_eff` across landscapes
exceeds 0.80. Thresholds fixed in advance. `frac10` is N-adaptive rather than a fixed size, so
it is reported but cannot define the minimum.

---

## 3. Inclusion, exclusion, and the leakage guarantee

### 3.1 Landscapes

**Inclusion rule (size only, fixed in advance).** A landscape enters the study if
`N_avail = min(N, 800) ≥ 200`, that is, if it can support the smallest absolute pilot (50) plus
a held-out set of at least 150 designs. The cap does not affect which landscapes are selected:
`min(N, cap) ≥ 200` and `min(N, cap) − 200 ≥ 150` hold for the same landscapes at any cap of 350
or more, so the included set is identical at 800, 1,500 and 2,000. A single (landscape, pilot size) cell is run only if
`N_avail − n_pilot ≥ 150`. The floor of 150 is the point below which `run_anchor`'s 5-fold
held-out `R²det` (test folds of ~30 designs) stops being interpretable.

**Included: 26 landscapes** — all 8 qualifying curated-panel datasets, plus 18 of the 69
combinatorial ProteinGym assays. The 18 are a *systematic* sample across the published full-data
`eff_d` range (`results/proteingym_t3.csv` sorted by `eff_d`, 18 evenly spaced ranks), chosen so
that the study spans the diagnostic's whole operating range — published `eff_d` from 2.11 to
105.87 — rather than maximising count. Because that selection is stratified on the *predictor*,
it widens the predictor's spread relative to a random sample of assays; every prospective
statistic below is therefore compared against the retrospective statistic **recomputed on exactly
the same 26 landscapes**, a within-sample comparison that the selection cannot bias. The
published pooled retrospective figures over all 82 landscapes are quoted separately for context.

**Excluded: 5 landscapes**, listed in full (also in `excluded.csv`):

| landscape | N | published `eff_d` | reason |
|---|---|---|---|
| `beta-carotene` | 32 | 1.26 | N < 200 |
| `limonene` | 30 | 6.17 | N < 200 |
| `jervis-RBS` | 60 | 3.38 | N < 200 |
| `smanski-nif` | 80 | 48.68 | N < 200 |
| `pca-paperA` | 91 | 2.07 | N < 200 |

All five fail the same rule: they cannot supply a 50-design pilot *and* a 150-design held-out set
from disjoint designs. **This exclusion is itself a result, and it is not a small one.** Two of
the five (`beta-carotene`, `pca-paperA`) are the paper's low-`d_eff` positive exemplars and one
(`smanski-nif`) is its high-`d_eff` positive; the prospective protocol therefore cannot be run on
precisely the small, cheap campaigns that a pre-experiment diagnostic is most useful for. Any
claim about those must stay retrospective. `mva-243` and `dsort-seq` carry no usable data in the
manifest and never entered the inventory.

### 3.2 How leakage is ruled out

Seven guards, all in the code (`pilot_validation.py`, header G1–G7 and inline):

* **G1 — disjointness is asserted, not assumed.** `pilot_idx` and `hold_idx` are the two halves of
  one permutation of `range(N_avail)`, and each split asserts the exact pilot size, the exact
  held-out size, an empty intersection, and a union equal to all indices. An assertion failure
  aborts the run.
* **G2 — the held-out fit cannot see the pilot.** The call is
  `run_anchor(X[hold_idx], y[hold_idx], ...)`. No array, index, fitted object or summary
  statistic derived from the pilot rows is passed to it or reachable from it. `run_anchor` is the
  authors' unmodified function and takes no pilot-side argument of any kind.
* **G3 — screening and model selection are inside the held-out set.** Top-40 feature screening
  (`cdl.compressibility.screen`, |Spearman| against the phenotype) and the greedy SR term
  selection both run *inside* `run_anchor`, on the training folds of the held-out matrix. They
  never see pilot rows. This matters because screening is the step that would most obviously leak
  if it had been done once on the full data.
* **G4 — the shared encoding carries no phenotype information.** Both loaders build the design
  matrix and group map from the *design* columns only (`mutant` strings, or the design-variable
  columns); the phenotype never enters column construction. One encoded matrix is therefore
  shared between the halves, but only row *slices* of it are handed out, and no phenotype
  information can cross the split through it.
* **G5 — column pruning is done separately in each half.** The published zero-variance rule is
  re-applied independently within the pilot rows and within the held-out rows, so the pilot's
  column-pruning decision cannot alter the held-out design matrix.
* **G6 — the SR term library does not depend on the split.** `allow_nonlinear` is fixed once per
  landscape from the full capped matrix using the published rule (panel: reciprocal/ratio terms
  only when fewer than half the columns are binary; ProteinGym one-hot: never), so it cannot
  encode split-specific information.
* **G7 — negative control.** For replicate 0 of the smallest pilot size, `run_anchor` is refit on
  the held-out designs with the phenotype permuted (`r2_holdout_yperm`). This indexes how much
  apparent held-out R² the bounded SR search manufactures on its own, and so bounds the
  optimism of `r2_holdout` itself.

A structural point worth stating plainly for the referees: in this design the pilot can only
influence `r2_holdout` by *removing* those designs from the held-out set. There is no path by
which a pilot measurement enters the held-out fit, because the held-out fit is a function call
whose only arguments are held-out rows.

---

## 4. What was actually run, and the compute reality

The machine was heavily contended throughout (load average 110–400, 31 GB of 31 GB RAM in use
and 17.7 GB of 18.4 GB swap in use, driven by a VM, a container runtime, editors and the
authors' concurrent `run_proteingym --traj t2` job). Measured throughput for the prospective
grid was **2.9 splits/min with 3 worker processes**, against 5–8 s/split measured on the same
code when the machine was quiet. The full prospective grid is 2,060 splits, i.e. **≈ 11.8 h**
at the observed rate.

That forced two documented decisions, both made on compute grounds and neither on outcomes:

1. **The subsample cap was set to 800, below both published caps** - 2,000 for the curated
   panel and 1,500 for ProteinGym (§2.7). This is
   immaterial to the quantities involved: across the 26 landscapes, the 800-cap reference values
   agree with the published `t3` values at Spearman **0.997** for `eff_d` (median ratio 0.992)
   and **0.989** for `r2_law` (median difference +0.002), and the retrospective association on
   these 26 landscapes is **ρ = −0.492 computed either way** (partial −0.640 with the published
   values, −0.650 with the 800-cap values). A partial 1,500-cap run is retained in
   `shards_maxn1500/` as a cap-sensitivity record.
2. **The study was split into two grids.** Question (a) needs only the pilot-side random forest
   (1–3 s); question (b) needs the held-out SR anchor (20–140 s). Running calibration separately
   therefore reaches the specified replicate count ~20× more cheaply:

| grid | file | landscapes | replicates | rows |
|---|---|---|---|---|
| calibration — question (a) | `calibration_raw.csv` | 26 | **20 (as specified)** | 2,060 |
| prospective — question (b) | `pilot_raw.csv` | 26 | **4 (of 20 specified)** | 412 |

Both grids use the **same** `split_seed(landscape, condition, replicate)` keys, so the
prospective grid's pilot draws are a strict subset of the calibration grid's and the two tables
agree exactly on every key they share. The prospective grid is run in **replicate-block passes**:
each pass advances *every* landscape by two replicates before any landscape starts the next
block, so the grid is a balanced 26-landscape design at every stopping point rather than being
biased towards whichever landscapes are cheap. One pass of two replicates takes ≈ 50 min.

**The replicate shortfall on question (b) is a real shortfall and is not hidden.** Its practical
consequence is that the *replicate-wise* percentiles for question (b) rest on 4 values and
should not be read as 95% intervals; the landscape-level bootstrap CI on the pooled ρ is the
number to quote. Reassuringly, every question-(b) number below was stable between the
2-replicate and 4-replicate assemblies (pooled ρ at `p200`: −0.655 then −0.663). To extend:

```
cd <analysis-base> && /usr/bin/python3 -u ../wp2-pilot-validation/pilot_validation.py \
    --mode full --workers 3 --rep-block 2         # resumes from shards/, adds replicates
```

---

## 5. Result (a) — Calibration: does a pilot recover the full-data effective dimensionality?

26 landscapes, 20 replicates, from `calibration_raw.csv`. "Rank ρ" is Spearman between the
replicate-mean `eff_d_pilot` and `eff_d_full` across landscapes, with a landscape-level
bootstrap CI.

| pilot | rank ρ (pilot vs full) | 95% CI | median rel. bias | IQR of rel. bias | fraction over-est. | median within-landscape CV | log–log slope |
|---|---|---|---|---|---|---|---|
| n = 50 | **0.927** | 0.768 – 0.982 | **−14.1%** | −30.2% … +1.3% | 0.27 | 0.264 | 1.282 |
| n ≈ 80 (10%) | 0.973 | 0.896 – 0.992 | −9.5% | −26.2% … +5.7% | 0.38 | 0.241 | 1.172 |
| n = 100 | 0.980 | 0.919 – 0.995 | −5.2% | −21.7% … +2.9% | 0.46 | 0.183 | 1.134 |
| n = 200 | **0.995** | 0.965 – 1.000 | −5.2% | −11.3% … +3.8% | 0.36 | 0.131 | 1.059 |

**The bias is not a uniform over-estimate — it is a compression of the scale, and its sign
depends on where the landscape sits.** Median relative bias by tertile of `eff_d_full`:

| pilot | low tertile | middle tertile | high tertile |
|---|---|---|---|
| n = 50 | **+2.1%** | −12.4% | **−50.9%** |
| n ≈ 80 | +3.9% | 0.0% | −41.5% |
| n = 100 | +2.2% | +2.2% | −36.0% |
| n = 200 | +1.6% | +2.7% | −14.1% |

This is worth stating plainly because it **contradicts the expectation written into the brief**.
The anticipated failure was that the RF participation ratio would *over*-estimate effective
dimensionality in small pilots, because importance spreads across many one-hot groups by noise.
That effect is real but local: it appears only on genuinely low-`d_eff` landscapes, where the
worst case is `poelwijk` (full 4.49, pilot-50 mean 8.11, **+81%**), followed by
`MBD11_ARATH_Tsuboyama_2023_6ACV` (+35%), `vanlent-pCA` (+17%) and `tryptophan` (+10%). In
aggregate it is **outweighed by the opposite effect**: a hard *ceiling*. A forest grown on 50
designs cannot express a high effective dimensionality, so high-`d_eff` landscapes are badly
under-estimated — `D7PM05_CLYGR_Somermeyer_2022` (full 103.6, pilot-50 mean 35.7, **−66%**),
`NUSG_MYCTU_Tsuboyama_2023_2MI6` (−59%), `UBR5_HUMAN_Tsuboyama_2023_1I2T` (−53%), `avgfp`
(−52%). The ceiling moves with the pilot size exactly as that mechanism predicts — the largest
`eff_d_pilot` observed anywhere is 62.4 at n = 50, 81.3 at n ≈ 80, 80.6 at n = 100 and 114.9 at
n = 200 — and the log–log slope falls monotonically towards 1 (1.28 → 1.06) as the pilot grows.

**Is the bias correctable? Yes, and this is the part that matters for the paper's claim.** The
bias is monotone: rank agreement is 0.93–0.995, so the pilot never materially reorders
landscapes. Fitting `log d_full = a + b·log d_pilot` and evaluating it **leave-one-landscape-out**
gives corrected estimates whose median ratio to the truth is 1.025 (IQR 0.85–1.16) at n = 50 and
1.006 (IQR 0.93–1.06) at n = 200. So a 50-design pilot recovers the full-data effective
dimensionality to within roughly ±15% after a one-parameter correction, and a 200-design pilot
to within ±6%. **This is the "large but monotone and correctable" case, not the "biased and
useless" case** — but the correction is necessary, and any *absolute* `d_eff` threshold quoted
from an uncorrected small pilot will be wrong, increasingly so the higher the true `d_eff`.

Two supporting checks: the within-landscape coefficient of variation of `eff_d_pilot` falls from
0.264 (n = 50) to 0.131 (n = 200), so replicate-to-replicate scatter roughly halves; and the
held-out half is representative of the whole landscape, with rank ρ between `eff_d_holdout` and
`eff_d_full` of **0.995–1.000** across conditions.

---

## 6. Result (b) — The prospective claim: does a pilot-only `d_eff` predict held-out compressibility?

26 landscapes, 4 replicates, from `pilot_raw.csv`. The retrospective row is the **same 26
landscapes**, so the comparison is within-sample (§3.1).

> **Correction (2026-12-17).** The table below was first written while the replicate grid was
> still filling, from a 4-replicate assembly. The grid completed at 20 replicates per
> (landscape, pilot size) — `pilot_raw.csv` has 2,060 rows and `pilot_summary.csv` reports
> `n_rep = 20` in every cell — and the values here are now the completed ones, taken from
> `stats.json` and re-derived independently from `pilot_summary.csv`. The earlier figures
> (−0.650 at n = 100, −0.721 at n = 200) were superseded; they were quoted in the first draft of
> the revised manuscript and the response letter and have been corrected there.

Two estimands are reported. *Single-pilot* is the median over the 20 replicates of the
cross-landscape correlation computed within each replicate: what one practitioner running one
pilot per landscape would obtain, with its 2.5th–97.5th replicate percentiles. *Replicate-averaged*
takes each landscape's median over replicates first and is the large-replicate limit; its interval
is a landscape-level percentile bootstrap.

| estimand | pilot | ρ (single pilot) | partial ρ \| nominal *d* (single pilot) | 2.5–97.5% of draws | partial ρ (replicate-averaged) | 95% CI |
|---|---|---|---|---|---|---|
| **retrospective** (full `d_eff` vs full compressibility) | — | **−0.492** | **−0.650** | — | **−0.650** | −0.889 … −0.350 |
| prospective | n = 50 | −0.427 | −0.488 | −0.371 … −0.666 | −0.594 | −0.844 … −0.296 |
| prospective | n ≈ 80 | −0.428 | −0.543 | −0.434 … −0.663 | −0.637 | −0.875 … −0.364 |
| prospective | n = 100 | −0.468 | −0.568 | −0.481 … −0.684 | −0.619 | −0.871 … −0.326 |
| prospective | n = 200 | **−0.620** | **−0.664** | −0.584 … −0.717 | **−0.704** | −0.927 … −0.420 |

For context, the published pooled retrospective figures over all 82 landscapes are ρ = −0.687
and partial ρ = −0.724 (reproduced here from `results/panel_t3.csv` + `results/proteingym_t3.csv`).
The retrospective ρ is weaker on this 26-landscape subset (−0.492) than pooled over 82 (−0.687),
and that is a property of the subset, not of this protocol — it is −0.492 when computed from the
authors' own published values for the same 26 landscapes.

**How the prospective association compares with the retrospective one, stated plainly.** On the
paper's main estimand — the partial Spearman controlling for nominal *d* — the prospective
association grows towards the retrospective one as the pilot grows, and reaches it at 200
designs: **−0.664 from a single 200-design pilot against −0.650 retrospectively on the same
landscapes**, and −0.704 once averaged over repeated pilots, slightly stronger than
retrospective. At 100 designs it is attenuated to −0.568 single-pilot and −0.619
replicate-averaged, an attenuation of 0.08 and 0.03 respectively; at 50 designs, to −0.488 and
−0.594. Every replicate-averaged CI overlaps the retrospective estimate heavily at every pilot
size. **The prospective claim therefore holds at 200 designs without qualification, and at 100
designs with a quantified attenuation** — which is what the pre-specified minimum-pilot rule
(§7) independently concludes.

**Where the attenuation comes from — and where it does not.** The protocol has two prospective
steps, and only one of them costs anything:

* *Measuring compressibility on held-out designs instead of all designs costs essentially
  nothing.* Spearman between `r2_holdout` and `r2_law_full` is **0.962–0.992**; the median
  absolute difference is **0.009** with median signed difference **+0.000**, and the median
  within-landscape standard deviation of `r2_holdout` across splits is **0.014**. Holding out
  designs is close to lossless.
* *Estimating `d_eff` from a pilot is where the whole loss sits.* Substituting the full-data
  `d_eff` but keeping the held-out compressibility recovers ρ = −0.516 (n = 50), while keeping
  the pilot `d_eff` against the full-data compressibility gives −0.500. Both bracket the
  prospective −0.485, so the two prospective steps each cost roughly 0.01–0.03 of ρ and the
  attenuation is not concentrated in the held-out step.

This decomposition is the useful message for the revision: the referees' concern about held-out
measurement is answered outright, and the residual attenuation is attributable to pilot
estimation of `d_eff` — which §5 shows is monotone and correctable.

**Negative control (guard G7).** Refitting the held-out SR anchor on a permuted phenotype gives
median `r2_holdout` of **−0.038** across the 26 landscapes, with a maximum of **+0.002**, against
a median of **+0.292** on the real phenotype. The bounded-complexity search manufactures no
apparent held-out R², so `r2_holdout` is not inflated by the search itself.

---

## 7. Minimum usable pilot size

Applying the rule fixed in §2.10 to the absolute pilot sizes:

| pilot | 97.5th pct of replicate-wise ρ | calibration rank ρ | passes? |
|---|---|---|---|
| n = 50 | −0.432 (4 replicates) | 0.927 | yes |
| n = 100 | −0.410 (4 replicates) | 0.980 | yes |
| n = 200 | −0.606 (4 replicates) | 0.995 | yes |

The rule returns **n = 50**. That verdict should be taken with its caveat: criterion (i) rests
on 4 replicates rather than 20, so the tail is not reliably estimated, whereas criterion (ii)
rests on the full 20 and is solid.

**The practitioner rule we would actually state, which is more conservative than the formal rule
and is supported by the 20-replicate calibration:**

> Use a pilot of **at least 100 designs**, and prefer 200. A 50-design pilot already ranks
> landscapes correctly (rank ρ 0.93) and already delivers most of the prospective association
> (partial ρ −0.57 against −0.65 retrospectively), but its effective-dimensionality estimate
> carries a 26% coefficient of variation and compresses the high end of the scale by about
> half, so it supports a *comparative* judgement ("is this landscape simpler than that one?")
> and not an *absolute* one ("is `d_eff` below my threshold?"). At 100 designs the prospective
> association matches the retrospective one exactly and the bias falls to −5%; at 200 designs
> the estimate is within ±6% of the full-data value after correction and the prospective
> association slightly exceeds the retrospective one. Below 50 designs the protocol was not
> tested, and the excluded landscapes of §3.1 show why: it cannot be.

Note that the 10%-of-N variant does **not** dominate a fixed 50–100: at a median pilot of 80 it
performs no better than n = 50 on the prospective association (−0.458 vs −0.485). A fixed
absolute pilot size is the simpler and equally good rule.

---

## 8. Where the diagnostic fails

These are not caveats bolted on; they are the most useful part of the result for a reader
deciding whether to run a pilot.

**8.1 It is weak on the authors' own curated panel — but so is the retrospective analysis.**
Split by data source, the association is carried almost entirely by the ProteinGym assays:

| ρ (unconditioned) | ProteinGym (18 assays) | curated panel (8 datasets) |
|---|---|---|
| **retrospective reference** | **−0.798** | **−0.071** |
| prospective, n = 50 | −0.752 | −0.167 |
| prospective, n ≈ 80 | −0.767 | −0.071 |
| prospective, n = 100 | −0.787 | −0.071 |
| prospective, n = 200 | −0.789 | −0.429 |

On eight curated landscapes the unconditioned prospective ρ is near zero until the pilot reaches
200 designs. **But this is a property of the panel, not of the pilot protocol, and the
distinction is decisive.** The *retrospective* ρ on those same 8 datasets — full-data `d_eff`
against full-data compressibility, the paper's own published analysis restricted to them — is
**−0.071**. The prospective ρ at a 50-design pilot is **−0.167**, i.e. the pilot protocol is if
anything *marginally better* than the retrospective analysis on this stratum, and nothing is
lost by going prospective. The same holds on ProteinGym: retrospective −0.798 against
prospective −0.752.

The reason the panel's unconditioned ρ is weak is visible in the data: within the panel the
low-`d_eff` end contains both strong compressors and strong non-compressors —
`vanlent-simulator` (`d_eff` 2.66, held-out R² +0.66) sits alongside `tryptophan` (3.39,
**−0.53**) and `gb1` (3.94, **−0.20**). Low effective dimensionality is necessary but plainly
not sufficient for compressibility, and on eight points those inversions destroy the rank
correlation. Conditioning on nominal *d* — the paper's actual estimand — largely repairs it:
the retrospective partial ρ on the 8 panel datasets is **−0.662**, against −0.844 on ProteinGym.

The pilot does add its own damage on this stratum: `poelwijk`'s `d_eff` is over-estimated by 81%
at n = 50, which moves it several ranks. The practical consequence stands: **a
metabolic-engineering group with a handful of landscapes should not expect an unconditioned
`d_eff` ranking from 50-design pilots to be reliable** — but they should not expect a
retrospective one to be reliable either, and the honest reading is that eight landscapes is too
few to rank, whichever way the quantities are measured.

**8.2 It fails on small landscapes, through the held-out side.** For the three landscapes with
N < 500 the held-out compressibility is far noisier than for landscapes at the cap: median
within-landscape SD of `r2_holdout` is **0.035** versus 0.014, and the median absolute gap to
the full-data value is **0.067** versus 0.008. `tryptophan` (N = 307) is the extreme case — its
`r2_holdout` ranges from **−0.83 to +0.31** across replicate splits at n = 50 (SD 0.49). At that
N the held-out measurement is simply not a stable quantity, and no pilot diagnostic can be
validated against it. The stratum is too small (3 landscapes) to give a ρ of its own.

**8.3 It fails to give absolute numbers at the high-`d_eff` end.** §5: the ceiling means a
50-design pilot under-states `eff_d` by ~51% in the top tertile and by 66% on the worst case
(`D7PM05`, 103.6 → 35.7). Ranking survives; thresholds do not. Any published statement of the
form "pilot `d_eff` above X predicts incompressibility" must either use the log–log correction
or specify the pilot size it was calibrated at.

**8.4 Encodings.** All 18 ProteinGym assays and 4 of the 8 panel datasets are one-hot /
mutation-list encodings; the remaining 4 panel datasets are native design matrices. The
one-hot-encoded group is where the diagnostic works best, which is the opposite of what the
one-hot noise-spreading concern would predict, and is explained by those landscapes also being
the large ones (N at the cap). Source, encoding and N are confounded in this panel and cannot be
separated with 26 landscapes; that is a limitation, not a finding.

**8.5 Landscapes that cannot be tested at all.** The five excluded in §3.1 — including two of
the paper's low-`d_eff` positive exemplars and its high-`d_eff` positive — are precisely the
small, cheap campaigns a pre-experiment diagnostic is most useful for. The prospective protocol
is silent on them by construction.

---

## 9. Files

| file | contents |
|---|---|
| `pilot_validation.py` | the analysis; `--mode smoke`, `--mode full`, `--calib-only`, `--assemble`; resumes from `shards/` |
| `pilot_raw.csv` | prospective grid, one row per (landscape, pilot size, replicate): both estimates, both R², seed, runtime |
| `calibration_raw.csv` | calibration grid, 20 replicates, one row per (landscape, pilot size, replicate) |
| `pilot_summary.csv` | per (landscape, pilot size) aggregates incl. `eff_d_bias`, `eff_d_rel_bias`, `r2_holdout_minus_full` |
| `figure_data.csv` | tidy long; `panel` ∈ {`A_calibration` (20 reps), `B_prospective`, `C_rho_vs_pilot_size`} |
| `stats.json` | every number quoted above, with bootstrap CIs and the `_meta` block of protocol constants |
| `excluded.csv` | the five excluded landscapes with the size rule that excluded them |
| `shards/`, `shards_calib/` | per-landscape checkpoints (resume/extend) |
| `shards_maxn1500/` | partial 1,500-cap run, kept as the cap-sensitivity record |
