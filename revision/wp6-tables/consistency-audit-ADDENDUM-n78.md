# Consistency audit addendum: n = 79 → n = 78

WP-6 built `consistency-audit.md` at **n = 79**, before the author decision (D-6) to remove
`smanski-nif`. This addendum **supersedes** the affected rows of that file. Rows not listed
here are unchanged and should be applied as WP-6 wrote them.

All counts verified per trajectory. The submitted manuscript's low-dimensional counts come
from **t3** (at n=82 the low-d count is 20 / 21 / 19 for t1 / t2 / t3, and the text says 19);
keep t3 as the reporting trajectory so the replacements are internally consistent, and state
in Methods which trajectory the counts come from — the submitted text does not say.

## Panel composition

`smanski-nif` is a metabolic-engineering dataset, so the protein and simulator counts are
unaffected; only the total and the metabolic count move.

| quantity | submitted | WP-6 (n=79) | **final (n=78)** |
|---|---|---|---|
| total landscapes | 82 | 79 | **78** |
| protein deep-mutational-scanning assays | 73 | 70 | **70** |
| metabolic-engineering datasets | 8 | 8 | **7** |
| mechanistic simulator | 1 | 1 | **1** |
| ProteinGym assays | 69 | 66 | **66** |
| curated datasets | 13 | 13 | **12** |

Check: 70 + 7 + 1 = 78. ✓

**Replacement sentence** (lines 235–236 and the Figure 4 caption at ~line 681):

> …across 78 design→phenotype landscapes (70 protein deep-mutational-scanning assays,
> 7 metabolic-engineering datasets and the mechanistic simulator)…

## Derived counts in the "necessary but not sufficient" passage (lines ~679–682)

Trajectory t3, final panel:

| quantity | submitted | **final (n=78)** |
|---|---|---|
| landscapes with effective d ≤ 6 | 19 | **18** |
| of those, falling short of full compression | 18 of 19 | **17 of 18** |
| higher-dimensional landscapes | 63 | **60** |
| higher-dimensional landscapes reaching full compression | none | **none** (unchanged) |

Check: 18 + 60 = 78. ✓

**Replacement:**

> …because 17 of the 18 landscapes with effective dimensionality ≤ 6 still fall short of that
> threshold, and none of the 60 higher-dimensional landscapes reach it at all.

Note WP-6's addendum figure of 61 higher-dimensional was correct at n=79; it is 60 at n=78.

## Figure 5A caption

| quantity | submitted | WP-6 (n=79) | **final (n=78)** |
|---|---|---|---|
| low-d landscapes | 19 | 18 | **18** |
| fully compressing among them | 1 (5.3%) | 1 (5.6%) | **1 (5.6%)** |

Unchanged from WP-6's value, because `smanski-nif`'s effective d ≈ 49–52 puts it well outside
the ≤ 6 band. β-carotene remains the sole full compressor in every trajectory and at every stage.

## Headline statistics

| statistic | submitted (n=82) | WP-6 (n=79) | **final (n=78)** |
|---|---|---|---|
| pooled ρ(compressibility, effective d) | −0.695 | −0.742 | **−0.736** [−0.763, −0.730] |
| pooled ρ(compressibility, nominal d) | −0.152 | −0.181 | **−0.159** [−0.179, −0.152] |
| pooled partial ρ(eff d \| nom d) | −0.738 | −0.774 | **−0.772** [−0.790, −0.762] |
| ProteinGym partial ρ(eff d \| nom d) | −0.819 | −0.882 | **−0.882** (unchanged) |
| ProteinGym partial ρ(nom d \| eff d) | +0.332 | +0.338 | **+0.338** (unchanged) |
| curated partial ρ(eff d \| nom d) | −0.705 | −0.705 | **−0.670** [−0.695, −0.561] |
| curated partial ρ(nom d \| eff d) | +0.550 | +0.550 | **+0.536** [+0.452, +0.565] |

The ProteinGym figures are unchanged because `smanski-nif` is curated.

**The pooled ρ(compressibility, nominal d) = −0.159 is not significant at n=78** — confirmed:
p = 0.117 / 0.166 / 0.183 for t1 / t2 / t3, so it is non-significant in every trajectory. Per
R2 5.1 it must be labelled descriptive and must **not** be described as a negative trend. By
contrast the effective-d correlation is p ≈ 5e−16 … 3e−14, so the contrast between the two is
the thing to report, not a weak nominal-d trend.

## Consequence of D-5 for this passage

Because the curated panel is now presented as illustrative rather than as population evidence
(D-5), the curated partial correlations above should **not** appear as a parallel population
result alongside ProteinGym. They belong in the SI, with the main text stating that the
12 curated datasets illustrate the range and that the population claim rests on ProteinGym
(n = 66) and the pooled panel (n = 78). Do not simply update the numbers in place.

## Also requires an SI paragraph

The removal of `smanski-nif` needs its own short SI note giving the encoding defect, the
leave-one-out showing it is not load-bearing (≤ 0.062 change), and the before/after headline
numbers — all three are in `../wp1-panel-reconciliation/final_panel.md` and
`../verification-notes.md`.

## Source

`../wp1-panel-reconciliation/final_panel.py` → `final_panel.{md,csv}`, `final_panel_ci.json`.
Re-runnable; seed 20261217.
