# The final analysis panel (n = 78)

Median [min, max] over the three random-seed trajectories. Partial correlations use the published `cdl.stats.partial_spearman` definition; the multi-control case is its documented generalisation.

## Audit trail: why the panel is 78 and not 82

| stage | n | reason |
|---|---|---|
| as submitted | 82 | — |
| editor de-duplication | 79 | three ProteinGym assays duplicated curated rows (Editor 2.1); identified by dataset identity, named by the editor |
| final | 78 | `smanski-nif` removed: its 115 `slot*` columns are an ordered parts list padded into fixed columns, not slot-aligned design variables |

## Headline statistics at each stage

| statistic | 82 as submitted | 79 editor de-dup | 78 final |
|---|---|---|---|
| pooled ρ(compressibility, effective d) | -0.695 [-0.721, -0.687] | -0.742 [-0.770, -0.735] | -0.736 [-0.763, -0.730] |
| pooled ρ(compressibility, nominal d) | -0.152 [-0.174, -0.147] | -0.181 [-0.202, -0.174] | -0.159 [-0.179, -0.152] |
| pooled partial ρ(eff d \| nom d) | -0.738 [-0.754, -0.724] | -0.774 [-0.794, -0.764] | -0.772 [-0.790, -0.762] |
| ProteinGym partial ρ(eff d \| nom d) | -0.819 [-0.821, -0.801] | -0.882 [-0.884, -0.866] | -0.882 [-0.884, -0.866] |
| ProteinGym partial ρ(nom d \| eff d) | +0.332 [+0.301, +0.345] | +0.338 [+0.302, +0.352] | +0.338 [+0.302, +0.352] |
| curated partial ρ(eff d \| nom d) | -0.705 [-0.724, -0.622] | -0.705 [-0.724, -0.622] | -0.670 [-0.695, -0.561] |
| curated partial ρ(nom d \| eff d) | +0.550 [+0.509, +0.601] | +0.550 [+0.509, +0.601] | +0.536 [+0.452, +0.565] |

## Editor point 3: does it survive the confounds? (n = 78, pooled)

| control | partial ρ | worst-trajectory p |
|---|---|---|
| none (raw) | -0.736 [-0.763, -0.730] | 3.31e-14 |
| nominal d | -0.772 [-0.790, -0.762] |  |
| sample size N | -0.731 [-0.762, -0.727] |  |
| encoded feature count | -0.736 [-0.754, -0.731] |  |
| black-box ceiling | -0.511 [-0.571, -0.485] | 7.87e-06 |
| all four jointly | -0.625 [-0.674, -0.603] | 1.33e-08 |

## The curated panel is illustrative, not population evidence (n = 12)

| statistic | value | worst p |
|---|---|---|
| raw ρ(effective d, compressibility) | -0.441 [-0.531, -0.378] | 0.226 |
| partial ρ given nominal d | -0.670 [-0.695, -0.561] | 0.073 |
| partial ρ given black-box ceiling | -0.158 [-0.160, +0.095] | 0.780 |

The association survives only when nominal d is the control. This is why the revised manuscript presents these datasets as illustrations spanning the effective-dimensionality range, and rests the population claim on ProteinGym (n = 66) and the pooled panel (n = 78).

## Compression stays rare

| | 82 | 79 | 78 |
|---|---|---|---|
| full compressors (R²det ≥ 0.7) | 1 [1, 1] | 1 [1, 1] | 1 [1, 1] |
| landscapes with effective d ≤ 6 | 20 [19, 21] | 19 [18, 20] | 19 [18, 20] |
| of those, fully compressing | 1 [1, 1] | 1 [1, 1] | 1 [1, 1] |

## Bootstrap 95% CIs, final panel (resampling landscapes, 10,000 replicates, seed 20261217)

| estimand | t1 | t2 | t3 |
|---|---|---|---|
| pooled ρ(eff d) | [-0.896, -0.575] | [-0.883, -0.536] | [-0.875, -0.530] |
| partial \| ceiling | [-0.778, -0.338] | [-0.735, -0.233] | [-0.744, -0.269] |
| partial \| all four | [-0.823, -0.489] | [-0.785, -0.400] | [-0.782, -0.437] |
