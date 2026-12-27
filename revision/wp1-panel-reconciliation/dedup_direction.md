# WP-1: does it matter which copy of a duplicated landscape we drop?

Three landscapes appear in both panels. We kept the curated copy and dropped the ProteinGym assay. The alternative is to keep the ProteinGym copy and drop the curated row (13 -> 10 curated). If the headline numbers depend on that choice, the de-duplication would be doing argumentative work it should not do.

## Pooled (descriptive) Spearman rho, compressibility vs dimensionality

| variant | n | rho(effective d) | rho(nominal d) |
|---|---|---|---|
| no de-duplication | 82 | -0.695 [-0.721, -0.687] | -0.152 [-0.174, -0.147] |
| keep curated (adopted) | 79 | -0.742 [-0.770, -0.735] | -0.181 [-0.202, -0.174] |
| keep ProteinGym | 79 | -0.740 [-0.765, -0.737] | -0.181 [-0.197, -0.176] |

## Confound-controlled partial correlations

| variant | panel | n | partial rho(eff d \| nom d) | partial rho(nom d \| eff d) |
|---|---|---|---|---|
| no de-duplication | curated | 13 | -0.705 [-0.724, -0.622] | +0.550 [+0.509, +0.601] |
| no de-duplication | ProteinGym | 69 | -0.819 [-0.821, -0.801] | +0.332 [+0.301, +0.345] |
| keep curated (adopted) | curated | 13 | -0.705 [-0.724, -0.622] | +0.550 [+0.509, +0.601] |
| keep curated (adopted) | ProteinGym | 66 | -0.882 [-0.884, -0.866] | +0.338 [+0.302, +0.352] |
| keep ProteinGym | curated | 10 | -0.660 [-0.713, -0.470] | +0.531 [+0.373, +0.588] |
| keep ProteinGym | ProteinGym | 69 | -0.819 [-0.821, -0.801] | +0.332 [+0.301, +0.345] |

Median [min, max] over the three random-seed trajectories.