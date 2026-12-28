# WP-1 / R2-5.2: study-level bootstrap CIs for the study-collapsed correlation

Resampling unit is the **study group**, not the assay, so the interval respects the clustering that the four-level pseudoreplication analysis identified. 10,000 replicates, seed 20261217. Spearman rho between study-median effective dimensionality and study-median compressibility.

## Study-collapsed rho, before vs after de-duplication

| traj | | n groups | n assays | rho | 95% CI | CI width |
|---|---|---|---|---|---|---|
| t1 | before dedup | 16 | 69 | -0.476 | [-0.904, +0.132] | 1.036 |
| t1 | after dedup | 13 | 66 | -0.714 | [-0.949, -0.153] | 0.796 |
| t2 | before dedup | 16 | 69 | -0.532 | [-0.937, +0.089] | 1.026 |
| t2 | after dedup | 13 | 66 | -0.830 | [-0.978, -0.390] | 0.587 |
| t3 | before dedup | 16 | 69 | -0.438 | [-0.931, +0.197] | 1.128 |
| t3 | after dedup | 13 | 66 | -0.764 | [-0.967, -0.250] | 0.717 |

## How fragile is it?

| traj | | P(rho weaker than -0.5) | P(rho >= 0) |
|---|---|---|---|
| t1 | before dedup | 0.520 | 0.0640 |
| t1 | after dedup | 0.177 | 0.0094 |
| t2 | before dedup | 0.433 | 0.0471 |
| t2 | after dedup | 0.051 | 0.0015 |
| t3 | before dedup | 0.554 | 0.0899 |
| t3 | after dedup | 0.116 | 0.0040 |

## Leave-one-study-out (after de-duplication)

If a single study group carried the correlation, dropping it would move rho a lot. Three largest movers per trajectory:

| traj | study dropped | rho without it | change |
|---|---|---|---|
| t1 | Araya_2012 | -0.846 | -0.132 |
| t1 | Aakre_2015 | -0.636 | +0.078 |
| t1 | Tsuboyama_2023 | -0.636 | +0.078 |
| t2 | Araya_2012 | -0.937 | -0.107 |
| t2 | Ding_2023 | -0.783 | +0.046 |
| t2 | Tsuboyama_2023 | -0.783 | +0.046 |
| t3 | Araya_2012 | -0.916 | -0.152 |
| t3 | Ding_2023 | -0.699 | +0.064 |
| t3 | Aakre_2015 | -0.706 | +0.057 |
