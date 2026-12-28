# WP-1 de-duplication report

Dropped 3 ProteinGym assays duplicating curated rows: `GFP_AEQVI_Sarkisyan_2016` (= curated `avgfp`), `CAPSD_AAV2S_Sinai_2021` (= curated `aav`), `SPG1_STRSG_Wu_2016` (= curated `gb1`).

## Population size

| | before | after |
|---|---|---|
| total landscapes | 82 | 79 |
| curated | 13 | 13 |
| ProteinGym | 69 | 66 |

## Headline statistics, median [min, max] over three trajectories

| statistic | before (n=82) | after (n=79) |
|---|---|---|
| pooled rho(compressibility, effective d) | -0.695 [-0.721, -0.687] | -0.742 [-0.770, -0.735] |
| pooled rho(compressibility, nominal d) | -0.152 [-0.174, -0.147] | -0.181 [-0.202, -0.174] |
| curated partial rho, effective d | nominal d | -0.705 [-0.724, -0.622] | -0.705 [-0.724, -0.622] |
| curated partial rho, nominal d | effective d | +0.550 [+0.509, +0.601] | +0.550 [+0.509, +0.601] |
| ProteinGym partial rho, effective d | nominal d | -0.819 [-0.821, -0.801] | -0.882 [-0.884, -0.866] |
| ProteinGym partial rho, nominal d | effective d | +0.332 [+0.301, +0.345] | +0.338 [+0.302, +0.352] |

## Compression rarity (trajectory t3)

- full compressors (R2det >= 0.7): 1 -> 1 (beta-carotene)
- landscapes with effective d <= 6.0: 19 -> 18, of which fully compressing: 1 -> 1

## ProteinGym pseudoreplication, four levels (t3, correct study labels)

| level | n before | rho before | n after | rho after |
|---|---|---|---|---|
| pooled (all 66) | 69 | -0.780 | 66 | -0.853 |
| Tsuboyama within-protocol | 50 | -0.896 | 50 | -0.896 |
| 12 other studies | 19 | -0.468 | 16 | -0.715 |
| study-collapsed | 16 | -0.438 | 13 | -0.764 |

## Same assay, two encodings (answers R2 2.6)

| assay | traj | nominal d (curated / PG) | effective d (curated / PG) | R2det (curated / PG) |
|---|---|---|---|---|
| GFP_AEQVI_Sarkisyan_2016 | t1 | 233 / 233 | 93.18 / 90.06 | +0.073 / +0.083 |
| CAPSD_AAV2S_Sinai_2021 | t1 | 28 / 28 | 22.91 / 22.90 | +0.240 / +0.234 |
| SPG1_STRSG_Wu_2016 | t1 | 4 / 4 | 3.89 / 3.94 | +0.081 / -0.094 |
| GFP_AEQVI_Sarkisyan_2016 | t2 | 233 / 233 | 84.13 / 81.51 | +0.091 / +0.077 |
| CAPSD_AAV2S_Sinai_2021 | t2 | 28 / 28 | 23.61 / 23.60 | +0.221 / +0.218 |
| SPG1_STRSG_Wu_2016 | t2 | 4 / 4 | 3.92 / 3.95 | +0.030 / -0.387 |
| GFP_AEQVI_Sarkisyan_2016 | t3 | 233 / 233 | 80.81 / 79.58 | +0.102 / +0.083 |
| CAPSD_AAV2S_Sinai_2021 | t3 | 28 / 28 | 22.98 / 22.79 | +0.214 / +0.218 |
| SPG1_STRSG_Wu_2016 | t3 | 4 / 4 | 3.93 / 3.95 | -0.114 / -0.457 |

The curated pipeline encodes these as design matrices; the ProteinGym pipeline parses a mutation list. Effective dimensionality is near-identical across the two encodings, whereas compressibility is not.

