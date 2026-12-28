# Input data

Run `make data` from the repository root to download the [cleaned archive](https://doi.org/10.5281/zenodo.21238983). You need it to refit models or audit the pilot assignments. The stored results suffice to rebuild the tables and figures.

| Source | Files in the archive | Included in the analysis |
| --- | --- | --- |
| Curated datasets | `data/cleaned/` contains 13 datasets, a manifest and the schema. | 12 landscapes. The nitrogen fixation library was excluded because columns could refer to different biological parts across constructs. |
| [ProteinGym](https://doi.org/10.5281/zenodo.15293562) | `data/proteingym/` contains the reference file and 69 combinatorial substitution assays. | 66 assays from 13 studies. The avGFP, GB1 and AAV assays are represented in the curated collection. |

The panel analysis samples up to 2,000 rows per curated dataset and 1,500 per ProteinGym assay. The simulated pilots average repeated measurements for each distinct design before sampling. See [Tables S1–S4](../analysis/si-tables) for sources, encodings and exclusions.
