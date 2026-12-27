# `revision/` — the analyses behind the revised manuscript

This subtree holds the analyses added or redone for the revision of

> Xu, J., Tu, W. & Xu, J. "Effective dimensionality predicts when biological design
> landscapes compress into interpretable laws." *Digital Discovery*
> (manuscript DD-ART-07-2026-000490).

It exists because **the revised paper analyses a different panel from the original
submission**, so the top-level `results/` alone no longer reproduces the reported
numbers. The original submission analysed 82 landscapes (13 curated datasets and 69
ProteinGym assays). The revision analyses **78** — 12 curated and 66 ProteinGym — after
the de-duplication in `wp1-panel-reconciliation/` and the exclusions in
`wp2-pilot-validation/`. Several headline values therefore moved: the curated-panel
partial correlation, for instance, is −0.670 in the revised paper where the original
reported −0.705.

Both canons are kept, and each has its own gate:

| | panel | artefacts | gate |
|---|---|---|---|
| original submission | 82 landscapes | `results/`, `figures/data/` | `make verify-original` (17 checks) |
| revised manuscript | 78 landscapes | `revision/` | `make verify-revision` (40 checks) |

`make verify` runs both. Neither gate re-runs a search; both check that the reported
numbers are recomputable from the deposited artefacts. See `../REPRODUCING.md` §2.

## Layout

| path | what it holds |
|---|---|
| `wp1-panel-reconciliation/` | de-duplication of the curated panel and the study-level bootstrap; defines the 78-landscape panel |
| `wp2-pilot-validation/` | the prospective pilot: 2,060 independent searches over 20 replicates at 100 and 200 designs |
| `wp3-second-estimator/` | the change of effective-dimensionality estimator, and the design-resampling bootstrap |
| `wp4-search-sensitivity/` | the 31-configuration search grid, the model-class baselines, and the Figure 2 reconciliation |
| `wp5-confounds/` | the partial-correlation ladders, the suppression analysis, and the nine-estimand confirmatory register |
| `wp6-tables/` | the landscape registry, per-dataset metadata and DOI verification behind Table 1 and Tables S1–S5 |
| `si-tables/` | the 16 supplementary tables as published, byte-identical to the Supplementary Information |
| `figure-data/` | the tidy inputs behind every revised figure panel |
| `figures/` | the R scripts that render Figures 2, 4, 5, 7, S2–S4 and the table-of-contents graphic |
| `scripts/` | `prep_figure_data.py` (builds `figure-data/`) and `build_si_tables.py` (builds `si-tables/`) |
| `claim-artefact-map.csv` | every number and panel in the paper → its artefact, its producing script, and which search engine produced it |
| `build_claim_map.py` | generates that map from `verify_revision.py`'s own check list |

## Running things here

Paths resolve from each script's own location, so a bare checkout works with no install
step. The analyses import `cdl` from the repository's `src/`.

```bash
/usr/bin/python3 ../verify_revision.py          # 40 checks, seconds
/usr/bin/python3 build_claim_map.py             # regenerate the claim map
/usr/bin/python3 scripts/build_si_tables.py     # regenerate si-tables/ from the wp artefacts
/usr/bin/python3 scripts/prep_figure_data.py    # regenerate figure-data/ from the wp artefacts
Rscript figures/fig4.R                          # render one figure (needs R; see ../requirements-lock.txt)
```

Re-running an analysis from raw data additionally needs `make data` at the repository
root, and takes hours rather than seconds.

## Two things this subtree does not contain

**`wp5-confounds/task_d_fig3b_provenance.py`** re-analyses the three pre-submission
sweep runs to establish Figure 3B's provenance. Those raw run directories are working
logs and are not deposited; the script's outputs
(`taskD_estimands_by_trajectory.csv`, `taskD_fig3b_provenance.json`) are, and are what
the manuscript and the downstream register read. Set `CDL_RESEARCH_LOOP` to a copy of
them to re-run it.

**Intermediate shards.** The pilot and the search grid were run in shards whose raw
per-shard outputs run to hundreds of megabytes. The aggregated outputs are deposited;
the shards are not.

## A note on floating-point reproducibility

`build_si_tables.py` reproduces 15 of the 16 supplementary tables byte for byte. Table
S10's p-values differ in digits beyond the fourteenth — the least-squares residualisation
behind a partial correlation is sensitive to BLAS operation order, which varies with
thread count. Every correlation, and every p-value at the precision the paper reports,
is identical. The committed tables are the ones the Supplementary Information prints.
