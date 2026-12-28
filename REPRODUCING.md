# Reproducing the revision

Use a fresh extraction of the review snapshot. Keep the archived results intact in a separate copy when rerunning searches. All paths below start at the repository root.

## Environment

The reference environment uses CPython 3.9.6 and R 4.2.2 on macOS. Python analysis versions and R package versions are in requirements-lock.txt. The optional editable install is unnecessary for the commands below.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-lock.txt
Rscript -e 'install.packages(c("ggplot2","patchwork","scales","dplyr","readr","ggrepel","jsonlite","tidyr"),repos="https://cloud.r-project.org")'
make revised PYTHON=python
```

The R installation command requests current packages. For the recorded environment use the listed versions. On a machine with packages installed, skip installation. No data download is needed to regenerate summaries.

## What is regenerated

- `make revised` checks the original synthetic and simulator rows, repeats the Figure 3B resampling, recalculates pilot summaries from 2,060 split results, repeats uncertainty propagation, builds 16 supplementary CSVs, reruns the 25-source bootstrap, prepares plotting data, updates the claim map, draws Figures 1–7, S2–S4 and the TOC graphic and then runs both verification scripts. Outputs are in revision/si-tables, revision/figure-data and revision/figures/out. S1 is the original figures/FigS1_sweep_phase.png. Word and Excel composition are separate editorial steps.
- `make verify` alone checks 40 revised and 17 historical targets against stored results, with tolerances where indicated. See revision/claim-artefact-map.csv for values, status and input paths. Display and table entries are source links. Neither command refits the original 78-landscape panel.
- `make reproduce` runs the legacy drivers and figure scripts on the earlier panel. It overwrites some reference files. Use an independent copy for this target. The 82 historical entries include three duplicate ProteinGym assays and one excluded curated dataset.

## Refitting with data

Run `make data` or unpack the archived cleaned data into data/ as described in data/README.md. From the repository root run these commands with the environment activated.

```sh
python revision/wp2-pilot-validation/audit.py
make pilot PYTHON=python
make revised PYTHON=python
```

The audit checks design separation and repeats the exclusion analysis. A full pilot refit can take hours. Use a fresh checkout without previous checkpoints. The revised pilot averages duplicate phenotypes before partitioning and rejects repeated encoded designs. Earlier row splits should never be used as checkpoints. The supplied results incorporate new fits for all 140 affected splits. The remaining 1,920 were retained. Main-panel row sensitivity is in revision/wp4-search-sensitivity/taskC_data_handling.csv.

## Provenance

Figure 3B uses unfloored test scores for inference. The archive contains the three sweep outputs and selected fields from each original run summary. Figure 3D's nine pairs of effects can be recomputed from all 1,620 rows in figures/data/fig2_effdim_pooled.csv. The exact historical generator was unavailable. The independent t1 reconstruction in results/effdim_grid_t1.csv gives a median effective-count effect of 0.647, compared with 0.730 across the original cells grouped by trajectory and family. Figure 6A uses a separate log-flux fit. Figure 6B uses archived selection counts for 20 seeds at each size. The original selection driver is unavailable. The records permit exact recomputation of the means. Figure 6C uses archived enzyme sensitivities.

The wp6 manifest records the source inventory at preparation time. Raw publication files under ../paper are external references. Readers can use the source identifiers and cleaned data archive. The manuscript tables use the final panel in revision/si-tables. Intermediate files, including early panel counts and older analyses in work package notes, document the development history.
