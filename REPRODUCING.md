# Reproducing the analysis

Use the repository root as the working directory. The default build uses the stored fits. Run new model fits in a separate checkout to keep those inputs intact.

## Environment

The reference environment used CPython 3.9.6 and R 4.2.2 on macOS. [requirements-lock.txt](requirements-lock.txt) lists the Python and R package versions.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-lock.txt
make verify PYTHON=python
~~~

Python alone is sufficient to check the stored results. For plotting, install the following R packages. This command requests current versions. Use the versions recorded in the lock file to match the reference environment.

~~~r
install.packages(c("ggplot2", "patchwork", "scales", "dplyr", "readr", "ggrepel", "jsonlite", "tidyr"), repos="https://cloud.r-project.org")
~~~

## Rebuild the results

~~~sh
make reproduce PYTHON=python
~~~

The build repeats the Figure 3B resampling, summarises 2,060 pilot splits, propagates estimator uncertainty and bootstraps 25 sources. It writes [16 supplementary tables](analysis/si-tables), [plotting data](analysis/figure-data) and the [results map](analysis/claim-artefact-map.csv). It renders Figures 1–7, S2–S4 and the graphical abstract in `analysis/figures/out/` and copies the archived Figure S1 there. It finishes by checking the results.

| Command | Purpose |
| --- | --- |
| `make verify` | Check 40 study values, the archived Figure 3D and 6B calculations and 17 regression tests on upstream fits. |
| `make figures` | Render figures from existing inputs. |
| `make test` | Run the fast Python tests. |
| `make test-all` | Include slower tests that rerun analyses. Download the data first. |

To choose a Python interpreter, append `PYTHON=python` to any command above. The tabular outputs are CSV files. Document and workbook formatting are separate editorial steps.

## Check or refit the pilots

[Download the inputs](data/README.md) and check the assignments before refitting.

~~~sh
make data PYTHON=python
python analysis/wp2-pilot-validation/audit.py
~~~

The audit checks that a given design never appears in both the pilot and its evaluation set. The pilot analysis averages repeat measurements before splitting. Each pilot and its matched reference use the same sample of up to 800 distinct designs.

To fit the pilots again, start without checkpoints. A complete refit can take hours.

~~~sh
make pilot PYTHON=python
make reproduce PYTHON=python
~~~

## Scope of reproduction

The full panel retains replicate rows. [The sensitivity analysis](analysis/wp4-search-sensitivity/taskC_data_handling.csv) compares those fits with fits that average repeated measurements. The [input guide](data/README.md) explains the exclusions.

Figure 3D uses [1,620 archived rows](results/plot-inputs/fig2_effdim_pooled.csv). Figure 6B uses [100 simulator results](analysis/archive/selection_regime.csv). The individual records reproduce all nine pairs of effect sizes and all five pairs of selection means. The original grid generator and selection driver are unavailable. The independent grid reconstruction in [results/effdim_grid_t1.csv](results/effdim_grid_t1.csv) gives 0.647 for the effective-count effect, compared with a median of 0.730 across the nine archived runs and families.

The [review snapshot](https://github.com/lystoris/compressible-design-laws/tree/defcb7b9fd68097bb7bb7edff43db02ca0d254ce) preserves the exact paths used in the review attachment. Its `revision/` directory is now `analysis/`. The command `make revised` remains an alias for `make reproduce`.
