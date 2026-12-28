# Effective dimensionality and the accuracy of short equations in biological design

Joshua Xu, Weiming Tu and Jiabao Xu

How well can a short equation describe a biological experiment? Across 78 landscapes, we compare the accuracy of equations fitted by symbolic regression with the number of variables that contribute to a random forest’s predictions. We also test whether measurements from a small pilot can help anticipate equation accuracy on other designs.

## Explore the results

| Question | Where to look |
| --- | --- |
| Which datasets were analysed? | [12 curated landscapes and 66 ProteinGym assays](analysis/figure-data/fig4_population.csv) |
| Where does each reported value come from? | [Results, source files and verification checks](analysis/claim-artefact-map.csv) |
| What happens when the pilot size changes? | [Pilot estimates across 2,060 splits](analysis/wp2-pilot-validation/pilot_summary.csv) |
| Which equations did the search find? | [Fitted equations and held-out scores](analysis/si-tables/TableS13_representative_laws.csv) |
| How do the models compare? | [Model comparison](analysis/si-tables/TableS14_model_class_comparison.csv) |

[Tables S1–S16](analysis/si-tables) · [Figure data](analysis/figure-data) · [Plotting scripts](analysis/figures) · [Analysis guide](analysis)

## Reproduce the paper

Run these commands from the repository root in a Python environment. The recorded version is Python 3.9.6.

~~~sh
python -m pip install -r requirements-lock.txt
make verify PYTHON=python
~~~

With the [R packages installed](REPRODUCING.md#environment), run `make reproduce PYTHON=python` to rebuild the summary statistics, tables and figures from stored fits. Neither command needs a data download.

For refitting, see the [reproduction guide](REPRODUCING.md) and [input data](data/README.md). The [cleaned data](https://doi.org/10.5281/zenodo.21238983) and [ProteinGym source data](https://doi.org/10.5281/zenodo.15293562) are archived on Zenodo.

[Citation](CITATION.cff) · [MIT licence](LICENSE)
