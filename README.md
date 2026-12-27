# Compressible Design Laws

Reproducibility code for:

> Xu, J., Tu, W. & Xu, J. "Effective dimensionality predicts when biological design
> landscapes compress into interpretable laws." *Digital Discovery* (Royal Society of
> Chemistry), 2026 (manuscript DD-ART-07-2026-000490, under revision).

- **Data (Zenodo):** [10.5281/zenodo.21238983](https://doi.org/10.5281/zenodo.21238983)
- **ProteinGym source subset (Zenodo):** [10.5281/zenodo.15293562](https://doi.org/10.5281/zenodo.15293562)
- **Code (GitHub):** [github.com/lystoris/compressible-design-laws](https://github.com/lystoris/compressible-design-laws)
- **How to reproduce, and what the gates do:** [`REPRODUCING.md`](REPRODUCING.md)

## Overview

Biological design landscapes — multi-gene metabolic engineering panels, combinatorial
protein deep-mutational-scanning assays — are sometimes well described by a sparse,
low-order interpretable law and sometimes are not. This repository provides the analysis
engine (`src/cdl/`) and the reproduction scripts that measure a landscape's
**compressibility** (how well such a law fits it) and its **effective dimensionality**
(how many design variables actually carry signal, as against the nominal number), and
that show effective dimensionality, not nominal dimensionality, predicting
compressibility across curated real datasets, the combinatorial subset of ProteinGym,
controlled synthetic sweeps, and a mechanistic pathway simulator.

## Install

Requires Python >= 3.9. **Checking the paper's numbers needs no install step** (see
below); for development and tests:

```bash
pip install -r requirements-lock.txt   # pinned versions of record
pip install -e ".[test]"
```

`requirements-lock.txt` pins the exact versions under which the deposited results were
produced. Rendering the publication figures additionally requires **R (>= 4.2)** with
`ggplot2`, `patchwork`, `scales`, `dplyr`, `readr`, `ggrepel`, `jsonlite` and `tidyr`;
the quantitative claims all reproduce in pure Python.

## Get the data

Data are not stored in git (`data/` is gitignored) — they are on Zenodo:

```bash
make data
```

This runs `scripts/fetch_data.py`, which downloads and unpacks
[10.5281/zenodo.21238983](https://doi.org/10.5281/zenodo.21238983) into `data/`. It is
safe to re-run: if `data/cleaned/manifest.csv` is present it no-ops, and if the download
cannot run it prints manual instructions pointing at the same DOI. See
[`data/README.md`](data/README.md) for the expected layout and per-dataset provenance.

## What `verify` does

```bash
make verify            # 57 checks across both gates; exits non-zero on any mismatch
make verify-revision   # 40 checks, the revised manuscript, 78 landscapes
make verify-original   # 17 checks, the original submission, 82 landscapes
```

Two gates, because **the revised paper analyses a different panel from the original
submission**. The original analysed 82 landscapes (13 curated datasets, 69 ProteinGym
assays); the revision analyses 78 (12 curated, 66 ProteinGym) after the de-duplication
and exclusions recorded under [`revision/`](revision/README.md). Several headline numbers
moved with the panel, so one gate cannot check both.

**Both gates check; neither regenerates.** They assert that every headline number the
paper prints is recomputable from the deposited artefacts, to a stated tolerance, and
exit non-zero otherwise. Running a gate on a stale `results/` tells you only that the
stale files are self-consistent with the paper. `make reproduce` is what regenerates,
from `data/`; the slow tests in `tests/` are where the search engines are re-run and
compared against audited golden outputs.

Both run from a bare checkout with no install: `verify.py`, `verify_revision.py` and
every script under `revision/` put `src/` on the path themselves.

For what each check covers, which claim maps to which artefact, and which of the three
search engines produced it, see [`REPRODUCING.md`](REPRODUCING.md) §2 and §4 and
[`revision/claim-artefact-map.csv`](revision/claim-artefact-map.csv) — 73 rows covering
every number and panel in the paper.

## Reproduce

```bash
make reproduce   # regenerate results/, figure data, figures, and tables from data/
make verify      # then check them
```

Other targets:

```bash
make figures     # rebuild figure data and render the original-submission figures
make test        # fast test suite (excludes slow reproduction tests)
make test-all    # full test suite, including slow reproduction tests
```

The revised manuscript's figures and supplementary tables are built from `revision/`:

```bash
/usr/bin/python3 revision/scripts/prep_figure_data.py   # revision/figure-data/
/usr/bin/python3 revision/scripts/build_si_tables.py    # revision/si-tables/
Rscript revision/figures/fig4.R                         # one figure
```

## Layout

| path | what it holds |
|---|---|
| `src/cdl/` | the analysis engine: compressibility, effective dimensionality, encodings, black-box ceiling, selection |
| `scripts/` | the original submission's drivers (`run_panel`, `run_proteingym`, `run_sweep`, `run_decoupling`, `run_simulator`) |
| `results/` | the original-submission canon, plus all three analysis trajectories |
| `figures/` | the original submission's figure data and R rendering code |
| `revision/` | the analyses behind the revised manuscript — see [`revision/README.md`](revision/README.md) |
| `tests/` | unit tests and slow golden-output reproduction tests |
| `verify.py`, `verify_revision.py` | the two headline-number gates |

## Licence

Code is released under the [MIT licence](LICENSE). Datasets fetched via `make data` carry
their own licences — see the Zenodo record and `data/cleaned/manifest.csv` for
per-dataset provenance and terms.

## Citation

See [`CITATION.cff`](CITATION.cff).
