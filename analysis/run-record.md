# Reproduction checks on 28 December 2026

The reference run used CPython 3.9.6 and R 4.2.2 on macOS. The [environment file](../requirements-lock.txt) lists package versions.

- `make reproduce PYTHON=python` rebuilt the summaries and figures in a clean checkout without downloading the source datasets. All 16 supplementary CSVs and 16 plotting CSVs matched the review snapshot byte for byte.
- `make verify` checked 40 study values and 17 input regression tests. All passed. The 1,620 archived synthetic grid rows reproduced nine pairs of effects for Figure 3D. The 100 archived simulator results reproduced five pairs of means for Figure 6B.
- `make test` passed 27 fast tests. The six slow tests were excluded.
- With the archived datasets present, `python analysis/wp2-pilot-validation/audit.py` verified all 2,060 split assignments across 26 landscapes. Excluding the two datasets with repeated designs gave partial correlations of −0.611 at 100 designs and −0.660 at 200.

The summary build uses stored model fits. The pilot fits include 140 splits recalculated after averaging repeated measurements of the same design.
