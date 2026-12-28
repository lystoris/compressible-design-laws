# Review snapshot checks, 28 December 2026

Environment used for the regenerated summaries and figures on macOS

- CPython 3.9.6 in a fresh virtual environment installed from requirements-lock.txt
- R 4.2.2 with the locally installed packages listed in requirements-lock.txt

Commands and results

- `python revision/wp2-pilot-validation/audit.py` with local input data verified all 2,060 distinct-design assignments. The exclusion analysis for the two repeated datasets gave partial correlations of −0.611 at 100 and −0.660 at 200.
- `make revised PYTHON=python` recomputed summaries and figures from stored fits, including the Figure 3B permutation analysis. The 1,620 original grid rows reproduced all nine effect-size pairs. The 100 simulator observations reproduced all five mean pairs. The run wrote 16 SI tables and 16 plotting CSVs. All 40 revision checks and 17 historical checks passed. Package build-version and deprecation warnings did not stop the build.

The pilot update separately refitted 140 splits and their full-sample references with the recorded Python analysis packages. This check does not represent a new fit of every historical search.
