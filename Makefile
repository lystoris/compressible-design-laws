.PHONY: data reproduce figures verify verify-original verify-revision test test-all

# Download and unpack the Zenodo data archive (10.5281/zenodo.21238983) into data/.
# Safe to re-run: no-ops if data/cleaned/manifest.csv is already present.
data:
	/usr/bin/python3 scripts/fetch_data.py

# Full reproduction: results/ -> figure data -> figures -> tables.
# Requires data/ to be populated first (`make data`).
reproduce:
	/usr/bin/python3 scripts/run_panel.py --traj t3
	/usr/bin/python3 scripts/run_proteingym.py --traj t3
	/usr/bin/python3 scripts/run_sweep.py --traj t3
	/usr/bin/python3 scripts/run_decoupling.py --traj t1
	/usr/bin/python3 scripts/run_simulator.py
	/usr/bin/python3 scripts/build_figure_data.py
	Rscript figures/R/make_all.R
	if [ -f tables/make_tables.py ]; then /usr/bin/python3 tables/make_tables.py; fi

# Just the figures (assumes results/ already populated).
figures:
	/usr/bin/python3 scripts/build_figure_data.py
	Rscript figures/R/make_all.R

# Headline-number gates. Both exit non-zero on any mismatch.
#   verify-revision  the 40 numbers reported in the revised manuscript, against the
#                    78-landscape artefacts in revision/
#   verify-original  the 17 numbers reported in the original submission, against the
#                    82-landscape canon in results/
# See REPRODUCING.md section 2 for why there are two panels and two gates.
verify: verify-revision verify-original

verify-revision:
	/usr/bin/python3 verify_revision.py

verify-original:
	/usr/bin/python3 verify.py

# Fast test suite (excludes slow reproduction tests).
test:
	/usr/bin/python3 -m pytest -q -m "not slow"

# Full test suite, including slow reproduction tests.
test-all:
	/usr/bin/python3 -m pytest -q
