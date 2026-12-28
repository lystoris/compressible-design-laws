PYTHON ?= python3
.PHONY: data reproduce figures verify verify-original verify-revision test test-all

# Download and unpack the Zenodo data archive (10.5281/zenodo.21238983) into data/.
# Safe to re-run: no-ops if data/cleaned/manifest.csv is already present.
data:
	$(PYTHON) scripts/fetch_data.py

# Original drivers: results/ -> figure data -> figures -> tables.
# Requires data/ to be populated first (`make data`).
reproduce:
	$(PYTHON) scripts/run_panel.py --traj t3
	$(PYTHON) scripts/run_proteingym.py --traj t3
	$(PYTHON) scripts/run_sweep.py --traj t3
	$(PYTHON) scripts/run_decoupling.py --traj t1
	$(PYTHON) scripts/run_simulator.py
	$(PYTHON) scripts/build_figure_data.py
	Rscript figures/R/make_all.R
	if [ -f tables/make_tables.py ]; then $(PYTHON) tables/make_tables.py; fi

# Just the figures (assumes results/ already populated).
figures:
	$(PYTHON) scripts/build_figure_data.py
	Rscript figures/R/make_all.R

# Headline-number gates. Both exit non-zero on any mismatch.
#   verify-revision  selected results in the revision, against the
#                    78-landscape artefacts in revision/
#   verify-original  the 17 numbers reported in the original submission, against the
#                    82-landscape canon in results/
# See REPRODUCING.md section 2 for why there are two panels and two gates.
verify: verify-revision verify-original

verify-revision:
	$(PYTHON) verify_revision.py

verify-original:
	$(PYTHON) verify.py

# Fast test suite (excludes slow reproduction tests).
test:
	$(PYTHON) -m pytest -q -m "not slow"

# Full test suite, including slow reproduction tests.
test-all:
	$(PYTHON) -m pytest -q

.PHONY: revised revised-figures pilot
revised:
	$(PYTHON) revision/scripts/check_archives.py
	$(PYTHON) revision/wp5-confounds/task_d_fig3b_provenance.py
	$(PYTHON) revision/wp2-pilot-validation/rebuild.py
	cd revision/wp3-second-estimator && $(PYTHON) propagate_bootstrap.py
	$(PYTHON) revision/scripts/build_si_tables.py
	$(PYTHON) revision/scripts/source_bootstrap.py
	$(PYTHON) revision/scripts/prep_figure_data.py
	$(PYTHON) revision/build_claim_map.py
	$(MAKE) revised-figures
	$(MAKE) verify

revised-figures:
	for file in revision/figures/fig*.R revision/figures/toc.R; do Rscript "$$file" || exit 1; done

pilot:
	$(PYTHON) revision/wp2-pilot-validation/pilot_validation.py
