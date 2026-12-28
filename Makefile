PYTHON ?= python3
.PHONY: verify reproduce figures data pilot test test-all revised

# Verify the study from the stored results without downloading input data.
verify:
	$(PYTHON) verify.py
	$(PYTHON) analysis/scripts/check_archives.py
	$(PYTHON) tests/check_inputs.py

# Recalculate the summary statistics and render the manuscript figures.
reproduce:
	$(PYTHON) analysis/wp5-confounds/task_d_fig3b_provenance.py
	$(PYTHON) analysis/wp2-pilot-validation/rebuild.py
	$(PYTHON) analysis/wp3-second-estimator/propagate_bootstrap.py
	$(PYTHON) analysis/wp6-tables/prepare_inputs.py
	$(PYTHON) analysis/scripts/build_si_tables.py
	$(PYTHON) analysis/scripts/source_bootstrap.py
	$(PYTHON) analysis/scripts/prep_figure_data.py
	$(PYTHON) analysis/build_claim_map.py
	$(MAKE) figures
	$(MAKE) verify

# Keep the command used in the review snapshot working.
revised: reproduce

figures:
	mkdir -p analysis/figures/out
	cp analysis/figures/FigureS1.png analysis/figures/out/FigureS1.png
	for file in analysis/figures/fig*.R analysis/figures/toc.R; do Rscript "$$file" || exit 1; done

data:
	$(PYTHON) scripts/fetch_data.py

pilot:
	$(PYTHON) analysis/wp2-pilot-validation/pilot_validation.py

test:
	$(PYTHON) -m pytest -q -m "not slow"

test-all:
	$(PYTHON) -m pytest -q
