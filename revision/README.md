# Revision analyses

Use the repository root as the working directory. See [REPRODUCING.md](../REPRODUCING.md) for scope, commands and archived results.

The panel reconciles the original 82 entries, retaining 79 after removal of three duplicate assays and 78 after exclusion of smanski-nif. Files in wp1 to wp6 include intermediate and historical results. Use si-tables, figure-data and claim-artefact-map.csv for the final analysis.

- wp1 reconciles the panel and summarises study dependence.
- wp2 contains 2,060 simulated pilot splits. Its findings file records how repeats were handled.
- wp3 compares estimators and propagates row-resampling uncertainty.
- wp4 compares searches and models and records replicate sensitivity.
- wp5 reports partial correlations and inferential checks. Use the n78 files for the final panel. source_bootstrap.csv gives the pooled sensitivity by DOI.
- wp6 links assays and data sources. The registry retains the excluded curated dataset for provenance. Its legacy Table 1 is superseded by the manuscript and Tables S2–S3.
- archive contains original sweep cells, selected summary fields and 100 simulator selection results. The original 1,620 synthetic grid rows remain in figures/data at repository root.
