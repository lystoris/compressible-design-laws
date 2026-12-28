# Simulated pilots

The analysis uses 20 draws at each eligible size. There are 2,060 split results across 26 landscapes. The 18 ProteinGym assays were sampled systematically from the original ordering of 69. Pilot results describe this selected panel.

For the revision, identical feature vectors in tryptophan and vanlent-pCA were collapsed to a mean phenotype in first-appearance order before splitting. The 140 affected splits and their references were refitted, retaining 1,920 unaffected splits. The two revised datasets contain 291 and 397 designs. Run audit.py with the data to check all splits and the exclusion sensitivity.

At 100 and 200 designs the median nominal-adjusted correlations were −0.546 and −0.663, respectively. Matched full-sample correlations were −0.667 and −0.738. The 200-design pilot alone met both criteria on the full eligible sets. The 97.5th percentile across 20 draws is imprecise. No universal minimum follows.

The file pilot_raw.csv contains the split-level results. Run rebuild.py to derive calibration and statistical summaries from it. Run pilot_validation.py for a full search with the archived data. The 800-design cap applies to the pilot and its references. The main panel uses separate caps and retains replicate rows.
