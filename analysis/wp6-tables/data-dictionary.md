# Source registry

The [registry](landscape_registry.csv) records 13 curated datasets and 66 ProteinGym assays after duplicate assays were removed. It retains the excluded nitrogen fixation library for provenance. The [analysis panel](../figure-data/fig4_population.csv) contains the 78 landscapes used in the study.

Join the registry to the fitted results by `legacy_id`. Read missing entries as literal `NA` with `pandas.read_csv(..., keep_default_na=False)`. See `notes` for source-specific details.

## 1. Identity and provenance

| Column | Type | Units | Definition |
|---|---|---|---|
| `landscape_id` | string | — | Unique identifier for a landscape. Section 6 links these names to the input files. |
| `legacy_id` | string | — | Key shared with the cleaned data and stored fits. |
| `stream` | enum | — | `curated` (the 13 hand-curated datasets) or `proteingym` (the 66 retained ProteinGym combinatorial assays). |
| `study_key` | string | — | Study identifier used to group assays for the study-level analysis. |
| `study_first_author`, `study_year` | string, int | — | Bibliographic first author and publication year. For ProteinGym rows these come from the reference file's own `first_author`/`year`. |
| `study_key_note` | string | — | Non-`NA` where `study_key` and the bibliographic year disagree (two assays: ProteinGym's identifier says `Faure_2021`, its reference file says 2022 — preprint vs published year; the grouping is unaffected because both assays carry the same label either way). |
| `study_doi` | string | — | Primary study DOI after checking the reference metadata. |
| `study_doi_as_recorded` | string | — | The DOI as recorded in the repo manifest / ProteinGym reference file, before correction. Differs from `study_doi` only where a correction was made, so every change is auditable. |
| `doi_status` | enum | — | `resolved` or `unresolved-*`, from `doi_verification.csv`. |
| `doi_resolved_citation` | string | — | Verbatim `first author (year) container – title` returned by doi.org content negotiation, so a human can check the DOI really points at the dataset it is attached to. |
| `secondary_doi` | string | — | A second DOI where one genuinely applies: the published version of a preprint, or a competing attribution. |
| `secondary_doi_note` | string | — | Why the secondary DOI exists, or why a mnemonic/DOI was corrected. |
| `accession_type` | enum | — | `uniprot_accession` or `NA`. |
| `accession` | string | — | UniProt primary accession, resolved from ProteinGym's `UniProt_ID` mnemonic through the UniProt REST API (`fetch_uniprot.py`) and cached in `uniprot_resolved.json`. Accessions are stable; mnemonics are not (one in this set, `Q6WV12_9MAXI`, is already stale). The metabolic-engineering landscapes have no single protein accession and are `NA`. |
| `data_source_file` | path | — | Path within the Zenodo data archive. |
| `data_source_url` | URL | — | `https://doi.org/10.5281/zenodo.21238983` (this study's data archive) or `https://doi.org/10.5281/zenodo.15293562` (ProteinGym's own record). |
| `raw_source_provenance` | string | — | The raw file the cleaned table was built from, and the raw phenotype column name within it. |
| `status` | enum | — | The repo manifest's status: `clean` or `needs-review`. One curated row (`smanski-nif`) is `needs-review` and is analysed anyway; see §7. |
| `deduplicated_against` | string | — | For the three curated rows that duplicate a ProteinGym assay, the dropped ProteinGym assay identifier. |
| `notes` | free text | — | Source limitations and explanations for unavailable fields. |

## 2. Biology

| Column | Type | Units | Definition |
|---|---|---|---|
| `organism` | string | — | Scientific name of the source organism, or `in silico (no organism)` for the simulator. |
| `organism_taxid` | int | — | NCBI taxonomy identifier (from UniProt for protein assays). |
| `taxon_group` | enum | — | `Human`, `Eukaryote`, `Prokaryote`, `Virus`, `Simulator` — ProteinGym's own `taxon` vocabulary, extended by one value for the simulator. |
| `target` | string | — | What was varied: the design variables for metabolic landscapes; protein, UniProt mnemonic, mutated region and entry length for protein assays. |

## 3. Phenotype

| Column | Type | Units | Definition |
|---|---|---|---|
| `phenotype_measured` | string | — | The quantity actually measured, named as the deposited column names it (so e.g. the tryptophan row records `GFP_rate`, the reporter rate that was measured, rather than "tryptophan"). |
| `phenotype_units` | string | as given | `mg/L`, `counts`, `dimensionless (fold change)`, `arbitrary units (au)`, `arbitrary fluorescence units`, `arbitrary flux units`, or `NA`. Three rows are `NA`: `jervis-RBS` (deposited column named `titre` but the manifest calls it a fold change), `vanlent-pCA` (batch-corrected, correction undocumented), `tryptophan` (reporter rate, units not stated in the source table). |
| `phenotype_scale` | string | — | Shape of the measurement scale: `continuous; strictly positive; linear`, `log scale`, `ratio of enrichment`, `log enrichment`, `rate`, plus the observed range or skew where it matters. ProteinGym rows also carry ProteinGym's `raw_DMS_directionality`. |
| `phenotype_observed_min`, `phenotype_observed_max` | float | as `phenotype_units` | Observed range over **all** deposited designs (before subsampling). Computed from the deposited file, not copied. |
| `assay` | string | — | The measurement: `Stability`, `Fluorescence`, `Binding (IgG)`, `Yeast growth`, shake-flask titre, etc. |
| `assay_method` | string | — | Selection/measurement technology: `cDNA display proteolysis`, `FACS`, `deep mutational scanning`, `multiplex CRISPRi`, `RBS library`, … |

## 4. Size and encoding

| Column | Type | Units | Definition |
|---|---|---|---|
| `N_total` | int | rows | Number of rows in the deposited table before sampling. |
| `N_analysed` | int | rows | Number of sampled rows used for fitting. |
| `subsample_cap` | int | rows | Maximum of 2,000 rows per curated dataset or 1,500 per ProteinGym assay. |
| `encoding_layout` | enum | — | `design_matrix` (one column per design variable in native value) or `mutation_list` (colon-separated mutation string parsed to per-position amino-acid identity). |
| `encoding_detail` | string | — | Description of how the inputs were encoded. |
| `n_encoded_columns` | int | columns | *p*: the number of encoded columns handed to the search after one-hot expansion and zero-variance removal. Reported because *p/n* governs out-of-sample behaviour: `smanski-nif` has p = 1,641 for n = 80 (p/n = 20.5), the extreme of the panel. |
| `nominal_d` | int | design variables | **Nominal dimensionality** *d*_nom: the number of design-variable *groups*, counted after zero-variance columns are removed. A one-hot block counts once. This is the value the analysis uses. |
| `nominal_d_recorded_in_manifest` | int | design variables | The value hand-recorded in `data/cleaned/manifest.csv`, where it differs. Two rows differ: `jervis-RBS` (24 recorded, 14 analysed, 6 actual design variables — the deposited file is already one-hot, so indicators are miscounted as variables) and `pca-paperA` (6 recorded, 5 analysed — factor `f6` is invariant and dropped). |

## 5. Results

| Column | Type | Units | Definition |
|---|---|---|---|
| `effective_d_median`, `_min`, `_max` | float | design variables | **Effective dimensionality** *d*_eff: the participation ratio 1/Σsᵢ², where sᵢ is the share of random-forest feature importance carried by design-variable group *i* (`cdl/effective_dim.py`). Measured independently of the symbolic-regression law. Median and [min, max] over the three trajectories. **Bounded**: 1 ≤ *d*_eff ≤ *d*_nom by construction, because the participation ratio of a probability vector of length *g* cannot exceed *g*. All 79 rows were checked; `build_registry.py` asserts the bound and there are **zero** violations. |
| `compressibility_r2det_median`, `_min`, `_max` | float | — | **Compressibility**: held-out R²det of the best bounded-complexity symbolic-regression law (node budget L* = 10). See §7 for sign. |
| `blackbox_r2det_median`, `_min`, `_max` | float | — | **Black-box ceiling**: held-out R²det of a tuned RBF-SVR on the same folds and features — how predictable the landscape is when interpretability is not required. |
| `compressibility_class` | enum | — | `full` / `partial` / `none`. See §7 for the exact thresholds. |
| `domain` | enum | — | Metabolic landscape, protein assay or simulator. |
| `selection_label` | enum | — | Role in selecting the source dataset. |

The three runs vary the subsample and random forest seed. The minimum and maximum describe the range across these runs.

## 6. Curated identifiers

| Input ID | Canonical `landscape_id` | Display name |
|---|---|---|
| `beta-carotene` | `BCAR_YARLI_Tu_2026` | β-carotene, *Y. lipolytica* (Tu 2026) |
| `tryptophan` | `TRP_YEAST_Zhang_2020` | Tryptophan pathway reporter, *S. cerevisiae* (Zhang 2020) |
| `limonene` | `LIMO_ECOLI_Radivojevic_2020` | Limonene, *E. coli* (Radivojević 2020) |
| `isoprenol` | `ISOP_PSEPU_Carruthers_2025` | Isoprenol, *P. putida* (Carruthers 2025) |
| `jervis-RBS` | `LIMO_ECOLI_Jervis_2019` | Limonene RBS library, *E. coli* (Jervis 2019) |
| `vanlent-pCA` | `PCA_YEAST_vanLent_2025` | *p*-Coumaric acid, *S. cerevisiae* (van Lent 2025) |
| `vanlent-simulator` | `FLUX_INSIL_vanLent_2023` | Kinetic DBTL simulator (van Lent 2023) |
| `poelwijk` | `RFP_ENTQU_Poelwijk_2019` | eqFP611 brightness (Poelwijk 2019) |
| `gb1` | `SPG1_STRSG_Wu_2016` | GB1 fitness (Wu 2016) |
| `avgfp` | `GFP_AEQVI_Sarkisyan_2016` | avGFP brightness (Sarkisyan 2016) |
| `aav` | `CAPSD_AAV2S_Bryant_2021` | AAV2 capsid viability (Bryant 2021) |
| `smanski-nif` | `NIF_ECOLI_Smanski_2014` | Refactored *nif* cluster (Smanski 2014) |
| `pca-paperA` | `PCA_YEAST_MorenoPaz_2024` | *p*-Coumaric acid, *S. cerevisiae* (Moreno-Paz 2024) |


## 7. Equation scores

The labels `full`, `partial` and `none` indicate median held-out R² ≥ 0.70, 0.40 ≤ R² < 0.70 and R² < 0.40 respectively. Scores pool predictions from all five test folds. A negative R² means the predictions had more squared error than the overall sample mean. [Table S15](../si-tables/TableS15_negative_r2_folds.csv) provides the fold-level diagnostics for the included landscapes.
