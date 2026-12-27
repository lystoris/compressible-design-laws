# Data dictionary — `landscape_registry.csv` and the regenerated tables

One row per design→phenotype landscape in the de-duplicated panel: **79 landscapes = 13 curated
+ 66 ProteinGym**. Built by `build_registry.py`; every numeric field is read from
`analysis-base/results/panel_t{1,2,3}.csv` and `analysis-base/results/proteingym_t{1,2,3}.csv`
at build time, so nothing is hardcoded and the table tracks the analysis.

`NA` always means *not available from the deposited material*. It is never a zero, never a
guess, and never a null that pandas invented: the file is written with literal `NA` strings and
must be read with `pandas.read_csv(..., keep_default_na=False)`. Every `NA` has a matching
sentence in the `notes` column saying what would be needed to fill it.

---

## 1. Identity and provenance

| Column | Type | Units | Definition |
|---|---|---|---|
| `landscape_id` | string | — | **Canonical identifier.** One convention for both streams: `TARGET_ORGANISM_Author_Year`, the form ProteinGym already uses. Curated rows were renamed into this convention so that study membership is extractable from the identifier by the same rule for all 79 rows (see §6). |
| `legacy_id` | string | — | The identifier used in the submitted manuscript, in `data/cleaned/manifest.csv` and in `results/*.csv`. **This is the join key to the analysis**; nothing in the pipeline was renamed. Use the old→new map in §6 to update cross-references. |
| `stream` | enum | — | `curated` (the 13 hand-curated datasets) or `proteingym` (the 66 retained ProteinGym combinatorial assays). |
| `study_key` | string | — | `Author_Year`. The **grouping key for the study-level pseudoreplication analysis**. Taken from the trailing `Author_Year` of the assay identifier — the same rule the analysis uses (`build_figure_data.py`: `str.extract(r"_([A-Za-z0-9]+_\d{4})")`) — and asserted equal to it for every ProteinGym row by `make_tables_fixed.py`. |
| `study_first_author`, `study_year` | string, int | — | Bibliographic first author and publication year. For ProteinGym rows these come from the reference file's own `first_author`/`year`. |
| `study_key_note` | string | — | Non-`NA` where `study_key` and the bibliographic year disagree (two assays: ProteinGym's identifier says `Faure_2021`, its reference file says 2022 — preprint vs published year; the grouping is unaffected because both assays carry the same label either way). |
| `study_doi` | string | — | DOI of the primary source, **after** WP-6 corrections. |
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
| `notes` | free text | — | Defects, caveats, and for every `NA` what would resolve it. For ProteinGym rows, the source paper title. |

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
| `N_total` | int | designs | Number of measured designs in the **deposited** table. |
| `N_analysed` | int | designs | Number actually used, after the random subsample cap. **The submitted Table 1 printed this value under a legend calling it "number of measured designs N"**, which understated 5 of 13 curated rows by up to 140-fold (gb1: 2,000 printed vs 149,360 measured). |
| `subsample_cap` | int | designs | 2,000 for the curated panel (`run_panel.py --max-n`), 1,500 for ProteinGym (`run_proteingym.py --max-n`). Note the submitted Methods say 1,500 for both; the curated cap is 2,000 (flagged separately as reconciliation item R-1). |
| `encoding_layout` | enum | — | `design_matrix` (one column per design variable in native value) or `mutation_list` (colon-separated mutation string parsed to per-position amino-acid identity). |
| `encoding_detail` | string | — | Human-readable encoding, consistent with the computed `nominal_d`. Replaces the hand-typed `SYS` strings of the original generator, two of which contradicted the computed value. |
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
| `domain` | enum | — | `metabolic`, `protein`, `simulator`. **In the submitted Table 1 this column held the selection labels instead** (D-2 below). |
| `selection_label` | enum | — | `positive`, `negative`, `contrast`, `keystone`, `simulator`, `protein-dms`. How the dataset entered the panel, not a property of it. Real and worth reporting — it documents the selection process — but it is not a domain. |

Bracketed `[min, max]` values are the **range over the three analysis trajectories** — the same audited
engine re-run under random seeds 1, 2 and 3, which govern the subsample and the random-forest
estimate. They are a resampling range, **not a confidence interval**, and not three independent
engines (the submitted Table S2 legend says "sparse-OMP, enumerative, depth-complexity engines";
that description belongs to the synthetic sweep, not the curated panel).

## 6. Naming convention and the old → new map

One convention for all 79 rows: **`TARGET_ORGANISM_Author_Year`**, uppercase target and organism
codes, mixed-case author surname, four-digit year. This is the convention ProteinGym already uses,
so the curated and ProteinGym streams now have structurally identical identifiers and `study_key`
is extractable from either by the same regex. The submitted panel instead mixed four conventions:
product names (`beta-carotene`, `tryptophan`, `limonene`, `isoprenol`), author-prefixed names
(`jervis-RBS`, `vanlent-pCA`, `vanlent-simulator`, `smanski-nif`), protein names (`gb1`, `avgfp`,
`aav`, `poelwijk`), and one internal anonymisation placeholder (`pca-paperA`).

| Legacy ID (as submitted) | Canonical `landscape_id` | Display name |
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

ProteinGym assay identifiers are unchanged. Note the three curated rows that duplicate ProteinGym
assays now carry the ProteinGym identifier where the primary attribution agrees (`SPG1_STRSG_Wu_2016`,
`GFP_AEQVI_Sarkisyan_2016`); the AAV row keeps `CAPSD_AAV2S_Bryant_2021` because ProteinGym attributes
that assay to Sinai 2021 while the library originates with Bryant 2021, and `deduplicated_against`
records the dropped identifier.

**Typography.** In prose use `β-carotene`, `p-coumaric acid`, `avGFP`, `eqFP611`, *Yarrowia
lipolytica* (italic); in identifiers and files use ASCII only (`BCAR`, `PCA`). The submitted
manuscript mixes `beta-carotene` (table) and `β-carotene` (text) for the same row.

## 7. Categories, abbreviations and the sign of R²det

**Compressibility categories** — exactly as implemented (`tables/make_tables.py`, thresholds
unchanged here):

| Category | Condition on the median R²det over the three trajectories | Count in the n=79 panel |
|---|---|---|
| `full` | ≥ 0.70 | 1 |
| `partial` | 0.40 ≤ R²det < 0.70 | 23 |
| `none` | < 0.40 | 55 |

The submitted artefacts used three different vocabularies for this one concept: `yes/partial/no`
(`make_tables.py`), `full/partial/none` (the Table 1 legend) and `full/partial-or-none`
(`build_figure_data.py` → `fig3_population.csv`). This registry and the regenerated tables use
`full/partial/none` throughout.

**Abbreviations.** *d*_nom, nominal dimensionality; *d*_eff, effective dimensionality; R²det,
coefficient of determination on held-out designs, 1 − SS_res/SS_tot — **never** a squared
correlation; *p*, number of encoded design columns; *n*/*N*, number of designs; DMS, deep
mutational scanning; SR, symbolic regression; SVR, support-vector regression; au, arbitrary units;
FC, fold change; CRISPRi, CRISPR interference; RBS, ribosome-binding site; DBTL,
design–build–test–learn; NA, not available from the deposited material.

**Why R²det can be negative.** `cdl.compressibility.run_anchor` splits the designs with
`KFold(5, shuffle=True, random_state=0)`, predicts every design from a model fitted without it,
pools the out-of-fold predictions into one vector, and scores that vector **once** with
`cdl.stats.r2_det(y, pooled)`. Because `r2_det` computes SS_tot from the mean of the vector passed
to it, the reference constant is the mean of the **full sample** — which is also the mean of the
pooled held-out set, since every design is held out exactly once. It is *not* a per-fold training
mean and *not* a per-fold test mean. So

> R²det < 0 ⟺ the out-of-fold predictions carry more squared error than the single constant equal
> to the sample mean.

That is the ordinary behaviour of an honest out-of-sample score; it is not a bug, and nothing is
floored at zero. In this panel exactly two cells are negative (`negative_r2_diagnostics.csv` holds
the per-fold evidence):

1. **`tryptophan` compressibility, −0.269.** Four of the five folds are positive (fold R²
   +0.05 to +0.30, train R² 0.25–0.41). The fifth fold selects the ratio term `TKL1/PFK1` and
   predicts a titre of **−476** on a phenotype whose observed range is 43.7–298.8; that one fold
   contributes **64 %** of the panel's total residual sum of squares and single-handedly pushes the
   pooled score below zero. The cause is numerical fragility of unguarded reciprocal/ratio terms
   (`1/(x+1e-6)`, `x_i/(x_j+1e-6)`) under out-of-fold extrapolation on a variable with a
   790-fold dynamic range, not an absence of signal — the black-box ceiling on the same folds is
   +0.133.
2. **`smanski-nif` black-box ceiling, −0.017.** Here the *law* is positive (+0.040); it is the
   **unrestricted** model that fails. With 1,641 one-hot indicator columns fitted to 80 constructs
   (*p*/*n* = 20.5), 64 training designs per fold, and a phenotype spanning 19.5–25,930 with skew
   3.80, a tuned RBF-SVR does marginally worse out of fold than predicting the mean. A negative
   black-box ceiling therefore means something specific and reportable: **at this sample size and
   encoding the landscape is unpredictable by any of the models considered**, so its near-zero
   compressibility says nothing about compressibility as such. See §8.

`gb1` is a third, benign case: its law R²det oscillates across seeds (+0.081 / +0.030 / −0.114)
about a true value of essentially zero, with all five folds flat (train R² ≈ 0.11–0.13) and no
pathological fold. Sign changes of that kind are what an out-of-sample score does when the quantity
it estimates is zero.

**No ProteinGym assay in the de-duplicated panel has a negative compressibility or a negative
black-box ceiling.** The single negative value in the submitted 69-row Table S1 was
`SPG1_STRSG_Wu_2016` (−0.387) — the duplicate of curated `gb1`, now dropped.

## 8. Known defects carried in `notes`

- `NIF_ECOLI_Smanski_2014` — the `slot0…slot114` columns are **positional indices into each
  construct's ordered parts list**, not slot-aligned design variables (construct 1 begins
  ` rS17, rT7, rCh, rRh2, …`; construct 2 begins ` P3, S3, Rh2, Ch, …`). Shorter lists pad with
  `NaN`, and the search in fact selects features named `slot99=nan`, `slot94=nan`, `slot105=nan`.
  Units are `counts` (source column `Nitrogenase Activity (counts)`), not "relative activity".
  1,732 categorical levels retain leading whitespace. The covariate `# transcription units` is
  discarded. The row's manifest status is already `needs-review`.
- `TRP_YEAST_Zhang_2020` — the phenotype is the deposited `GFP_rate` column, a reporter rate, not a
  tryptophan titre.
- `LIMO_ECOLI_Jervis_2019` — nominal *d* counts one-hot indicators, not the 6 RBS bases.
- `PCA_YEAST_MorenoPaz_2024` — legacy id is an anonymisation placeholder; the repo attributes the
  paper to van der Hoek, Crossref to Moreno-Paz.
- `CAPSD_AAV2S_Bryant_2021` — Bryant vs Sinai attribution conflict, both DOIs recorded.
- `RASK_HUMAN_Weng_2022_*` — ProteinGym records a DOI (`10.1101/2022.12.06.519127`) that does not
  exist; corrected to the sibling assay's `10.1101/2022.12.06.519122`, with the published version
  `10.1038/s41586-023-06954-0` recorded as secondary.
- `Q6WV12_9MAXI` — stale UniProt mnemonic; accession `Q6WV12` is stable.
