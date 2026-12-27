# WP-6 — Tables, metadata registry and consistency audit

Answers Referee 2 comment 4 and the second half of Editor point 2.

All outputs are in `DD-revision/rounds/round-01/new-work/wp6-tables/`. The original repository,
the working copy's `data/` symlink and `paper/` were read only; `analysis-base/tables/make_tables.py`
is unmodified and is superseded by the copy `make_tables_fixed.py` in this directory.

---

## 1. Headline: what was wrong, and what is fixed

The referee is right that the tables are not reusable, and the specific defects are worse than the
examples given. Thirteen are listed below; **eleven were not raised by any reviewer**. Two of the
referee's premises also turn out to be slightly off, and saying so precisely strengthens the reply.

### Defects the referee named

| | Defect | Status |
|---|---|---|
| **D-1** | **Table S1's `Study` column shows organism codes, not studies.** `make_tables.py` L115 builds it as `i.split("_")[1]`, which returns `AEQVI`, `HUMAN`, `YEAST`, `STRSG`… The `HUMAN` bucket silently merges Seuma 2022, Faure 2021 and Weng 2022; `YEAST` merges Melamed 2013, Pokusaeva 2019 and Staller 2018; `STRSG` merges Olson 2014 and Wu 2016. | **Fixed, and the headline numbers were never affected.** The *analysis* uses a different expression — `build_figure_data.py` L132, `str.extract(r"_([A-Za-z0-9]+_\d{4})")` — which yields proper `Author_Year` labels. That regex gives exactly 15 non-Tsuboyama studies and 16 study-collapsed groups on the 69-assay set, matching the manuscript. The bug was display-only. `make_tables_fixed.py` now takes the label from the identifier and **asserts** agreement with the analysis regex for all 66 assays, so the two can never diverge silently again. |
| **D-2** | **Table 1's `Domain` column holds internal selection labels.** It printed `positive`/`negative`/`keystone`/`contrast`/`simulator`, because `make_tables.py` wrote `man.loc[i, "group"]` into a column headed "Domain". The real domain column (`metabolic`/`protein`/`simulator`) exists in `fig3_population.csv` and was never used. | **Fixed**: two separate columns, `Domain` and `Selection label`. The selection label is kept, not deleted — it records how each dataset entered the panel, which is relevant to the selection-bias question — but it is no longer mislabelled as a domain. |
| **D-3** | **Three vocabularies for one category.** `make_tables.py` emitted `yes`/`partial`/`no`; the Table 1 legend defines `full`/`partial`/`none`; `build_figure_data.py` emits `full`/`partial-or-none`. | **Fixed**: `full`/`partial`/`none` everywhere, thresholds unchanged (≥ 0.70 / 0.40–0.70 / < 0.40 on the median over three trajectories). |
| **D-4** | **Inconsistent naming.** Four conventions across 13 rows — product names (`beta-carotene`, `tryptophan`), author-prefixed (`jervis-RBS`, `smanski-nif`), protein names (`gb1`, `avgfp`), and one **internal anonymisation placeholder** (`pca-paperA`). `beta-carotene` in the table vs `β-carotene` in the text for the same row. | **Fixed**: one convention, `TARGET_ORGANISM_Author_Year` — the form ProteinGym already uses, so curated and ProteinGym identifiers are now structurally identical and `study_key` is extractable from either by the same rule. `legacy_id` is retained in every table and the old→new map is in `data-dictionary.md` §6. Nothing in the pipeline was renamed. |
| **D-5** | **Missing units and missing DOIs/accessions.** No table carried units. The repo manifest records `in-house/TBC` for β-carotene and `TBC` for the simulator. | **Fixed; see §2.** Every one of the 79 rows now carries a resolving DOI. Two previously missing DOIs were recovered. Units are supplied for 10 of 13 curated rows and all 66 ProteinGym rows; the remaining 3 are marked `NA` with a stated reason. |
| **D-6** | **Table S1 "appears truncated", lacks phenotype and source columns.** | **Partly addressed.** The committed `TableS1_proteingym.csv` holds all 69 rows, so the truncation must be in the typeset supplement `.docx` — **someone must open `paper/submission/Xu_etal_DD_SupplementalInformation.docx` and confirm how many rows print**; I could not check it from the markdown mirror. The regenerated table is complete at 66 rows and gains `DOI`, `UniProt accession`, `Organism`, `Target`, `Phenotype measured`, `Units`, `Assay`, `Encoding`, `N_total`, `N_analysed` and `Black-box ceiling` columns. |

### Where the referee's premise needs a polite correction

**"smanski-nif shows negative R² values for compressibility and black-box ceiling."** Only the
black-box ceiling is negative (−0.017). Its *compressibility* is **positive** (+0.040). The panel's
negative compressibility is **tryptophan** (−0.269). These are two different rows with two different
causes (§3), and the distinction matters: a negative *ceiling* is the interesting one, because it
says the landscape is unpredictable by any model at that sample size.

**"Several ProteinGym assays show negative compressibility."** In the submitted 69-row Table S1
exactly **one** assay is negative, `SPG1_STRSG_Wu_2016` at −0.387 — and that assay is one of the
three duplicates of curated rows dropped by WP-1. **After de-duplication, no ProteinGym assay has a
negative compressibility, and none has ever had a negative black-box ceiling.** Verified across all
three trajectories.

### Defects found in the same pass that nobody raised

| | Defect | Severity |
|---|---|---|
| **D-7** | **`N` in Table 1 is the post-subsample count, under a legend that calls it "number of measured designs N" (L756).** Wrong for 5 of 13 rows: poelwijk 2,000 printed vs 8,192 measured; aav 2,000 vs 42,328; avgfp 2,000 vs 51,714; gb1 2,000 vs **149,360** (74× understated); simulator 2,000 vs **279,936** (140× understated). | **High** — it is the single most reuse-blocking error in the table, and a reader sizing a replication would be badly misled. Fixed: `N_total` and `N_analysed` are separate columns. |
| **D-8** | **`smanski-nif`'s design encoding is not a design matrix.** In the source workbook (`41587_2014_BFnbt3063_MOESM30_ESM.xlsx`, Sheet1) columns 1–116 sit under a **single merged header, "sequence of parts"**, and hold each construct's *ordered parts list*. They are not slot-aligned across constructs: construct 1 begins ` rS17, rT7, rCh, rRh2, …`, construct 2 begins ` P3, S3, Rh2, Ch, …`. `clean_all.py` renames them `slot0…slot114` and treats them as 115 categorical design variables. Shorter lists pad with `NaN`, and the search in fact selects features literally named `slot99=nan`, `slot94=nan`, `slot105=nan` (24 columns contain missing values; 824 missing cells of 9,200). 1,732 categorical levels retain leading whitespace. The covariate `# transcription units` is discarded. The phenotype is `Nitrogenase Activity (counts)`, not the "relative activity" the manifest records. | **Highest.** This row contributes nominal *d* = 115 — the second largest in the curated panel — to the partial-correlation analysis, and it is the row with the negative ceiling. Its manifest status is already `needs-review` ("REVIEW slot mapping"), so the repo knows. **It should be re-derived from the Smanski supplementary design tables, or dropped with that stated.** I have not changed the analysis; the defect is documented in the registry's `notes` column. |
| **D-9** | **`tryptophan`'s phenotype is a GFP reporter rate, not tryptophan.** The cleaned `phenotype` column is byte-identical, element for element over all 307 rows, to the raw column named **`GFP_rate`**. Table 1 presents the row as "S. cerevisiae / tryptophan", phenotype "rate/titre". | **Medium** — the row is not wrong, but it is mislabelled, and this is the row with the panel's only negative compressibility. |
| **D-10** | **Two citation errors in the manifest.** (a) `pca-paperA` is attributed to "van der Hoek et al. 2024"; Crossref gives **Moreno-Paz, Sara** as first author (van der Hoek is second), *ACS Synth. Biol.* **13**(4):1312–1322. (b) `aav` carries a Bryant/Sinai attribution conflict: the repo cites Bryant et al. 2021 *Nat Biotechnol* (10.1038/s41587-020-00793-4) while ProteinGym names the same file `CAPSD_AAV2S_Sinai_2021` and cites the Sinai bioRxiv preprint (10.1101/2021.04.16.440236). Both DOIs resolve; both are now recorded. | **Medium** |
| **D-11** | **Nominal *d* disagrees between the manifest and the analysis for two rows.** `jervis-RBS`: 24 recorded, 14 analysed — **and neither is the number of design variables, which is 6 RBS bases.** The deposited file is already one-hot (24 columns `rbs{1,2}_{1,2,3}_{A,C,G,T}`), so the loader counts indicators as variables and drops the 10 constant ones. `pca-paperA`: 6 recorded, 5 analysed, because factor `f6` (promoter `p16_CPR1`) takes a single value in all 91 designs. | **Medium.** `jervis-RBS` also means its *effective* d is computed over 14 indicator groups rather than 6 positions, so both axes are affected for that row. |
| **D-12** | **Table 1's encoding strings contradict its own `Nominal d`.** isoprenol reads "binary multiplex-CRISPRi (**≤67**)" against *d*_nom = 121. **The figure 67 appears nowhere** — not in the deposited table (121 varying binary sgRNA columns, all 121 non-constant), not in `manifest.csv` (which records 121), not in `clean_all.py` (which records "len ~121"). It occurs ONLY in the hand-typed `SYS` dict of `make_tables.py` (both copies) and the tables it generated. It should be deleted; 121 is right. The informative constraint is a different one: the raw export's `number_of_grna` column shows each construct carries **at most 4** sgRNAs drawn from the 121 targets, and 1,506 raw measurements over 1,254 distinct lines were aggregated to the 401 unique designs in the cleaned table. `pca-paperA` reads "6 categorical pathway factors" against *d*_nom = 5. | **Medium** — this is the specific question the brief asked to resolve, and it resolves in favour of 121. |
| **D-13** | **Three small ProteinGym metadata errors.** (a) `RASK_HUMAN_Weng_2022_binding-DARPin_K55` carries DOI `10.1101/2022.12.06.519127`, which returns HTTP 404 and is unknown to the bioRxiv API; the sibling assay carries `10.1101/2022.12.06.519122`, which resolves to the identical title. (b) Both Weng assays cite the preprint; the peer-reviewed version is *Nature* 2024, `10.1038/s41586-023-06954-0` (verified). (c) The mnemonic `Q6WV12_9MAXI` is stale — UniProt now uses `Q6WV12_9ALTO`; the accession `Q6WV12` is stable. | **Low**, but they are exactly the kind of thing a data reviewer checks. All three corrected with the original value preserved in `study_doi_as_recorded`. |
| **D-14** | Table 1 was sorted on the **formatted string** `"0.92 [0.92, 0.92]"` — a lexicographic sort of a numeric quantity. It happens to give the right order at two decimal places. | **Low**, now numeric. |

---

## 2. The metadata registry (Task A)

`landscape_registry.csv` — **79 rows × 52 columns**, one row per landscape, documented field by
field in `data-dictionary.md`. Built by `build_registry.py`, which reads the result files rather
than hardcoding anything, so the registry tracks the analysis as other work packages land.

**Every one of the 79 landscapes now carries a DOI that resolves.** 32 DOIs were checked by doi.org
content negotiation and the returned first author, year, journal and title are recorded verbatim in
`doi_verification.csv` so a human can check each match. 31 resolve; the one that does not is
ProteinGym's own typo (D-13a), which is corrected.

**Two DOIs recovered that the repo recorded as missing:**

- **β-carotene** — recorded as `in-house/TBC`. It is published: **Tu W, Xu J, Ma Y, Katsimpouras C,
  Stephanopoulos G, "Machine learning-driven optimization of metabolic balance for β-carotene
  production", *Metabolic Engineering* 94:192–201 (2026), DOI 10.1016/j.ymben.2025.12.002**
  (verified at doi.org; matches the PDF filed in `paper/datasets/Tu 2026 Metab Eng - beta-carotene/`).
  This matters more than the others: β-carotene is the panel's **only** full compressor and the
  worked example of the whole paper, and it was the one row with no citation.
- **Simulator** — recorded as `TBC`. It is **van Lent P, Schmitz J, Abeel T, "Simulated
  Design–Build–Test–Learn Cycles for Consistent Comparison of Machine Learning Methods in Metabolic
  Engineering", *ACS Synth. Biol.* (2023), DOI 10.1021/acssynbio.3c00186** (verified; matches the
  deposited `sb3c00186.pdf`).

**Accessions.** All 64 UniProt mnemonics in the retained ProteinGym set were resolved to stable
primary accessions through the UniProt REST API (`fetch_uniprot.py`, cached in
`uniprot_resolved.json`), plus `P06654` (GB1), `P42212` (avGFP), `P03135` (AAV2 VP1) and `Q8ISF8`
(eqFP611 / *Entacmaea quadricolor*) for the curated protein rows. ProteinGym publishes entry-name
mnemonics, which are not stable; the registry publishes accessions and keeps the mnemonic alongside.

**Units.** Supplied and sourced for 10 of 13 curated rows and all 66 ProteinGym rows. Two were
recovered from the raw material rather than copied:

- β-carotene: **mg/L**, from the authors' own deposited R script
  (`carotene_ml_framework.r` L330, axis label "Predicted β-Carotene (mg/L)").
- limonene: **mg/L**, from the raw EDD export's own `Y Units` column for measurement type
  `4-isopropenyl-1-methyl-cyclohexene`.
- smanski-nif: **counts**, from the source column header `Nitrogenase Activity (counts)` — the
  manifest's "relative activity" is wrong, which is why the range is 19.5–25,930 and not a percentage.

**Three rows remain `NA` for units, each with a stated reason and a stated resolution:**

| Row | Why `NA` | What would resolve it |
|---|---|---|
| `LIMO_ECOLI_Jervis_2019` | The deposited column is named `titre`; the manifest calls it "FC limonene" (fold change). Values cluster around 1 (0.092–1.908), consistent with a fold change, but the two records disagree. | The authors state whether the value is mg/L or a fold change against a named reference strain. |
| `PCA_YEAST_vanLent_2025` | The manifest calls it "batch-corrected titre"; the deposited column is simply `titre`, and the batch correction is undocumented in the repo. | The authors state the correction applied and whether the result is dimensionless. |
| `TRP_YEAST_Zhang_2020` | The deposited column is `GFP_rate` (D-9); the source table states no units for it. | The authors confirm the reporter quantity and its units from Zhang et al. 2020. |

No DOI, accession or unit anywhere in the registry was inferred. Where a value could not be
verified it is `NA` and the `notes` column says what is needed.

---

## 3. Why some R²det values are negative (Task B)

### The mechanism, established from the code

`cdl/compressibility.py::run_anchor` splits the designs with `KFold(min(5, n), shuffle=True,
random_state=0)`, predicts every design from a model fitted **without** it, pools the out-of-fold
predictions into a single vector, and scores that vector **once** with `cdl/stats.py::r2_det(y,
pooled)`. Because `r2_det` computes `SS_tot` from the mean of the vector handed to it, the reference
constant is the mean of the **full sample** — which is also the mean of the pooled held-out set,
since every design is held out exactly once. It is **not** a per-fold training mean and **not** a
per-fold test mean. (This answers the question the brief asked to settle; the distinction changes
the wording of the explanation, and the full-sample mean is the right one.)

So:

> **R²det < 0 ⟺ the out-of-fold predictions carry more squared error than the single constant equal
> to the sample mean.** That is the ordinary behaviour of an honest out-of-sample score, not a bug.
> Nothing is floored at zero, which is why negative values appear at all.

### The two negative cells in the panel, each verified per fold

Per-fold evidence is in `negative_r2_diagnostics.csv` / `.log`, produced by
`explain_negative_r2.py` (re-runnable).

**`tryptophan` compressibility = −0.269.** Four of the five folds are positive (fold R² +0.048 to
+0.302; train R² 0.25–0.41). The fifth selects the ratio term `TKL1/PFK1` and predicts a titre of
**−476** on a phenotype whose observed range is 43.7–298.8. That one fold contributes **64.3 %** of
the panel's total residual sum of squares and single-handedly drags the pooled score below zero.
The cause is numerical fragility of the unguarded reciprocal and ratio terms (`1/(x+1e-6)`,
`x_i/(x_j+1e-6)`) under out-of-fold extrapolation on a variable with a 790-fold dynamic range — not
an absence of signal: the black box on the same folds reaches +0.133. **This is itself a finding
worth reporting** (the term library can emit physically impossible negative predictions), and the
honest options are to clip predictions to the training range and report both numbers, or to report
it as it stands with this explanation. I have not changed the analysis.

**`smanski-nif` black-box ceiling = −0.017.** Here the *law* is positive (+0.040); it is the
**unrestricted** model that fails. With 1,641 one-hot indicator columns fitted to 80 constructs
(*p*/*n* = 20.5), 64 training designs per fold, and a phenotype spanning 19.5–25,930 with skew 3.80,
a tuned RBF-SVR does marginally worse out of fold than predicting the mean. A negative ceiling
therefore means something specific and reportable: **at this sample size and encoding the landscape
is unpredictable by any model considered**, so its near-zero compressibility carries no information
about compressibility as such. This is verified, not asserted — and given D-8 the encoding itself
is suspect, which is the more likely root cause.

**A third, benign case worth a sentence.** `gb1`'s law R²det oscillates across seeds
(+0.081 / +0.030 / −0.114) about a true value of essentially zero, with all five folds flat
(train R² 0.11–0.13) and no pathological fold. Sign changes of that kind are exactly what an
out-of-sample score does when the quantity it estimates is zero; the submitted Table 1 already
reports it honestly as "0.03 [−0.11, 0.08]".

### Compressibility categories, as implemented

| Category | Condition on the median R²det over the three trajectories | Count in the n = 79 panel |
|---|---|---|
| `full` | ≥ 0.70 | 1 |
| `partial` | 0.40 ≤ R²det < 0.70 | 23 |
| `none` | < 0.40 | 55 |

Thresholds are taken verbatim from `make_tables.py` and match the Table 1 legend; only the printed
words were wrong (D-3).

### Also confirmed: effective *d* never exceeds nominal *d*

Checked across all 79 rows, three trajectories: **zero** violations. This is structural, not
empirical — the participation ratio 1/Σsᵢ² of a probability vector of length *g* cannot exceed *g*,
and `effective_d` sums random-forest importances into exactly the `nominal_d` design-variable
groups, so 1 ≤ *d*_eff ≤ *d*_nom by construction. `build_registry.py` asserts the bound on every
build. The bound is worth stating in the Methods: it tells a reader that effective d is a genuine
sub-count of the nominal knobs, not a separate scale.

---

## 4. Deliverables

| File | What it is |
|---|---|
| `landscape_registry.csv` | **The machine-readable supplementary table.** 79 rows × 52 columns. Read with `keep_default_na=False` — `NA` is a deliberate marker. |
| `data-dictionary.md` | Every column, abbreviation, category and unit defined; the naming convention and old→new map; the negative-R² explanation; known defects. |
| `manifest.csv`, `manifest-edges.csv` | Provenance manifest: every output and input with SHA-256, byte size and row count, paths relative to the round root, plus the output→input edge list. Includes the raw primary sources under `paper/datasets/` (read-only). |
| `Table1_panel.csv` / `.md` | Regenerated Table 1, 13 curated rows, 18 columns, with the footnote defining every column, category and the sign of R²det. |
| `TableS1_proteingym.csv` / `.md` | Regenerated Table S1, **66** rows, with correct study labels, DOIs, accessions, organisms, phenotypes, units, encodings, both N columns and the black-box ceiling. |
| `TableS2_trajectories.csv` | Per-trajectory robustness, now carrying both canonical and legacy identifiers. |
| `curated_metadata.csv` | The hand-verified metadata overlay for the 13 curated rows, with a provenance sentence and a defect note per row. Editable by hand; the only file in the chain that is. |
| `doi_verification.csv` | 32 DOIs, resolution status and the verbatim resolved citation. |
| `uniprot_resolved.json` | 64 mnemonic → accession records with the resolution route. |
| `negative_r2_diagnostics.csv` / `.log` | Per-fold evidence behind every negative R²det. |
| `consistency-audit.md` | **Task D.** 40 located items across the manuscript, figure data and repo scripts. |
| `build_registry.py`, `make_tables_fixed.py`, `verify_dois.py`, `fetch_uniprot.py`, `explain_negative_r2.py`, `build_manifest.py` | Re-runnable scripts. Nothing is hardcoded from the submitted tables. |

**To regenerate everything:**

```sh
cd DD-revision/rounds/round-01/new-work/wp6-tables
/usr/bin/python3 fetch_uniprot.py                                     # network: UniProt REST
/usr/bin/python3 verify_dois.py                                       # network: doi.org
PYTHONPATH=../analysis-base/src /usr/bin/python3 build_registry.py --with-encoded-cols
/usr/bin/python3 make_tables_fixed.py
PYTHONPATH=../analysis-base/src /usr/bin/python3 explain_negative_r2.py
/usr/bin/python3 build_manifest.py
```

`make_tables_fixed.py` fails loudly if any study label disagrees with the analysis regex, and
`build_registry.py` fails loudly if effective *d* ever exceeds nominal *d*. Both are regression
guards, not decoration.

---

## 5. What still needs the authors

1. **`smanski-nif` (D-8).** Re-derive a genuine part-slot design matrix from the Smanski
   supplementary design tables, or drop the row and say so. Nothing else in WP-6 can settle this —
   it needs someone who knows the refactored *nif* cluster's architecture. Until it is settled, the
   row's nominal *d* = 115 and effective *d* ≈ 49 should be treated as provisional, and the negative
   ceiling explained as a consequence rather than as a property of the landscape.
2. **Three units (D-5 table above).** One sentence each from the authors closes them.
3. **Confirm the supplement `.docx` truncation (D-6).** Open
   `paper/submission/Xu_etal_DD_SupplementalInformation.docx` and count the printed Table S1 rows.
4. **`tryptophan` relabelling (D-9).** Confirm what `GFP_rate` measures and in what units.
5. **Simulator parameter set.** The DOI is now recorded, but the parameter set and software version
   used to generate the 6⁷ enumeration are not. One line in the Methods.
6. **Decide whether the three de-duplicated assays stay in the Zenodo data archive.** They are
   currently shipped in `data/proteingym/DMS_ProteinGym_substitutions/` and will be re-read by
   anyone who follows `run_proteingym.py`. Either remove them or state in the archive README that
   69 files are present and 66 are used, naming the three.
