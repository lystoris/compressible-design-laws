# Consistency audit — panel counts, study labels and category vocabularies

**Scope.** Every place in the submitted manuscript, tables and figure-data files where a panel
count, an assay count, a study label or a compressibility category appears, with what it says now
and what it must say after de-duplication (n = 79; 66 ProteinGym). Line numbers are from
`paper/v2/drafts/manuscript-master.md` (862 lines, READ-ONLY).

**Authority for the numbers.** Panel sizes and study counts below were recomputed directly from
`analysis-base/results/panel_t{1,2,3}.csv` and `proteingym_t{1,2,3}.csv`. The de-duplicated
headline correlations are WP-1's (`wp1-panel-reconciliation/dedup_report.md`), which reports
medians over the three trajectories; where the manuscript quotes a single-trajectory value I give
that trajectory's recomputed value too, and say which.

> **Caveat on the submission master.** `manuscript-master.md` carries a note (L623-634) saying the
> authoritative submission is the `.docx` at `paper/submission/Xu_etal_DD_Manuscript.docx`, with the
> supplement at `paper/submission/Xu_etal_DD_SupplementalInformation.docx`. Every edit below must be
> applied to the `.docx` pair as tracked changes; the line numbers here locate the same sentence in
> the markdown mirror. Referee 2's remark that "Table S1 appears truncated" cannot be checked
> against the markdown — the committed `TableS1_proteingym.csv` holds all 69 rows — so it almost
> certainly refers to the typeset table in the supplement `.docx`. **Someone must open that file and
> confirm how many rows actually print.** The regenerated `TableS1_proteingym.csv`/`.md` in this
> directory are complete at 66 rows.

---

## A. Panel size: 82 → 79

| # | Location | Currently says | Must say |
|---|---|---|---|
| A1 | L235 (Results R3, opening; section head L231) | "across 82 design→phenotype landscapes (73 protein deep-mutational-scanning assays, 8 metabolic-engineering datasets and the mechanistic simulator)" | **79** landscapes (**70** protein DMS assays, 8 metabolic-engineering datasets and the simulator) |
| A2 | L241 (Results R3) | "Spearman ρ = −0.69, n = 82" | ρ = **−0.74**, n = **79** (t3 recomputed: −0.735; WP-1 median over trajectories −0.742 [−0.770, −0.735]) |
| A3 | L241 (Results R3) | "no monotone relationship with nominal dimensionality (ρ = −0.15…)" | ρ = **−0.17** (t3 recomputed: −0.174; WP-1 median −0.181 [−0.202, −0.174]) |
| A4 | L273 (Results R4) | "Of the 82 landscapes, exactly one, β-carotene, reaches the full-compression threshold" | Of the **79** landscapes — the count of full compressors is unchanged at **1** |
| A5 | L275-277 (Results R4) | "18 of the 19 landscapes with effective dimensionality ≤ 6 still fall short… none of the 63 higher-dimensional landscapes reach it" | **17 of the 18** landscapes with *d*_eff ≤ 6 … none of the **61** higher-dimensional landscapes |
| A6 | L584 (Methods, population law) | "Across the 82-landscape population (13 curated datasets including the simulator, plus 69 ProteinGym assays)" | **79**-landscape population (13 curated including the simulator, plus **66** ProteinGym assays), **with a sentence stating the de-duplication** |
| A7 | L655 (Figure 3 legend, panel B) | "Across the 82-landscape panel" | **79**-landscape panel |
| A8 | L680-681 (Figure 4 legend, panel A) | "across 82 design→phenotype landscapes (73 protein deep-mutational-scanning assays, 8 metabolic-engineering datasets, 1 mechanistic simulator)" | **79** … (**70** protein DMS assays, 8 metabolic, 1 simulator) |
| A9 | L686-687 (Figure 4 legend, panel A) | "Spearman ρ(compressibility, effective d) = −0.69 (n = 82)" | ρ = **−0.74** (n = **79**) |
| A10 | L689 (Figure 4 legend, panel B) | "pooled Spearman ρ = −0.15, n = 82" | ρ = **−0.17**, n = **79** |
| A11 | L691-692 (Figure 4 legend) | "because the 82 landscapes are non-independent (69 are ProteinGym assays; see D)" | the **79** landscapes … (**66** are ProteinGym assays) |
| A12 | L705 (Figure 5 legend, panel A) | "among the 19 landscapes with effective d ≤ 6: only 1 (5.3%)" | among the **18** landscapes with *d*_eff ≤ 6: only 1 (**5.6 %**) |
| A13 | L677 (Figure 4 title) | "across ~80 real landscapes" | still accurate at 79 — no change needed, but check it is not "~82" in the `.docx` |
| A14 | L231 (R3 heading) | "across ~80 real landscapes" | accurate — no change |

**Unchanged and verified:** 8 metabolic-engineering datasets; 1 simulator; 4 curated protein
landscapes; 1 full compressor (β-carotene). Protein DMS = 66 ProteinGym + 4 curated = 70.

## B. ProteinGym assay count: 69 → 66

| # | Location | Currently says | Must say |
|---|---|---|---|
| B1 | L260 (Results R3) | "the 69 ProteinGym assays are not independent" | **66** ProteinGym assays |
| B2 | L261-262 (Results R3) | "50 come from a single megascale folding-stability study (Tsuboyama 2023) and the remaining 19 span 15 other studies" | 50 come from Tsuboyama 2023 and the remaining **16** span **12** other studies |
| B3 | L434 (Methods, datasets) | "the population analysis added the 69 combinatorial (multiple-mutant) ProteinGym assays" | added the **66** combinatorial ProteinGym assays **that are not duplicates of curated rows** (69 in ProteinGym's combinatorial subset, 3 dropped) |
| B4 | L591 (Methods, pseudoreplication) | "Because 50 of the 69 ProteinGym assays derive from a single megascale…" | 50 of the **66** |
| B5 | L593 (Methods, pseudoreplication) | "pooled across all 69 assays" | pooled across all **66** assays |
| B6 | L620 (Data availability) | "including the 69 combinatorial ProteinGym assays, are archived at Zenodo" | **66** — and note that the archive also contains the 3 dropped duplicates, or remove them from the archive |
| B7 | L697-698 (Figure 4 legend, panel D) | "because 50/69 assays come from one megascale study" | 50/**66** |
| B8 | L763 (Table S1 legend; section head L761) | "All 69 combinatorial (multiple-mutant) ProteinGym assays" | All **66** retained assays, **naming the three dropped** |
| B9 | `analysis-base/data/README.md` | "the 69 COMBINATORIAL (multi-mutant) DMS assays used" and "only the 69 assays with `includes_multiple_mutants = true`" | 69 assays are *present in the archive*; **66** are *used*. Both numbers belong in the README, with the three dropped named. |
| B10 | `analysis-base/scripts/run_proteingym.py` docstring | "Iterates the 69 COMBINATORIAL (multi-mutant) ProteinGym assays" | add the de-duplication step, or state that de-duplication happens downstream |

## C. Pseudoreplication levels: the four numbers in Figure 4D and Results R3

Recomputed for every trajectory, before and after de-duplication. The submitted Figure 4D values
match **trajectory t1 before de-duplication** exactly, which confirms `build_pseudorep()` in
`build_figure_data.py` is the source.

| Level | Submitted (t1, n = 69) | After de-duplication, t1 (n = 66) | t2 | t3 |
|---|---|---|---|---|
| pooled | −0.80 (n = 69) | **−0.87 (n = 66)** | −0.869 | −0.853 |
| Tsuboyama within-protocol | −0.91 (n = 50) | **−0.91 (n = 50)** — unchanged | −0.902 | −0.896 |
| other independent studies | −0.53 (n = 19, 15 studies) | **−0.74 (n = 16, 12 studies)** | −0.812 | −0.715 |
| study-collapsed | −0.48 (n = 16 groups) | **−0.71 (n = 13 groups)** | −0.830 | −0.764 |

| # | Location | Currently says | Must say |
|---|---|---|---|
| C1 | L263-265 (Results R3) | "ρ = −0.91, n = 50 … replicates across the 15 other studies (ρ = −0.53, n = 19; partial ρ with effective dimensionality −0.63) … collapsed to a single point (ρ = −0.48, n = 16)" | ρ = −0.91, n = 50 … across the **12** other studies (ρ = **−0.74**, n = **16**; partial ρ **must be recomputed** — it is not in any committed artefact) … collapsed (ρ = **−0.71**, n = **13**) |
| C2 | L266 (Results R3) | "The naive pooled value (−0.80)" | **(−0.87)** |
| C3 | L594-595 (Methods) | "within that single controlled protocol (n = 50), across the 15 other independent studies (n = 19), and with each study collapsed to a single point (n = 16…)" | n = 50; across the **12** other independent studies (n = **16**); collapsed (n = **13**) |
| C4 | L698-700 (Figure 4D legend) | "pooled −0.80 (n = 69), within that one controlled protocol −0.91 (n = 50), across 15 other independent studies −0.53 (n = 19), and study-collapsed −0.48 (n = 16)" | pooled **−0.87 (n = 66)**, within −0.91 (n = 50), across **12** other studies **−0.74 (n = 16)**, study-collapsed **−0.71 (n = 13)** |
| C5 | `paper/v2/figures/data/fig3_pseudorep.csv` | 4 rows: `all 69 (pooled) / 69 / −0.7954`; `Tsuboyama within-protocol / 50 / −0.9093`; `15 other studies / 19 / −0.5281`; `study-collapsed / 16 / −0.4765` | regenerate after de-duplication: `all 66 (pooled) / 66 / −0.868`; `Tsuboyama within-protocol / 50 / −0.909`; `12 other studies / 16 / −0.738`; `study-collapsed / 13 / −0.714`. **The level label itself hardcodes the count ("15 other studies"), so the figure's axis text changes too.** |
| C6 | `paper/v2/figures/data/fig3_population.csv` | 82 data rows | 79 rows after de-duplication; its `compresses` column must also switch to the `full/partial/none` vocabulary (see E2) |
| C7 | L596 / L585 (Methods) | "Study membership was taken from the ProteinGym assay identifiers." | accurate and should be **kept** — it is the sentence that makes the correct label rule explicit. Add that the rule is the trailing `Author_Year` of the identifier. |

## D. Study labels (Editor point 2, second half)

**The bug is display-only.** `analysis-base/tables/make_tables.py` line 115 built Table S1's
`Study` column as

```python
"Study": "Tsuboyama_2023" if "Tsuboyama" in i else i.split("_")[1] if "_" in i else ""
```

`i.split("_")[1]` is the **organism code**, so the submitted Table S1 shows 11 distinct "studies":
`9CNID, 9MAXI, AAV2S, AEQVI, CHLRE, CLYGR, HUMAN, MESOW, STRSG, YEAST, Tsuboyama_2023`. The
`HUMAN` bucket silently merges Seuma 2022, Faure 2021, Weng 2022; `YEAST` merges Melamed 2013,
Pokusaeva 2019, Staller 2018; `STRSG` merges Olson 2014 and Wu 2016. Only the Tsuboyama rows are
right, which is exactly what the Editor observed.

**The analysis never used that expression.** `scripts/build_figure_data.py` line 132 uses
`d["id"].str.extract(r"_([A-Za-z0-9]+_\d{4})")`, which returns the proper `Author_Year` label.
Verified: that regex yields **15** distinct non-Tsuboyama studies and **16** study-collapsed groups
on the 69-assay set — matching the submitted manuscript — and **12** and **13** after
de-duplication. **So no headline number was ever wrong because of this; only the printed table
was.** Say so plainly in the response letter, and point at the two line numbers.

| # | Location | Action |
|---|---|---|
| D1 | `analysis-base/tables/make_tables.py` L115 | superseded by `wp6-tables/make_tables_fixed.py`, which takes the label from the identifier's trailing `Author_Year` and **asserts** agreement with the analysis regex for all 66 assays (the assertion fails the build if they ever diverge) |
| D2 | submitted `TableS1_proteingym.csv` `Study` column | replaced: correct `Author_Year` labels for all 66 rows, plus new `DOI`, `UniProt accession`, `Organism`, `Phenotype measured`, `Units`, `Assay`, `Encoding`, `N_total`, `N_analysed` and `Black-box ceiling` columns |
| D3 | Table S1 legend (L763) | add: "study label = the trailing `Author_Year` of the ProteinGym assay identifier, the same key used for the study-level pseudoreplication analysis" |
| D4 | **New inconsistency found** | Two assays are identified `DLG4_HUMAN_Faure_2021` and `GRB2_HUMAN_Faure_2021` while ProteinGym's own reference file records `first_author = Faure, year = 2022` for both (the published paper is Faure et al. 2022 *Nature*, DOI 10.1038/s41586-022-04586-4 — verified). Preprint year in the identifier, publication year in the metadata. **The grouping is unaffected** (both assays get the same label either way), but the registry records the discrepancy in `study_key_note` and the tables print the identifier-derived label. State the convention once. |

## E. Compressibility category vocabulary

Three different vocabularies were shipped for one concept:

| # | Artefact | Vocabulary | Fix |
|---|---|---|---|
| E1 | `analysis-base/tables/make_tables.py` → `Table1_panel.csv` `Compresses` column | `yes` / `partial` / `no` | → `full` / `partial` / `none` |
| E2 | `analysis-base/scripts/build_figure_data.py` → `fig3_population.csv` `compresses` column | `full` / `partial-or-none` (binary; it collapses the partial band the figure then draws) | → `full` / `partial` / `none`, using the same two thresholds |
| E3 | Table 1 legend (L757-758) and Figure 4A legend (L683-684) | `full` (≥ 0.7) / `partial` (0.4–0.7) / `none` (< 0.4) — **this is the correct one** | keep; make the tables match it |

Thresholds are unchanged: full ≥ 0.70, partial 0.40 ≤ R²det < 0.70, none < 0.40, applied to the
median over the three trajectories. Counts in the n = 79 panel: **1 full, 23 partial, 55 none**.

## F. Other table-level defects found in the same pass

| # | Location | Problem | Fix |
|---|---|---|---|
| F1 | Table 1 `Domain` column | holds the internal **selection labels** (`positive`/`negative`/`keystone`/`contrast`/`simulator`), because `make_tables.py` wrote `man.loc[i, "group"]` into a column headed "Domain". The real domain column (`metabolic`/`protein`/`simulator`) exists in `fig3_population.csv` and was never used in the table. | two separate columns: `Domain` and `Selection label` |
| F2 | Table 1 `N` column + legend (L756) | the legend calls it "number of measured designs N" but the value is the **post-subsample** count. Wrong for 5 of 13 rows: poelwijk 2,000 vs 8,192; aav 2,000 vs 42,328; avgfp 2,000 vs 51,714; gb1 2,000 vs **149,360** (74× understated); simulator 2,000 vs **279,936** (140× understated). | `N_total` and `N_analysed` as separate columns, both defined in the legend |
| F3 | Table 1 `Encoding` strings | hand-typed and contradicting the computed `Nominal d`: isoprenol reads "binary multiplex-CRISPRi (**≤67**)" against *d*_nom = 121; pca-paperA reads "**6** categorical pathway factors" against *d*_nom = 5 | encoding text now generated from the registry. **The figure 67 appears nowhere in the data, the manifest or the cleaning code** — the deposited isoprenol table has 121 varying binary sgRNA columns and the manifest records 121. Delete "≤67"; 121 is right. |
| F4 | Table 1 row ordering | sorted on the **formatted string** `"0.92 [0.92, 0.92]"`, a lexicographic sort of a numeric quantity. It happens to give the right order at two decimal places; it is not robust. | numeric sort |
| F5 | Table 1 / text naming | `beta-carotene` (table) vs `β-carotene` (text) for the same row; four different naming conventions across 13 rows; `pca-paperA` is an internal **anonymisation placeholder** | one convention (`TARGET_ORGANISM_Author_Year`), with `legacy_id` retained and the old→new map in `data-dictionary.md` §6 |
| F6 | Table S2 legend (L767-771) | describes the three trajectories as "sparse-OMP, enumerative, and depth-complexity symbolic-regression engines with independent surrogates". They are **one engine under seeds 1/2/3** (`run_panel.py`: `seed = {"t1":1,"t2":2,"t3":3}`). Already flagged as WP-1 P-2; repeated here because it is a table legend. | rewrite the legend; it is stability to resampling, not to engine choice |
| F7 | `data/cleaned/manifest.csv` nominal_d | disagrees with the analysed value for two rows: `jervis-RBS` 24 vs 14 (and the true design is 6 RBS bases); `pca-paperA` 6 vs 5 (factor `f6` is invariant) | both recorded in the registry (`nominal_d` and `nominal_d_recorded_in_manifest`); the manifest should be corrected |
| F8 | `data/cleaned/manifest.csv` | contains two rows that are not in the panel: `mva-243` (its CSV does not exist, so every run prints `[err] mva-243`) and `dsort-seq` (`pending-download`). Already WP-1 P-3. | remove both before release or mark them "not included in this release" |
| F9 | Figure 4A legend (L685-686) labels | "RL20 (nominal 59), CBPA2 (nominal 72)" — **both verified correct** (`RL20_AQUAE_Tsuboyama_2023_1GYZ` nominal 59, eff 2.11, R²det 0.645; `CBPA2_HUMAN_Tsuboyama_2023_1O6X` nominal 72, eff 5.17, R²det 0.550) and unaffected by de-duplication | no change |
| F10 | Methods subsample cap (Methods 'Design encoding and dimensionality', L438-452, and L586 area) | Methods say 1,500 designs; `run_panel.py --max-n` defaults to **2,000** for the curated panel (ProteinGym really is 1,500). Already tracked as reconciliation item R-1. | state both caps explicitly, per stream |

## G. Places that are already correct — do not "fix" them

- L596 "Study membership was taken from the ProteinGym assay identifiers" — correct, and it is the
  sentence that documents the right rule.
- L428-435 (Methods, storage layouts) — the `design_matrix` / `mutation_list` description matches
  `cdl/encoding.py` exactly.
- L452-455 (Methods, compressibility definition) — "test-R²det = 1 − SS_res/SS_tot, computed on
  out-of-fold predictions pooled across folds" is exactly what `run_anchor` + `r2_det` do. The
  sentence that is missing is the one saying this is **why values can be negative**.
- Table 1's category thresholds in the legend (full ≥ 0.7 / partial 0.4–0.7 / none < 0.4) — correct;
  it is the table body that used the wrong words.
