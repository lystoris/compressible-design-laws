# Reproducing the results

This note answers Referee 3's two major comments: which code produced the submitted
numbers, and what the verification gate does and does not establish. It is written to
be read before running anything.

---

## 0. The code behind this submission

| | |
|---|---|
| Repository | `https://github.com/lystoris/compressible-design-laws` |
| Release | `v1.1.0` — the revised submission |
| Commit | whichever commit `v1.1.0` tags; resolve it with `git rev-parse v1.1.0^{commit}` |
| Code DOI | minted from the GitHub release; cited in the Data Availability Statement |
| Data DOI | `10.5281/zenodo.21238983` |
| ProteinGym source | `10.5281/zenodo.15293562` |
| Previous release | `v1.0.0` (commit `d1611bf`) — the original submission |

`v1.0.0` accompanied the original submission; `v1.1.0` accompanies this revision and adds
the `revision/` subtree, the pinned environment, the second verification gate and the
claim-to-artefact map described below.

## 1. A clean run, from an empty directory

```bash
git clone https://github.com/lystoris/compressible-design-laws
cd compressible-design-laws
git checkout v1.1.0

python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements-lock.txt     # pinned; see that file for versions

make verify      # 57 headline-number checks; exits non-zero on any mismatch
```

**No install step is needed.** `verify.py`, `verify_revision.py` and every script under
`revision/` put `src/` on the path themselves and resolve every other path from their own
location. An earlier version of this repository did not: a fresh checkout failed with

```
ModuleNotFoundError: No module named 'cdl'
```

which is almost certainly part of why Referee 3 found the code base hard to test. Seven
entry points carried that defect, and the test suite carried it too, so `make test` also
failed from a bare checkout. All eight are fixed: the seven scripts each resolve `src/`
themselves, and `tests/conftest.py` does the same for the suite, which pytest collects on
its own. `pip install -e .` still works and is still the tidier choice for development; it
is no longer a prerequisite for checking the paper.

Regenerating results from raw data needs the data and a good deal more time:

```bash
make data        # ~624 MB from Zenodo 10.5281/zenodo.21238983 into data/
make reproduce   # results/ -> figure data -> figures -> tables
```

Environment of record: CPython 3.9.6, numpy 1.26.4, scipy 1.13.1, pandas 2.3.3,
scikit-learn 1.6.1; R 4.2.2 with ggplot2 4.0.2, patchwork 1.3.2, scales 1.4.0, dplyr
1.1.4. **Figures need R; the headline numbers do not** — every quantitative claim in the
paper is checkable in pure Python.

### Runtimes (measured, Apple silicon)

| Step | Time |
|---|---|
| `verify.py`, `verify_revision.py` | seconds; they read artefacts and compute nothing heavy |
| `revision/scripts/build_si_tables.py` | seconds |
| `run_panel.py --traj tN` (curated datasets) | 1–2 min per trajectory |
| `run_proteingym.py --traj tN` (DMS assays) | 20–40 min per trajectory, unloaded |
| `revision/wp2-pilot-validation/pilot_validation.py` | 4.4 h measured (15,883.5 s) — 2,060 independent searches; see `stats.json` `_meta` |

## 2. Two panels, two gates — *Referee 3, comment 2*

This is the distinction Referee 3 asked us to make explicit, and the revision has made it
sharper rather than softer.

**The revised paper does not analyse the panel the original submission analysed.** The
original analysed 82 landscapes: 13 curated datasets and 69 ProteinGym assays. The
revision analyses **78** — 12 curated and 66 ProteinGym — after the de-duplication in
`revision/wp1-panel-reconciliation/` and the exclusions in
`revision/wp2-pilot-validation/`. Several headline numbers moved with the panel. The
curated-panel partial correlation is −0.670 in the revised paper where the original
reported −0.705; the ProteinGym partial correlation is −0.882 where the original reported
−0.800.

A single gate cannot check both, so there are two:

| target | panel | reads | checks |
|---|---|---|---|
| `make verify-revision` | the revised manuscript, 78 landscapes | `revision/` | 40 |
| `make verify-original` | the original submission, 82 landscapes | `results/` | 17 |

`make verify` runs both. The original gate is kept rather than deleted because the
original submission is part of the record, and because a reader comparing the two
versions should be able to confirm that each reproduces its own numbers.

### What a gate establishes, and what it does not

Both gates **check**; neither **regenerates**. They assert that every headline number the
paper prints is recomputable from the deposited artefacts, to a stated tolerance, and
exit non-zero otherwise. Running a gate on a stale `results/` tells you only that the
stale files are self-consistent with the paper.

`make reproduce` is what regenerates, from `data/`. The slow tests in `tests/` are where
the search engines are actually re-run and compared against audited golden outputs.

A gate is not a rubber stamp: perturbing any printed value in either script makes it fail
and exit 1. That is the property worth having — a drift between what the paper says and
what the data holds surfaces here rather than in review.

### The 17 original-submission checks

| # | Claim checked | Source artefact |
|---|---|---|
| 1–4 | Sweep median R²det at d = 3, 9, 20, 67 | `results/sweep_grid.csv` |
| 5 | Sweep compressibility ↔ selection Spearman | `results/sweep_grid.csv` |
| 6–7 | Curated partial ρ (effective d, nominal d) | `results/summary_t3.json` |
| 8–9 | ProteinGym partial ρ (effective d, nominal d) | `results/proteingym_summary_t3.json` |
| 10–11 | η² and partial ρ for the decoupling | audited golden fixture, not regenerated |
| 12–13 | Decoupling reconstruction and dominance (η²_deff > 50·η²_dnom) | `results/effdim_grid_t1.csv` |
| 14 | β-carotene R²det | `results/panel_t3.csv` |
| 15 | Full-compressor count across the 82-landscape panel | `results/panel_t3.csv` + ProteinGym |
| 16 | Simulator R²det | `results/panel_t3.csv` |
| 17 | Selection payoff, law against black box | `results/sim_Ncurve.csv` |

Two of its targets are deliberately weaker than the paper's headline figures, and the
script says so where it sets them. The reconstructed decoupling grid's η²_deff (0.647) is
checked as a dominance claim rather than against the paper's 0.73, because the grid is a
reconstruction; only the confound-controlled partial correlation (−0.843, against the
paper's −0.84) is an exact target. The Figure 6B selection payoff is checked as a pooled
median rather than per cell, because the per-cell seeds behind the original run are lost.

### The 40 revised-manuscript checks

Grouped by what they cover: the population relationship and its partial-correlation
ladders (9); the design-resampling bootstrap (4); the change of estimator (1); the
nine-estimand confirmatory register and its Holm–Bonferroni correction (3); the
prospective pilot (11); figure panels and their annotated values (7); the search
sensitivity grid (2); and panel composition (3). `verify_revision.py` names each one and
the artefact it reads.

## 3. Per-trajectory results are deposited

The revised paper reports medians across three analysis trajectories — random-seed
resamples of one engine, not independent methods. The original deposit carried only the
trajectory each headline number was drawn from, so those medians and ranges could not be
recomputed. All three are now in `results/` for both real-data streams: `panel_t1/t2/t3`,
`proteingym_t1/t2/t3`, and their summaries.

This also makes four figure panels reproducible that previously could not be. With only
one trajectory present, `scripts/build_figure_data.py` preserves the committed canonical
copies of the multi-trajectory panels rather than rebuilding them. With all three present
it rebuilds `fig3_population.csv`, `fig3_partials.csv`, `fig3_pseudorep.csv` and
`fig5_enzyme_sens.csv` — and the rebuilt files are byte-identical to the committed ones,
which confirms the deposited trajectories are the ones that produced the published
figures.

**The synthetic decoupling grid is deliberately not extended the same way.** Only
`effdim_grid_t1.csv` is deposited, which is what `verify.py` checks and what
`build_figure_data.py` needs to keep Figure 3's canonical data preserved. A later re-run
of that analysis exists, but it labels one model family `additive` where the published
figure data says `additive_linear` and its η² values differ materially, so it is not the
artefact behind the published Figure 3 and depositing it would overwrite that figure's
data with numbers the paper does not report. `verify.py` already records the related
limitation: the reconstructed grid's η²_deff (0.647) is checked as a dominance claim
rather than against the paper's 0.73, and only the confound-controlled partial correlation
(−0.843 against the paper's −0.84) is an exact target.

## 4. Claim → artefact map

`revision/claim-artefact-map.csv` gives, for every number and panel in the revised paper:
the manuscript location, the published value, the artefact file, the script that produced
it, and **which of the three search engines was used where**. 73 rows: 40 numeric claims,
17 displayed panels and tables, 16 supplementary tables.

The three engines, since the paper's claims do not all come from one search:

| engine | what it is | used for |
|---|---|---|
| `greedy` | `cdl.compressibility.run_anchor` — greedy forward selection over the term library, node budget L = 10, 5-fold held-out R²det | every real landscape; the default throughout |
| `depth` | `cdl.depth_sr` — an expression-**depth** budget rather than a node budget | the phase sweep only (Figure 3, Figure S1) |
| `grid` | `run_anchor` with the gate bypassed, each cell's library being known | the synthetic decoupling grid only |

The map is generated, not hand-maintained: `revision/build_claim_map.py` builds it from
`verify_revision.py`'s own check list, refuses to run while any check fails, and fails if
a check has no documented location, script and engine. The map and the gate therefore
cannot drift apart.

## 5. The 1,500 and 2,000 subsample caps — *Referee 3, comment 2b*

**Both numbers are correct, because the two pipelines use different caps. The defect was
that the Methods documented only one of them.**

Referee 3's comment is precise: it names the Zenodo record's 1,500-design cap *for
ProteinGym*, and the referee is right. The two drivers declare different defaults:

```python
# scripts/run_panel.py       (curated datasets)
ap.add_argument("--max-n", type=int, default=2000)

# scripts/run_proteingym.py  (DMS assays)
ap.add_argument("--max-n", type=int, default=1500)
```

Confirmed from the published result files, not just from the defaults:

| pipeline | result file | max N observed | datasets at the cap |
|---|---|---|---|
| curated panel | `results/panel_t3.csv` | **2,000** | 5 of 13 |
| ProteinGym | `results/proteingym_t3.csv` | **1,500** | **52 of 69** |

So the manuscript's 2,000 is right for the curated panel, the Zenodo record's 1,500 is
right for ProteinGym, neither is stale, and no re-analysis is required. The cap binds for
52 of 69 ProteinGym assays, so it is not a formality: the revised Methods state both
explicitly. No Zenodo re-deposit and no metadata correction are needed on this point.

## 6. What was re-run for this revision

Stated precisely, so that nothing in the response letter overstates what was verified.

| artefact | status | evidence |
|---|---|---|
| `verify.py`, 17 original checks | **re-run, 17/17 pass** | from a bare checkout, no install |
| `verify_revision.py`, 40 revised checks | **re-run, 40/40 pass** | from a bare checkout, no install |
| `revision/scripts/build_si_tables.py` | **re-run; 15 of 16 tables byte-identical** | Table S10's p-values differ past the 14th digit; see below |
| curated panel, trajectories t1, t2, t3 | **re-run, reproduces** | `results/panel_t1.csv`, `_t2`, `_t3`; t3 hits the gate's targets exactly |
| ProteinGym, trajectory t1 | **re-run, reproduces** | `results/proteingym_summary_t1.json`: partial ρ −0.8192 / +0.3319 |
| ProteinGym, trajectory t2 | **re-run, reproduces** | `results/proteingym_summary_t2.json`: partial ρ −0.8208 / +0.3446 |
| ProteinGym, trajectory t3 | **archived original, not re-run** | re-run begun and deliberately stopped at assay 28 of 69 |

The published ProteinGym values are partial ρ(eff d \| nom d) = −0.82 [−0.82, −0.80] and
partial ρ(nom d \| eff d) = +0.33 [+0.30, +0.34]. The re-run t1 and t2 both fall inside
those ranges.

**On the stopped t3 re-run.** It was stopped after 28 of 69 assays because the machine was
heavily oversubscribed and each assay had slowed from about 40 s to about 260 s, starving
analyses running alongside it. Reproduction is established by t1 and t2 and by the gates;
t3's archived output is retained unchanged and is the value used downstream. Anyone can
regenerate it with `python3 scripts/run_proteingym.py --traj t3` — roughly 45 minutes on
an unloaded 10-core machine.

**On floating-point reproducibility.** Partial correlations residualise by least squares,
whose last bits depend on BLAS operation order and therefore on thread count. Table S10's
p-values move in digits beyond the fourteenth between runs. Every correlation, and every
p-value at the precision the paper reports, is stable. The committed tables are the ones
the Supplementary Information prints.

## 7. Known limits of this deposit

- `revision/wp5-confounds/task_d_fig3b_provenance.py` needs the pre-submission sweep run
  directories, which are working logs and are not deposited. Its outputs are. Point
  `CDL_RESEARCH_LOOP` at a copy to re-run it.
- The pilot and the search grid ran in shards; the aggregated outputs are deposited, the
  per-shard intermediates are not.
- No assertion compares a rendered figure against a reference image. The guarantee is
  that every figure reads from artefacts the gates check, which is what §4's map makes
  auditable.

## 8. Release record — author actions

1. Push `main` and cut `v1.1.0` on its tip. The tag, not a SHA written into this
   file, is the pin: a SHA cannot name the commit that contains it.
2. Publish the release to Zenodo through the GitHub integration.
3. Record the version DOI and the concept, all-versions DOI.
4. Put both in the Data Availability Statement. The editor requires DOIs for the most
   recent and the archived versions, and the statement in the manuscript must match the
   separate statement file exactly.
5. Update the repository's GitHub "About" text, which still carries the original title.
