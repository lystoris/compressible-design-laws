# Provenance findings (WP-1 side-checks)

Items found while reconciling the pipeline. None was raised by a reviewer, but each is the kind of
thing Referee 3 would find on a second pass, so each is closed in this round.

## P-1. Figure 3B's rho base — **the legend is correct; the p-value needs confirming**

The project's internal notes (`manuscript-master.md`, provenance note 3) worried that the Figure 3B
legend was wrong: it says rho = 0.71 is "computed on the absolute test-R2det", while round-02
`analysis.py` defines its primary estimand on the clipped ratio Lambda:

```python
def primary_estimand(df, n_boot=5000):
    lam = df["Lambda"].to_numpy(float)
    sel = (1.0 - df["law_top1_regret"].to_numpy(float))
    obs = stats.spearmanr(lam, sel)
```

**But the published number does not come from that function.** `verify.py` computes

```python
rho_sel, _ = scipy_stats.spearmanr(sweep["r2_law"], 1 - sweep["law_top1_regret"])
```

and gets **0.7036**, matching the reported 0.71 within tolerance. So the point estimate really is on
the absolute test-R2det and **the legend is right**. Internal provenance note 3 can be closed.

**The residual risk is the p-value, not the correlation.** The legend attaches "audited cluster-robust
permutation p = 3.3 x 10^-4 over 45 (d,k,sigma) clusters" to a point estimate computed on `r2_law`,
but the cluster-robust bootstrap and permutation machinery lives in `primary_estimand`, which operates
on `Lambda`. If that p-value was produced by the Lambda-based path, it is being reported against a
different estimand from the one in the legend.

Also note the bracketed `[0.37, 0.75]` is the **range across three trajectories**, not a confidence
interval — the manuscript says so, but the legend's juxtaposition with a p-value invites misreading.
R2 5.7 asks for exact p-values and effect sizes reported consistently, so this is in scope.

**Action (hand to WP-5):** recompute the cluster-robust permutation p-value and bootstrap CI on the
`r2_law` estimand, report both, and state plainly in the legend which interval is a trajectory range
and which is a confidence interval.

## P-2. Table S2 legend describes the wrong trajectories

The Table S2 legend calls the curated-panel trajectories "sparse-OMP, enumerative, and
depth-complexity symbolic-regression engines with independent surrogates". They are **one audited
engine (`panel.py`) re-run under three random seeds (1/2/3)**; the three-engine description belongs to
the synthetic sweep, decoupling and simulator analyses. The main-text Methods already state both
regimes correctly.

Confirmed directly: `run_panel.py` maps `--traj t1/t2/t3` to `seed = {"t1": 1, "t2": 2, "t3": 3}`.

R2 5.8 asks the authors to "state whether the three trajectories for real data are merely random-seed
resamples ... and therefore not independent validation of the method" — so this legend must be fixed
in the same pass, and the answer to R2 5.8 can point at it.

## P-3. `mva-243` is referenced by the manifest but absent from the data

Every panel run logs:

```
[err] mva-243: No such file or directory: data/cleaned/mva-243.csv
```

The run continues and the panel is 13 datasets, matching Table 1, so **no published number is
affected**. But the error is emitted on every clean run, and a data reviewer following the
REPRODUCING instructions will see it and wonder what was dropped.

**Action:** either remove the `mva-243` row from `data/cleaned/manifest.csv` before the release, or
have the driver skip missing entries with an explicit "not included in this release" note. The
manuscript's MANIFEST lists MVA-243 as an optional dataset to add "if supplements arrive"; they did
not, so it should not be left half-wired.

## P-4. Reproduction confirmed

All three curated-panel trajectories were re-run from the deposited code on 2026-12-17 and reproduce
the published values:

| statistic | re-run (median [min, max]) | manuscript |
|---|---|---|
| curated partial rho, effective d given nominal d | −0.705 [−0.724, −0.622] | −0.70 [−0.72, −0.62] |
| curated partial rho, nominal d given effective d | +0.550 [+0.509, +0.601] | +0.55 [+0.51, +0.60] |
| beta-carotene R2det | 0.920 | 0.92 |
| simulator R2det | 0.670 [0.631, 0.693] | 0.67 [0.63, 0.69] |
| gb1 R2det | 0.030 [−0.114, +0.081] | 0.03 [−0.11, 0.08] |
| poelwijk R2det | 0.318 [0.243, 0.427] | 0.32 [0.24, 0.43] |

`verify.py` passes **17/17** against the deposited results. This is worth stating in the response to
Referee 3: the analysis reproduces exactly: what was missing was a usable entry path and a pinned
environment, not correctness.
