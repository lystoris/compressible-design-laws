"""Summarise the design-resampling bootstrap for R2 comment 2.3.

Question the referee asks: are the per-landscape effective-dimensionality
estimates stable enough to carry the population claim, or is the reported
gradient riding on noise in d_eff?

Three things are reported:
  (a) how wide each interval is, in absolute and relative terms;
  (b) whether the intervals are narrow relative to the between-landscape
      spread -- i.e. whether the panel ordering survives resampling;
  (c) a propagation check: redraw every landscape's d_eff from its own
      bootstrap distribution and recompute the pooled correlation, so the
      reported rho carries the estimator's own uncertainty.
"""
import numpy as np, pandas as pd
from scipy import stats

PANEL = pd.read_csv("per_landscape_estimators.csv")
AUDITED = set(PANEL.loc[PANEL.id != "smanski-nif", "id"])   # the 78 the paper reports

B = pd.read_csv("bootstrap_ci_rf30.csv")
RAW = pd.read_csv("bootstrap_raw_rf30.csv")
# The bootstrap was run over the pre-audit 79-landscape population, so it must
# be restricted here -- and by SET, not by count. An earlier version of this
# script asserted only len(...) == 78 and silently analysed the wrong 78:
# smanski-nif (dropped for a defective encoding) was in, and one ProteinGym
# assay was out, because the two errors cancelled in the row count.
missing = AUDITED - set(B.id)
assert not missing, "audited landscapes with no bootstrap interval: %s" % sorted(missing)
B = B[B.id.isin(AUDITED)].reset_index(drop=True)
RAW = RAW[RAW.id.isin(AUDITED)].reset_index(drop=True)
assert set(B.id) == AUDITED and len(B) == 78, (len(B), len(AUDITED))

print("=" * 72)
print("(a) INTERVAL WIDTH  (n = %d landscapes, B = 30 design resamples)" % len(B))
print("=" * 72)
for col, lab in [("ci_width", "absolute width"), ("ci_width_rel", "width / point est"),
                 ("boot_sd", "bootstrap SD"), ("boot_bias", "bias (boot_mean - point)")]:
    v = B[col]
    print(f"  {lab:26s} median {v.median():8.3f}   IQR [{v.quantile(.25):7.3f}, {v.quantile(.75):7.3f}]   max {v.max():8.3f}")

print()
print("  relative width distribution:")
for thr in (0.10, 0.15, 0.20, 0.30, 0.50):
    n = int((B.ci_width_rel <= thr).sum())
    print(f"    <= {thr:4.0%}: {n:3d}/{len(B)}  ({n/len(B):5.1%})")

print()
print("  bootstrap CI vs trajectory (seed) range, ratio ci_width/traj_range:")
r = B.ci_over_traj_range.replace([np.inf, -np.inf], np.nan).dropna()
print(f"    median {r.median():.2f}   IQR [{r.quantile(.25):.2f}, {r.quantile(.75):.2f}]   n={len(r)}")
print("    -> design resampling is the LARGER source of uncertainty where ratio > 1")
print(f"    ratio > 1 in {int((r>1).sum())}/{len(r)} landscapes")

print()
print("=" * 72)
print("(b) IS THE PANEL ORDERING PRESERVED?")
print("=" * 72)
sp = B.point
print(f"  between-landscape spread of d_eff: median {sp.median():.2f}, range {sp.min():.2f}-{sp.max():.2f}")
print(f"  IQR of the panel                 : [{sp.quantile(.25):.2f}, {sp.quantile(.75):.2f}]  (width {sp.quantile(.75)-sp.quantile(.25):.2f})")
print(f"  median CI width                  : {B.ci_width.median():.2f}")
print(f"  ratio (panel IQR / median CI)    : {(sp.quantile(.75)-sp.quantile(.25))/B.ci_width.median():.1f}x")

# pairwise: fraction of landscape pairs whose intervals do not overlap
lo, hi = B.ci_lo.values, B.ci_hi.values
n = len(B)
iu = np.triu_indices(n, 1)
disjoint = (hi[iu[0]] < lo[iu[1]]) | (hi[iu[1]] < lo[iu[0]])
print(f"  pairs with non-overlapping 95% CIs: {disjoint.sum()}/{len(disjoint)}  ({disjoint.mean():.1%})")
