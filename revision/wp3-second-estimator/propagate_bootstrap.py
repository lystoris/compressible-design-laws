"""(c) Propagation check for R2 comment 2.3.

Each landscape's effective dimensionality carries design-resampling
uncertainty (bootstrap_raw_rf30.csv, B=30 draws each). Redraw one value per
landscape from its own bootstrap distribution, recompute the pooled
correlations, repeat. The resulting interval is the reported rho carrying
the estimator's own uncertainty -- which is what the referee asked for.

partial_spearman is copied verbatim from cdl.stats (rank all three,
OLS-residualise the first two on the third, Pearson the residuals).
"""
import numpy as np, pandas as pd
from scipy import stats

def partial_spearman(a, b, c):
    ra, rb, rc = [stats.rankdata(v) for v in (a, b, c)]
    Z = np.column_stack([np.ones_like(rc), rc])
    res = lambda u: u - Z @ np.linalg.lstsq(Z, u, rcond=None)[0]
    return float(np.corrcoef(res(ra), res(rb))[0, 1])

raw = pd.read_csv("bootstrap_raw_rf30.csv")
pan = pd.read_csv("per_landscape_estimators.csv")
ci  = pd.read_csv("bootstrap_ci_rf30.csv")

# Restrict to the audited panel by SET, not by count. The bootstrap ran over
# the pre-audit 79-landscape population; an earlier version of this script
# selected on isin(ci.id) and asserted len == 78, which passed while analysing
# the wrong 78 (smanski-nif in, one ProteinGym assay out).
pan = pan[pan.id != "smanski-nif"].copy()
audited = set(pan.id)
assert len(pan) == 78, len(pan)
missing = audited - set(ci.id)
assert not missing, "no bootstrap interval for: %s" % sorted(missing)
raw = raw[raw.id.isin(audited) & (raw.b >= 0)]
draws = {k: g.eff_d.values for k, g in raw.groupby("id")}
assert set(draws) == audited, "draw set != audited panel"
ids = pan.id.tolist()
y   = pan.r2_law.values
nom = pan.nom_d.values

rng = np.random.default_rng(20261217)
R = 2000
rho_p, par_p = np.empty(R), np.empty(R)
for r in range(R):
    x = np.array([rng.choice(draws[i]) for i in ids])
    rho_p[r] = stats.spearmanr(x, y).statistic
    par_p[r] = partial_spearman(x, y, nom)

pt_rho = stats.spearmanr(pan.eff_d_published.values, y).statistic
pt_par = partial_spearman(pan.eff_d_published.values, y, nom)

print("=" * 72)
print("(c) PROPAGATING d_eff UNCERTAINTY INTO THE POOLED CORRELATION")
print("    R = %d redraws, one bootstrap value per landscape per redraw" % R)
print("=" * 72)
for lab, pt, v in [("pooled rho(d_eff, R2)", pt_rho, rho_p),
                   ("partial rho | nominal d", pt_par, par_p)]:
    lo, hi = np.percentile(v, [2.5, 97.5])
    print(f"  {lab:26s} point {pt:+.3f}   propagated median {np.median(v):+.3f}"
          f"   95% [{lo:+.3f}, {hi:+.3f}]")
    print(f"  {'':26s} sign stable in {np.mean(v < 0):.1%} of redraws; "
          f"max (least negative) {v.max():+.3f}")
print()
print("  Every redraw keeps the gradient negative" if (rho_p < 0).all() and (par_p < 0).all()
      else "  WARNING: some redraws flip sign")
