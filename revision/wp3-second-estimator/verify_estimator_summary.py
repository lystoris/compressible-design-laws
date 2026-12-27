import numpy as np, pandas as pd
from scipy import stats

def partial_spearman(a, b, c):
    """cdl.stats.partial_spearman, verbatim: Pearson on OLS rank-residuals."""
    ra, rb, rc = [stats.rankdata(v) for v in (a, b, c)]
    Z = np.column_stack([np.ones_like(rc), rc])
    res = lambda u: u - Z @ np.linalg.lstsq(Z, u, rcond=None)[0]
    return float(np.corrcoef(res(ra), res(rb))[0, 1])

def p_partial(r, n, k=1):
    """t-test on a partial correlation with k controls."""
    if abs(r) >= 1: return 0.0
    dof = n - 2 - k
    t = r * np.sqrt(dof / (1 - r**2))
    return float(2 * stats.t.sf(abs(t), dof))

d = pd.read_csv("per_landscape_estimators.csv")
d78 = d[d.id != "smanski-nif"].copy()
print(f"panel: {len(d78)} landscapes ({(d78.source=='ProteinGym').sum()} PG + {(d78.source=='curated').sum()} curated)\n")

ESTS = [("published RF", "eff_d_published"), ("RF recomputed", "eff_d_rf"),
        ("grouped permutation", "eff_d_perm"), ("variance partition", "eff_d_varpart"),
        ("Sobol", "eff_d_sobol")]

print(f"{'estimator':<22}{'pooled rho':>12}{'p':>11}{'partial|nom_d':>15}{'p':>11}{'agree w/ pub':>14}")
print("-" * 85)
rows = {}
for lab, col in ESTS:
    n = len(d78)
    rho, prho = stats.spearmanr(d78.r2_law, d78[col])
    pr = partial_spearman(d78.r2_law, d78[col], d78.nom_d)
    ppr = p_partial(pr, n, 1)
    agree = stats.spearmanr(d78[col], d78.eff_d_published)[0]
    rows[lab] = dict(rho=rho, p=prho, partial=pr, p_partial=ppr, agree=agree)
    print(f"{lab:<22}{rho:>12.3f}{prho:>11.2e}{pr:>15.3f}{ppr:>11.2e}{agree:>14.3f}")

print("\n--- Sobol surrogate quality ---")
s = d78.sobol_surrogate_r2_holdout
print(f"median held-out R2 = {s.median():.3f};  below 0.1: {(s<0.1).sum()}/{len(d78)};  <=0: {(s<=0).sum()}")
ok = d78[s >= 0.2]
print(f"restricted to surrogate R2>=0.2 (n={len(ok)}):")
for lab, col in [("Sobol", "eff_d_sobol"), ("RF (same subset)", "eff_d_published")]:
    r, p = stats.spearmanr(ok.r2_law, ok[col])
    print(f"  {lab:<20} rho={r:+.3f}  p={p:.4f}")

print("\n--- within-landscape RF vs permutation agreement ---")
q = d78.rho_rf_perm.describe()
print(f"median {d78.rho_rf_perm.median():+.3f}  IQR [{d78.rho_rf_perm.quantile(.25):+.3f}, {d78.rho_rf_perm.quantile(.75):+.3f}]")

print("\n--- bound check: does any estimate exceed nominal d? ---")
for lab, col in ESTS:
    bad = (d78[col] > d78.nom_d + 1e-9).sum()
    print(f"  {lab:<22} exceeds nominal d in {bad} of {len(d78)}")
