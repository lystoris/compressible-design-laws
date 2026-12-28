import numpy as np, pandas as pd
from scipy import stats

d = pd.read_csv("taskB_per_landscape.csv")
# one row per (id, model): average over runs/libraries
g = d.groupby(["id", "model"]).agg(eff_d=("eff_d", "first"), nom_d=("nom_d", "first"),
                                   N=("N", "first"), r2=("r2", "mean"),
                                   overlap=("top100_overlap", "mean"),
                                   regret=("top1_regret", "mean")).reset_index()
w = g.pivot(index="id", columns="model")
meta = g.groupby("id").agg(eff_d=("eff_d", "first"), N=("N", "first")).reset_index()

sr = w["overlap"]["sr_published"]; lin = w["overlap"]["linear"]
sr_r2 = w["r2"]["sr_published"]; lin_r2 = w["r2"]["linear"]
sr_rg = w["regret"]["sr_published"]; lin_rg = w["regret"]["linear"]
eff = w["eff_d"]["sr_published"]
N = w["N"]["sr_published"]

m = pd.DataFrame(dict(eff_d=eff, N=N, d_overlap=sr - lin, d_r2=sr_r2 - lin_r2,
                      d_regret=lin_rg - sr_rg)).dropna()
# top-100 overlap saturates when N <= 100: exclude for the overlap test (stated in 6.3)
mo = m[m.N > 100]

print(f"panel {len(m)} landscapes; {len(mo)} with N > 100 (overlap informative)\n")
print("Does the symbolic law's performance RELATIVE to a linear baseline depend on effective d?")
print(f"{'contrast':<34}{'n':>5}{'rho vs eff_d':>14}{'p':>11}")
print("-" * 64)
for lab, col, sub in [("law − linear, held-out R²", "d_r2", m),
                      ("law − linear, top-100 overlap", "d_overlap", mo),
                      ("law − linear, top-1 regret (+ = law better)", "d_regret", m)]:
    r, p = stats.spearmanr(sub.eff_d, sub[col])
    print(f"{lab:<34}{len(sub):>5}{r:>14.3f}{p:>11.2e}")

print("\nWhere does the law win, by effective dimensionality?")
bins = [(0, 4), (4, 6), (6, 12), (12, 1e9)]
print(f"{'eff_d band':<14}{'n':>5}{'law beats linear on R²':>24}{'on overlap':>14}{'on regret':>12}")
print("-" * 70)
for lo, hi in bins:
    s = m[(m.eff_d >= lo) & (m.eff_d < hi)]
    so = mo[(mo.eff_d >= lo) & (mo.eff_d < hi)]
    lab = f"{lo}–{hi}" if hi < 1e9 else f"{lo}+"
    ov = f"{(so.d_overlap > 0).sum()}/{len(so)}" if len(so) else "–"
    print(f"{lab:<14}{len(s):>5}{f'{(s.d_r2>0).sum()}/{len(s)}':>24}{ov:>14}{f'{(s.d_regret>0).sum()}/{len(s)}':>12}")

print("\nSimulator (the favourable case) vs panel:")
sim = g[g.id.str.contains("simulator|vanlent", case=False, na=False)].id.unique()
print("  matching ids:", list(sim))
for sid in sim:
    row = m.loc[m.index == sid]
    if len(row):
        r = row.iloc[0]
        print(f"  {sid}: eff_d={r.eff_d:.2f}  law−linear R²={r.d_r2:+.3f}  overlap={r.d_overlap:+.1f}  regret adv={r.d_regret:+.3f}")

print("\nComposition of the two settings:")
print(f"  real panel eff_d: median {m.eff_d.median():.2f}, range {m.eff_d.min():.2f}–{m.eff_d.max():.2f}")
print(f"  landscapes with eff_d <= 4: {(m.eff_d <= 4).sum()} of {len(m)} ({100*(m.eff_d<=4).mean():.0f}%)")
