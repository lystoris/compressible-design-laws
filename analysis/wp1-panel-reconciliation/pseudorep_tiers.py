import json, numpy as np, pandas as pd
from scipy import stats

def partial_spearman(a,b,c):
    ra,rb,rc=[stats.rankdata(v) for v in (a,b,c)]
    Z=np.column_stack([np.ones_like(rc),rc])
    res=lambda u: u-Z@np.linalg.lstsq(Z,u,rcond=None)[0]
    return float(np.corrcoef(res(ra),res(rb))[0,1])

print(f"{'traj':<5}{'tier':<26}{'n':>5}{'rho':>9}{'p':>11}{'partial|nom_d':>15}")
print("-"*72)
rows={}
for t in ("t1","t2","t3"):
    d=pd.read_csv(f"population_after_{t}.csv")
    pg=d[d.source=="ProteinGym"].copy()
    pg["study"]=pg["id"].str.extract(r"_([A-Za-z0-9]+_\d{4})")[0]
    tsu=pg[pg.study.str.contains("Tsuboyama",na=False)]
    oth=pg[~pg.study.str.contains("Tsuboyama",na=False)]
    coll=pg.groupby("study").agg(r2_law=("r2_law","median"),eff_d=("eff_d","median"),
                                 nom_d=("nom_d","median")).reset_index()
    for lab,sub in [("pooled (all PG)",pg),("within Tsuboyama",tsu),
                    ("other studies",oth),("study-collapsed",coll)]:
        r,p=stats.spearmanr(sub.r2_law,sub.eff_d)
        pr=partial_spearman(sub.r2_law,sub.eff_d,sub.nom_d) if len(sub)>4 else float('nan')
        rows.setdefault(lab,[]).append((len(sub),r,p,pr))
        print(f"{t:<5}{lab:<26}{len(sub):>5}{r:>9.3f}{p:>11.2e}{pr:>15.3f}")
    print()

print("MEDIAN across trajectories (point estimate), with range:")
print(f"{'tier':<26}{'n':>5}{'rho (med)':>11}{'range':>22}{'worst p':>11}{'partial (med)':>15}")
print("-"*92)
for lab,v in rows.items():
    ns=[x[0] for x in v]; rs=[x[1] for x in v]; ps=[x[2] for x in v]; prs=[x[3] for x in v]
    print(f"{lab:<26}{ns[0]:>5}{np.median(rs):>11.3f}"
          f"{f'{min(rs):.3f} to {max(rs):.3f}':>22}{max(ps):>11.2e}{np.median(prs):>15.3f}")

print()
sb=json.load(open("study_bootstrap.json"))
print("study-level bootstrap (resampling study groups, 10,000 reps):")
for t in ("t1","t2","t3"):
    for k in ("before","after"):
        a=sb[t][k]
        print(f"  {t} {k:<7} n_groups={a['n_groups']:<3} rho={a['rho']:+.3f} "
              f"CI95=[{a['ci95'][0]:+.3f}, {a['ci95'][1]:+.3f}] P(rho>=0)={a['frac_boots_positive']:.4f}")
ci=json.load(open("final_panel_ci.json"))
print("\nlandscape-level bootstrap CIs (final 78 panel):")
for t in ("t1","t2","t3"):
    for k,v in ci[t].items():
        print(f"  {t} {k:<36} [{v[0]:+.3f}, {v[1]:+.3f}]")
