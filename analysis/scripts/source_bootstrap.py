"""Exploratory whole-panel cluster bootstrap for Referee 2, point 5.

Sample 25 source DOIs with replacement. Keep every row of each sampled
source, with multiplicity. Within each replicate re-rank every column and
calculate each correlation separately by trajectory. Summarise the median
of those three estimates. The simulator counts as one source. Output is for
review, with no changes to the underlying revision.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata

root = Path(__file__).resolve().parents[1]
tables = root / 'si-tables'
work = root
s1 = pd.read_csv(next(tables.glob('TableS1_*.csv')))
s3 = pd.read_csv(next(tables.glob('TableS3_*.csv')))
doi = {**dict(zip(s1['Assay ID'], s1.DOI)), **dict(zip(s3['Legacy ID'],s3.DOI))}
width = pd.read_csv(work / 'wp5-confounds/encoded_width.csv')
mats = []
for t in ('t1','t2','t3'):
    rows = pd.read_csv(work / f'wp1-panel-reconciliation/population_after_{t}.csv')
    rows = rows[rows.id != 'smanski-nif'].set_index('id').sort_index()
    rows['width'] = width[width.traj == t].set_index('id').p_encoded
    if mats:
        assert rows.index.equals(ids)
    ids = rows.index
    mats.append(rows[['r2_law','eff_d','nom_d','N','width','r2_bb']].to_numpy(float))
mats = np.stack(mats)
assert mats.shape == (3,78,6) and np.isfinite(mats).all()
keys = np.array([doi[i] for i in ids])
groups = [np.flatnonzero(keys==key) for key in np.unique(keys)]
assert len(groups)==25 and sum(map(len,groups))==78

def estimates(indices):
    ranks = rankdata(mats[:,indices,:],axis=1)
    ranks -= ranks.mean(axis=1,keepdims=True)
    estimates = []
    for k in [0,1,4]:
        x = ranks[:,:,:2]
        if k:
            z = ranks[:,:,2:2+k]
            x = x - z @ (np.linalg.pinv(z) @ x)
        x = x / np.linalg.norm(x,axis=1,keepdims=True)
        estimates.append(np.median(np.sum(x[:,:,0]*x[:,:,1],axis=1)))
    return estimates

point = estimates(np.arange(78))
assert np.allclose(point,[-.735832,-.772299,-.625096],atol=.00001)
rng = np.random.default_rng(20261228)
draws = np.array([estimates(np.concatenate([groups[j] for j in sample]))
                  for sample in rng.integers(0,len(groups),size=(10000,len(groups)))])
assert np.isfinite(draws).all()
print('Columns: raw, adjusted for nominal d, adjusted for all four covariates')
print('Point',point)
print('95% percentile interval endpoints',np.percentile(draws,[2.5,97.5],axis=0))
print('Proportion >= 0', (draws>=0).mean(axis=0))

interval = np.percentile(draws,[2.5,97.5],axis=0)
pd.DataFrame(dict(controls=['none','nominal','all four'], rho=point,
                  lower=interval[0], upper=interval[1])).to_csv(
    work / 'wp5-confounds/source_bootstrap.csv',index=False)
