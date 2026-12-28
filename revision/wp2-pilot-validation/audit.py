"""Replay all pilot assignments against the encoded designs in the data archive."""
from pathlib import Path
import numpy as np
import pandas as pd
import pilot_validation as pilot
here=Path(__file__).resolve().parent
raw=pd.read_csv(here/'pilot_raw.csv')
specs={s['landscape']:s for s in pilot.panel_landscapes()+pilot.pgym_landscapes()}
assert len(raw)==2060 and raw.landscape.nunique()==26
for name,sub in raw.groupby('landscape'):
    X,y,*_=pilot.load_landscape(specs[name])
    codes,idx=np.unique(X,axis=0,return_inverse=True)
    idx=idx.ravel()
    assert len(codes)==len(X)
    for row in sub.itertuples():
        assert row.N_avail==len(X)==row.n_pilot+row.n_holdout
        assert pilot.split_seed(name,row.cond,row.replicate)==row.split_seed
        perm=np.random.default_rng(row.split_seed).permutation(len(X))
        assert not set(idx[perm[:row.n_pilot]]) & set(idx[perm[row.n_pilot:]])
print('Verified all 2,060 disjoint pilot splits across 26 landscapes.')
for label,sub in raw[~raw.landscape.isin(['tryptophan','vanlent-pCA'])].groupby('cond'):
    r=[pilot.partial_spearman(g.eff_d_pilot,g.r2_holdout,g.nom_d_full) for _,g in sub.groupby('replicate')]
    print('Excluding both repeated datasets:',label,sub.landscape.nunique(),np.median(r))
