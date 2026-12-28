"""Check Figure 3D and 6B against archived individual results."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
root = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'src'))
from cdl.stats import eta2
grid=pd.read_csv(root/'results/plot-inputs/fig2_effdim_pooled.csv')
assert len(grid)==1620
ref=pd.read_csv(root/'results/plot-inputs/fig2_eta2.csv').set_index(['traj','family'])
assert len(ref)==9
for key,df in grid.groupby(['traj','family']):
    np.testing.assert_allclose([eta2(df.r2_law,df.d_eff),eta2(df.r2_law,df.d_nom)],ref.loc[key])
print('Figure 3D: all nine pairs reproduced')
sel=pd.read_csv(root/'analysis/archive/selection_regime.csv')
assert len(sel)==100 and sel.groupby('N').seed.nunique().eq(20).all()
np.testing.assert_allclose(sel.groupby('N')[['law_ov','bb_ov']].mean(),
                           [[16.20,6.55],[21.65,6.90],[29,11.15],[34.25,18.1],[34.85,26.15]])
print('Figure 6B: all five pairs reproduced')
