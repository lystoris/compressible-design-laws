"""Recompute pilot summaries from the 2060 archived split results."""
import time
import pandas as pd
import pilot_validation as pilot
from pathlib import Path
here=Path(__file__).resolve().parent
raw=pd.read_csv(here/'pilot_raw.csv')
assert not raw.duplicated(['landscape','cond','replicate']).any()
assert len(raw)==2060 and raw.landscape.nunique()==26
assert raw.groupby(['landscape','cond']).size().eq(20).all()
for name,n in [('tryptophan',291),('vanlent-pCA',397)]:
    assert set(raw.query('landscape == @name').N_avail)=={n}
pilot.write_summaries(raw,'',20,20,len(pd.read_csv(here/'excluded.csv')),time.time())
