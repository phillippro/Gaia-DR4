"""Recompute influence and audit counts from the supplied results."""
import pandas as pd
import numpy as np
from pathlib import Path
p=Path(__file__).resolve().parent
d=pd.read_csv(p/'star_diagnostic_mas.csv',dtype={'source_id':str,'region':str})
assert len(d)==6243 and d.source_id.is_unique and d.n.sum()==194894
tail=d['median']<-.4
flagged=d.flagged_pairs>0
assert tail.sum()==88 and (d['median']>.4).sum()==0
assert flagged.sum()==95 and d.flagged_pairs.sum()==1470
assert (d.loc[tail,'ruwe']>1.4).sum()==d.loc[tail,'ruwe'].notna().sum()==85
assert d.ruwe.isna().sum()==658
print(d.groupby(tail)[['ruwe','harmonic']].median())
print('Stars in both groups',sum(tail&flagged))
print('Pooled gain from high-RUWE stars', (d.gain*d.n)[d.ruwe>1.4].sum()/(d.gain*d.n).sum())
q=pd.read_csv(p/'regional_mae_uas.csv',dtype={'region':str})
q=q[q['sample']=='matched'].set_index('region')
delta=q.shift_refit-q.real
print('Largest field contribution',delta.idxmax(),delta.max()/delta.sum())
print('Matched regional gain excluding largest contributor',100*(1-q.real.drop(delta.idxmax()).mean()/q.shift_refit.drop(delta.idxmax()).mean()))
x=pd.read_csv(p/'comparison.csv')
a=x.query("sample=='matched' and base=='shift_refit'").iloc[0]
assert np.isclose(a.region_gain_pct,100*(1-q.real.mean()/q.shift_refit.mean()))
assert a.n_pairs==189180 and a.stars==6239 and a.improved_regions==9
print('Control checks passed')
