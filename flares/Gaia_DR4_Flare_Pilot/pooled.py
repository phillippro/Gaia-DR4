import numpy as np,pandas as pd
from scipy.stats import false_discovery_control
def concat(k):return pd.concat([pd.read_csv(i+k+'.csv',dtype={'source_id':str,'tid':str}) for i in ['','extension/']],ignore_index=True)
d=concat('strict');ev=concat('strict_ranked');ev['pooled_BH']=false_discovery_control(ev.p5)
print(len(ev),d.source_id.nunique(),d.quiet.sum(),ev.n.sum(),ev.Z5.abs().median(),ev.Z5.abs().gt(3).sum(),ev.pooled_BH.min(),d[d.quiet].Z5.abs().gt(3).sum())
raw=concat('transits');print(len(raw),raw.n.sum(),raw.flare.sum(),raw.quiet.sum(),raw.source_id.nunique())
f=pd.read_csv('flare_nss.csv',dtype={'source_id':str});print(f[f.source_id.isin(raw.source_id)].num_flares.sum())
rng=np.random.default_rng(17)
for mode in [0,1]:
 dif=[]; sims=[]
 for s,g in ev.groupby('source_id'):
  c=d[(d.source_id==s)&d.quiet]
  sets=[];ys=[]
  for row in g.itertuples():
   m=c[(c.gate==row.gate)&(abs((c.theta-row.theta+90)%180-90)<30)] if mode else c
   if len(m)<5:continue
   y=abs(m.Z5.values);ys.append(abs(row.Z5)-np.median(y));sets.append(rng.choice(y,20000)-np.median(y))
  if sets:dif.append(np.mean(ys));sims.append(np.mean(sets,0))
 print(mode,len(dif),np.mean(dif),np.mean(np.mean(sims,0)>=np.mean(dif)),sum(ev.nm>=5))
ev.sort_values('p5').to_csv('pooled_events.csv',index=False)
