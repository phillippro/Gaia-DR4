"""Rapid RV change check, using raw epoch measurements from each instrument."""
import pandas as pd,numpy as np
from pathlib import Path
p=Path(__file__).parent
res=[]
for name,epoch in [('hires',2453232.),('harps',2457168.)]:
 d=pd.read_csv(p/(name+'_matches.csv'))
 d=d[d.e_RV.lt(20)]
 for i,w in d.groupby('source_id'):
  t,y,e=w[['BJD','RV','e_RV']].to_numpy().T
  ii,jj=np.triu_indices(len(t),1)
  dt=np.abs(t[jj]-t[ii])
  pair=(dt>.01)&(dt<=10)&((t[ii]>=epoch)==(t[jj]>=epoch))
  if not pair.any():continue
  i1=ii[pair];i2=jj[pair];dv=abs(y[i1]-y[i2]);snr=dv/np.sqrt(e[i1]**2+e[i2]**2+2*5**2)
  k=np.argmax(snr);res.append(dict(source_id=int(i),hip=int(w.hip.iloc[0]),inst=name,short_dt=dt[pair][k],short_dv=dv[k],short_snr=snr[k],fast_flag=bool(snr[k]>6 and dv[k]>20)))
pd.DataFrame(res).to_csv(p/'fast.csv',index=False)
