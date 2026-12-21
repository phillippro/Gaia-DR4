from scan import *
from fetchwd import batch
import sys,os
def arr(s):
 return np.array([float(z) if z.strip() not in ('','null','None','NaN') else np.nan for z in s.strip('()').split(',')])
if __name__=='__main__':
 k=pd.read_csv('events.csv',dtype={'source_id':str,'transit_id':str})
 if 'download' in sys.argv:
  for s in k.source_id.unique():
   if not os.path.exists('ccd'+s+'.csv'):
    from fetchwd import fetch
    fetch(('ccd'+s+'.csv',[s],True))
 rows=[]
 for _,r in k.iterrows():
  path='ccd'+r.source_id+'.csv'
  if not os.path.exists(path):continue
  d=pd.read_csv(path,dtype={'source_id':str,'transit_id':str})
  a=d[d.transit_id==r.transit_id]
  if a.empty:continue
  x=a.iloc[0];f=arr(x.af_flux);e=arr(x.af_flux_error)
  flags=arr(x.phot_ccd_proc_flags)[1:10]
  ok=np.isfinite(f)&(e>0)
  loss=1-f[ok]/r.base;z=(r.base-f[ok])/e[ok]
  rows.append([r.source_id,r.transit_id,len(loss),np.sum(z>=3),np.nanmedian(loss),np.nanmin(loss),np.nanmax(loss),np.sum(flags[ok]==0),1-x.sm_flux/r.base])
 o=pd.DataFrame(rows,columns=['source_id','transit_id','af_n','af3','medloss','minloss','maxloss','clean','smloss'])
 w=k.merge(o,how='left').merge(pd.read_csv('gaia.csv',dtype=str),how='left')
 w.to_csv('vetted.csv',index=False)
 print(w[['WDJ_Name','depth','z','bp_depth','rp_depth','af_n','af3','medloss','minloss','maxloss','clean','smloss','ruwe','ipd_frac_multi_peak']].round(3).to_string(index=False)[:2500])
