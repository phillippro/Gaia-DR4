import pandas as pd,numpy as np,glob
def combine(pattern):
 return pd.concat([pd.read_csv(f,dtype={'source_id':str,'transit_id':str},low_memory=False) for f in sorted(glob.glob(pattern)) if 'source_id' in open(f).readline()],ignore_index=True)
def score(x):
 y=x.g_flux.to_numpy();e=x.g_flux_error.to_numpy()
 a=np.broadcast_to(y,(len(y),len(y))).copy();np.fill_diagonal(a,np.nan)
 b=np.nanmedian(a,axis=1);sig=1.4826*np.nanmedian(abs(a-b[:,None]),axis=1)
 s=np.sqrt(np.maximum(0,sig**2-np.median(e)**2));err=1.253*np.maximum(sig,np.median(e))/np.sqrt(len(y)-1)
 x=x.copy();x['base']=b;x['excess']=s;x['depth']=1-y/b;x['z']=(b-y)/np.sqrt(e*e+err**2+s*s)
 for band in ['bp','rp']:
  v=x[band+'_flux'];x[band+'_depth']=1-v/v.median();x[band+'_z']=(v.median()-v)/x[band+'_flux_error']
 return x
if __name__=='__main__':
 f=combine('epoch*.csv').drop_duplicates(['source_id','transit_id'])
 print('data',len(f),f.source_id.nunique())
 r=f[np.isfinite(f.g_obs_time)&np.isfinite(f.g_flux)&(f.g_flux_error>0)&np.isfinite(f.g_flux_error)]
 s=pd.concat([score(x) for _,x in r.groupby('source_id') if len(x)>=20])
 t=pd.read_csv('targets.csv',dtype=str)
 s=s.merge(t[['source_id','WDJ_Name','SpT']]);s['hit']=(s.depth>=.05)&(s.z>=5)
 print('usable',len(s),s.groupby('source_id').size().describe(), 'mirror',sum((s.z<=-5)&(s.depth<=-.05)))
 k=s[s.hit].sort_values('z',ascending=False)
 print(len(k),k.source_id.nunique());print(k[['WDJ_Name','g_n_obs','depth','z','bp_depth','rp_depth','transit_proc_flags']].round(3).head(15).to_string(index=False))
 k.to_csv('events.csv',index=False);s.to_csv('scores.csv.gz',index=False)
