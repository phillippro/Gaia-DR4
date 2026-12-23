"""Separate validation arm. Run at HipDR4 root with python spectra/rvtest.py"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import joint as j,profiles,assess,wild
import os,glob,numpy as np,pandas as pd
from types import SimpleNamespace

def nightly():
 # Use the lossless round-trip of the published instrument-night series offline.
 raw=[Path("spectra")/(name+"_matches.csv") for name in ("hires","harps")]
 if not any(f.exists() for f in raw):
  return pd.read_csv("spectra/nightly.csv",float_precision="round_trip")
 if not all(f.is_file() for f in raw):
  raise FileNotFoundError("Provide both historical RV matches or use the shipped nightly series.")
 frames=[]
 for mode,code,split in [('hires',6,2453232.),('harps',8,2457168.)]:
  p=Path('spectra/'+mode+'_matches.csv')
  if not p.exists():continue
  x=pd.read_csv(p)
  x=x[(x.e_RV>0)&(x.e_RV<20)&x.BJD.notna()&x.RV.notna()].copy()
  x['ic']=code+(x.BJD>=split).astype(int)
  x['night']=np.floor(x.BJD-.25).astype(int)
  x['w']=1/x.e_RV**2;x['v']=x.w*x.RV;x['dt']=x.w*(x.BJD-2457936.875)
  a=x.groupby(['source_id','hip','night','ic']).agg(w=('w','sum'),v=('v','sum'),dt=('dt','sum')).reset_index()
  a['t']=a.dt/a.w/365.25;a['rv']=a.v/a.w/1000;a['err']=.001/np.sqrt(a.w);frames.append(a[['source_id','hip','ic','t','rv','err']])
 x=pd.concat(frames,ignore_index=True)
 x.to_csv('spectra/nightly.csv',index=False)
 return x

def fit(data):
 i,d,v,b=data
 prev=j.rad[i]
 u=j.stars[i];vs=(u['pmra']**2+u['pmdec']**2)*j.au/(j.R*u['parallax'])
 floor=.005
 def append(s):
  t,r,err,ic=v.T
  ext=np.c_[t,r+vs*t,np.hypot(s,err),ic,np.ones(len(v))]
  j.rad[i]=np.vstack((prev,ext))
 try:
  append(floor)
  a=j.solve(i,d,dense=True,initial=b,limits=True)
  a['high_n']=len(v);a['high_span']=np.ptp(v[:,0])
  x=next(assess.quality(pd.DataFrame([a])).itertuples())
  if x.joint or (x.in_band and x.Mdark<125 and x.chiR<10) or x.hip in [79619,3850]:
   a.update(assess.vary(x,d))
   pr=profiles.run((a,d,False))
   for k in ['gap_profile','alt_profile','improve']:a[k]=pr[k].iloc[0]
   if x.joint:
    a.update(wild.trial((a,d,False,pr)))
   append(.015)
   y=j.solve(i,d,initial=j.topars(x),limits=True)
   for k in ['P','K','Mdark','gap','e','inc','chiR']:a['test_'+k]=y[k]
  return a
 finally:j.rad[i]=prev
if __name__=='__main__':
 profiles.init();x=nightly();obs=j.read_al()
 z=pd.read_parquet('results/joint.parquet')
 groups=j.split(x,['t','rv','err','ic'])
 pairs=[]
 cache=Path('spectra/fit_high.parquet')
 old=pd.read_parquet(cache) if cache.exists() else pd.DataFrame(columns=['source_id'])
 done=set(old.source_id)

 for i,v in groups.items():
  if i not in done and i in obs and i in z.index and len(v)>=8 and np.ptp(v[:,0])>=3 and max(np.unique(v[:,3],return_counts=True)[1])>=5:
   pairs.append((i,obs[i],v,j.topars(z.loc[i])))
 print('eligible',len(pairs),len(groups),len(x),flush=True)
 with j.mp.get_context('fork').Pool(4) as pool:r=list(pool.imap_unordered(fit,pairs))
 if len(old):r.extend(old.to_dict('records'))
 out=pd.DataFrame(r).sort_values('source_id');out.to_parquet(cache,index=False)
 a=assess.quality(out).set_index('source_id').sort_index()
 cols='no_kepler unlisted no_prior_known clean_host clean veto strict known_planet hd gap_profile P Mdark'.split()
 a=a.join(z[cols].rename(columns={'gap_profile':'base_gap','strict':'base_strict','P':'base_P','Mdark':'base_M'}))
 a['extra_pass']=a.joint&a.stable.eq(True)&(a.gap_profile>=9)&(a.improve<=4)&(a.bP20>=.90)&(abs(a.zK)<3)&~a.veto&(abs(a.P/a.test_P-1)<.15)
 flags=pd.read_csv('knownbin/known.csv',index_col=0)
 a['extra_pass']&=~flags.loc[a.index,'sb9_two_K']&(abs(a.plx/z.loc[a.index,'plx_cmd']-1)<.10)
 a.to_csv('spectra/rvtest.csv')
 print(a[['joint','extra_pass','base_strict']].sum())
 print(a[(a.joint|a.hip.isin([3850,79619]))]['hip hd high_n P e inc eP K eK Kdark Mdark Mlow Mhigh chiR gap_profile bP20 stable extra_pass no_kepler unlisted'.split()].round(2).to_string(index=False))
