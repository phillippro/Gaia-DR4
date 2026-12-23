"""Offline calibration, window functions and blind ranking. Run after assemble.py."""
import numpy as np, pandas as pd
from pathlib import Path
from astropy.time import Time
from dr4_errors import renorm
def med(series,key):return series.groupby(key).transform('median')
def calibrate():
 t=pd.read_csv('src/visits.csv.gz',dtype={'source_id':str,'transit_id':str})
 assert not t.duplicated(['source_id','transit_id']).any()
 t['gaia_dr4']='Gaia DR4 '+t.source_id
 t['visit']='FoV '+t.transit_id
 k=t.gaia_dr4
 flags=np.array([np.fromstring(row,sep=',',dtype=int) for row in t.phot_ccd_proc_flags])
 assert flags.shape==(len(t),12)
 for f,b in [('af_prefilter',64),('af_outlier',128),('af_satellite',256),('af_saturation_corr',1)]:
  t[f]=((flags[:,1:10]&b)>0).sum(1)
 t['keep_g']=(t.g_n_obs>=5)&(t.af_prefilter<=2)&(t.af_satellite==0)&((t.transit_proc_flags.astype(int)&15).isin([0,4]))
 fields=['gaia_dr4','visit','provider','keep_g','g_n_obs','transit_proc_flags','transit_acq_flags','af_prefilter','af_outlier','af_satellite','af_saturation_corr']
 for b in ('g','bp','rp'):
  f=t[b+'_flux'];e=t[b+'_flux_error'];obs=t[b+'_obs_time'];ok=(obs>1000)&np.isfinite(obs)
  t.loc[ok,b+'_bjd_tdb']=Time(obs[ok].values+2455197.5,format='jd',scale='tcb').tdb.jd.round(9)
  good=ok&(e>0)&(f>0)&np.isfinite(f+e+t[b+'_mag'])
  if b=='g':t['keep_g'] &= good
  else:t['keep_'+b]=good&((flags[:,10 if b=='bp' else 11]&(8|32|64|256|8192))==0)
  mask=t['keep_'+b]
  base=med(f.where(mask),k).fillna(med(f.where(good),k))
  drop=1000*(1-f.where(good)/base)
  corr=1000*renorm(t[b+'_mag'],e,b)/base
  t[b+'_drop_ppt']=drop.round(6);t[b+'_err_ppt']=corr.round(6)
  mad=1.4826*med(drop.where(mask).abs(),k)
  t[b+'_sigma_ppt']=np.maximum(corr,mad).round(6)
  fields.extend([b+'_bjd_tdb',b+'_drop_ppt',b+'_err_ppt',b+'_sigma_ppt'])
  if b!='g':fields.append('keep_'+b)
 y=t[fields].sort_values(['gaia_dr4','g_bjd_tdb'])
 y.to_csv('data/gaia_fov.csv.gz',index=False)
 return y
def mono_window(delta,wh,pmin=30.,pmax=2000.):
 """Exact union in log-period for at least one nonzero-cycle FoV, conditional on box and T1."""
 d=np.abs(delta);h=wh/48
 if not len(d):return 0.
 n=np.arange(1,int((d.max()+h)/pmin)+1)
 lo=np.maximum((d[:,None]-h)/n,pmin);hi=np.minimum((d[:,None]+h)/n,pmax)
 j=lo<hi;lo,hi=lo[j],hi[j]
 if not len(lo):return 0.
 ix=lo.argsort();a,b=lo[ix],hi[ix]
 lower=np.maximum(a,np.r_[pmin,np.maximum.accumulate(b)[:-1]])
 return float(np.log(np.maximum(b/lower,1)).sum()/np.log(pmax/pmin))
def extra_k_windows(r,P,n,kw):
 k=r.host.split()[-1]
 if not kw or k not in kw:return np.nan
 x=kw[k]
 if len(x)==0:return np.nan
 t0=r.t1_bjd-2454833
 j=np.arange(int(np.floor((x[0]-t0)/P))-1,int(np.ceil((x[-1]-t0)/P))+2)
 c=t0+j[(j!=0)&(j!=n)]*P
 count=np.searchsorted(x,c+r.duration_h/48,side='right')-np.searchsorted(x,c-r.duration_h/48)
 return int((count>=0.60*r.duration_h/24/0.0204336).sum())
def duogrid(r,delta,kw=None):
 # Include short options with a flag, because published Pmin may use a different transit fit.
 out=[]
 for n in range(1,int(r.spacing_d/10)+1):
  P=r.spacing_d/n;cycle=np.rint(delta/P).astype(int)
  off=24*(delta-P*cycle);sel=(cycle!=0)&(cycle!=n)
  inside=(np.abs(off)<=r.duration_h/2)&sel
  out.append(dict(signal=r.signal,n=n,trial_d=round(P,9),below_M26_min=(r.host=='TIC 229055790' and P<26.7),kepler_extra_windows=extra_k_windows(r,P,n,kw) if r.mission=="Kepler" else np.nan,below_H24_min=bool(n>round(r.spacing_d/r.h24_pmin_d)) if pd.notna(r.h24_pmin_d) else False,
   min_offset_h=round(min(abs(off[sel])),4) if sel.any() else np.nan,FoV_in=int(inside.sum()),cycles_in=len(np.unique(cycle[inside]))))
 return out
def catalog(y):
 df=pd.read_csv('data/signals.csv')
 fn=Path('src/kep_windows/windows.npz');kw=dict(np.load(fn)) if fn.exists() else {}
 groups={sid:d for sid,d in y.groupby('gaia_dr4')};s=[];aliases=[]
 for r in df.itertuples():
  a=groups.get(r.gaia_dr4,y.iloc[:0]);g=a[a.keep_g];n=len(g)
  sig=g.g_sigma_ppt.median();ratio=r.depth_ppt/sig if n else np.nan
  dt=g.g_bjd_tdb.to_numpy()-r.t1_bjd
  q=dict(signal=r.signal,n_all=len(a),n_good=n,sigma_ppt=sig,depth_over_noise=ratio)
  if r.kind=='duo':
   trials=duogrid(r,dt,kw);aliases+=trials
   q['n_trial']=len(trials);q['n_covered']=sum(t['FoV_in']>0 for t in trials)
   l=[t for t in trials if not t['below_H24_min'] and not t['below_M26_min']]
   q['n_above_min']=len(l);q['n_covered_above_min']=sum(t['FoV_in']>0 for t in l)
   if r.mission=='Kepler' and kw and r.pool!='veto':
    l=[t for t in l if t['kepler_extra_windows']==0]
    q['n_gap_only']=len(l);q['n_covered_gap_only']=sum(t['FoV_in']>0 for t in l)
   window=sum(t['FoV_in']>0 for t in l)/len(l) if l else 0.
  else:window=mono_window(dt,r.duration_h)
  q['window_fraction']=window if n else np.nan
  q['score']=min(8,ratio)*window if n>=15 else np.nan
  s.append(q)
 df=df.merge(pd.DataFrame(s),on='signal')
 for col in ['n_trial','n_covered','n_above_min','n_covered_above_min','n_gap_only','n_covered_gap_only','h24_alias_n']:
  if col in df:df[col]=df[col].astype('Int64')
 for table,col in [('vari_planetary_transit','dr4_transit'),('vari_eclipsing_binary','dr4_eb'),('nss_two_body_orbit','dr4_orbit')]:
  file=Path('src')/(table+'.csv')
  if file.exists():
   keys=set('Gaia DR4 '+pd.read_csv(file,dtype={'source_id':str}).source_id)
   df[col]=df.gaia_dr4.isin(keys)
   if col!='dr4_orbit':
    ix=df[col]&(df.pool=='search')
    df.loc[ix,'pool']='review';df.loc[ix,'reason']=col+' catalog host'
 ix=(df.n_good<15)&(df.pool=='search');df.loc[ix,'pool']='review';df.loc[ix,'reason']='insufficient G visits'
 df['rank']=df.groupby(['pool','mission','kind']).score.rank(ascending=False,method='min').astype('Int64')
 df['start']=((df.pool=='search')&(df.n_good>=30)&(df.window_fraction>0)&(df.match_status=='matched')&(df.ruwe<1.4)&(~df.get('dr4_orbit',pd.Series(False,index=df.index)))&(df.depth_ppt<=18)&(df.depth_over_noise>=1.5)&(df.host_signals==1)&(df.duration_h<=24)&(~df['flags'].fillna('').str.contains('centroid|screened_out|binary|mismatch|AO_neighbor|stellar_size|flagged',case=False)))
 for name,dec in [('depth_over_noise',3),('sigma_ppt',5),('score',5),('window_fraction',6)]:df[name]=df[name].round(dec)
 df=df.sort_values(['pool','mission','kind','rank'])
 cols=['signal','mission','kind','pool','rank','start','host','gaia_dr4','t1_bjd','t2_bjd','spacing_d','duration_h','depth_ppt','n_good','sigma_ppt','depth_over_noise','window_fraction','n_covered_above_min','n_above_min','G_mag','ruwe','source']
 df=df[cols+[c for c in df if c not in cols]]
 df.loc[df.score.eq(0),'rank']=pd.NA
 df.to_csv('data/all.csv',index=False,encoding='utf-8-sig')
 main=df[df.pool=='search'].copy()
 main.to_csv('Gaia_Transit_Student_Catalog.csv',index=False,encoding='utf-8-sig')
 df[df.pool!='search'].to_csv('data/review_and_controls.csv',index=False,encoding='utf-8-sig')
 pd.DataFrame(aliases).to_csv('data/duo_windows.csv',index=False)
 Path('aip_ids.txt').write_text('\n'.join(df.gaia_dr4.dropna().str[9:].unique())+'\n')
 top=main[main.start].groupby(['mission','kind']).head(6)
 top.to_csv('data/first_pass.csv',index=False,encoding='utf-8-sig')
 print(pd.crosstab(df.pool,[df.mission,df.kind],margins=True));print('main hosts',main.host.nunique(),'visits',len(y),y.keep_g.sum(),y[y.keep_g].gaia_dr4.nunique(),'search visits',y[y.gaia_dr4.isin(main.gaia_dr4)].keep_g.sum())
 print('starts',main.groupby(['mission','kind']).start.sum())
 print(top[['signal','kind','n_good','depth_ppt','depth_over_noise','window_fraction','n_covered_above_min','n_above_min','flags']].to_string(index=False,max_colwidth=28))
 print(main.groupby(['mission','kind']).agg({'gaia_dr4':'nunique','depth_over_noise':'median','window_fraction':'median','n_good':'median'}))
if __name__=='__main__':catalog(calibrate())
