"""Extract and recheck DR17 APOGEE and LAMOST DR12 v2 epochs."""
from pathlib import Path
from fetch import targets
import numpy as np,pandas as pd
JREF=2451545.+17.5*365.25
def save_raw(p):
 for file,orig in (('raw_apogee.parquet','apogee/visits.parquet'),('raw_lamost.parquet','lamost/lamost_rv.parquet')):
  if Path(file).is_file():continue
  v=pd.read_parquet('../prevcode/'+orig)
  v=v[v.source_id.isin(p.source_id)]
  v.to_parquet(file,index=False,compression='zstd')
def ground(p):
 save_raw(p)
 r=pd.read_parquet('raw_lamost.parquet')
 r=r[r.rv_error.notna()&(r.rv_error>0)&np.isfinite(r.rv)]
 l=pd.read_csv('lamost_LRS_qc.csv').set_index('obsid')
 l['snr']=l[['snrg','snri']].max(axis=1)
 m=pd.read_csv('lamost_MRS_qc.csv')
 m['lmjm']=m.lmjm.fillna(-1)
 m['snr']=m.groupby(['obsid','lmjm']).snr.transform('max')
 m=m.drop_duplicates(['obsid','lmjm'])
 m.loc[(m.rv_b1_err<=0)|(m.rv_r1_err<=0),['rv_b1','rv_r1']]=np.nan
 m['z_br']=abs(m.rv_b1-m.rv_r1)/np.hypot(m.rv_b1_err,m.rv_r1_err)
 m['qa_time']=np.where(m.coadd.eq(1),-1,m.lmjm).astype('int64')
 m=m.set_index(['obsid','qa_time'])
 res=[]
 for x in r.itertuples():
  if x.inst=='LRS':
   z=l.loc[x.obsid]
   snr=z.snr;zbr=np.nan;ok=z['class']=='STAR'
   assert abs(z.z*299792.458-x.rv)<0.01
  else:
   z=m.loc[(x.obsid,-1 if x.origin=='MRS_coadd' else int(round(x.mjd*1440+480)))]
   snr=z.snr;zbr=z.z_br;ok=(z.bad_b==0)&(z.bad_r==0)&(z.rv_br_flag==0)
   assert abs(z.rv_br1-x.rv)<0.01
  res.append((snr,zbr,int(z.fibermask),snr>=10 and not zbr>5 and ok))
 r[['snr','band_z','fiberflag','robust']]=np.array(res)
 r.robust=r.robust.astype(bool)
 r['lam_obsid']=r.obsid.astype('int64')
 r['t']=(r.mjd+np.where(r.origin.eq('MRS_General'),10./1440.,.75)-(JREF-2400000.5))/365.25
 r['rv']=r.rv.astype(float)
 r['formal']=r.rv_error.astype(float)
 r['err']=np.hypot(r.formal,np.where(r.inst.eq('MRS'),.5,3.))
 assert not r.duplicated(['source_id','inst','day']).any()
 assert p.lam_err_n.fillna(0).eq(p.source_id.map(r.groupby('source_id').day.nunique()).fillna(0)).all()
 a=pd.read_parquet('raw_apogee.parquet')
 a=a[a.source_id.isin(p.loc[p.ap_ambiguous.eq(False),'source_id'])&a.best_night].copy()
 a['t']=(a.jd-JREF)/365.25
 a['rv']=a.vhelio
 a['formal']=a.vrelerr
 a['err']=np.hypot(a.vrelerr,.1)
 a['inst']=a.telescope.map({'apo25m':'APN','lco25m':'APS','apo1m':'AP1'})
 a['robust']=~(a.suspect_rv|a.suspect_sb2)
 a['ap_starflag']=a.starflag
 a['origin']='APOGEE'
 assert not a.inst.isna().any()
 assert not a.duplicated(['source_id','mjd']).any()
 assert p.ap_n.where(p.ap_ambiguous.eq(False)).fillna(0).eq(p.source_id.map(a.groupby('source_id').size()).fillna(0)).all()
 print('source-level summary')
 for name,df in (('A',a),('L',r)):
  print(name,len(df),df.source_id.nunique(),df.robust.sum(),df[df.robust].source_id.nunique())
 print('MRS disagreement',r.band_z.gt(5).sum(),'low SNR',r.snr.lt(10).sum(),'ap_bad',a.suspect_rv.sum(),'sb2',a.suspect_sb2.sum())
 cols=['source_id','t','rv','err','inst','robust','formal','snr','origin']
 both=pd.concat([a[cols+['ap_starflag']],r[cols+['lam_obsid','fiberflag','band_z']]],ignore_index=True)
 for name in ('lam_obsid','ap_starflag','fiberflag'):both[name]=both[name].astype('Int64')
 both=both.sort_values(['source_id','t']).reset_index(drop=True)
 print(both.groupby(['inst','robust']).agg(n=('source_id','size'),sources=('source_id','nunique'),med_err=('err','median')).to_string())
 both.to_parquet('ground.parquet',index=False,compression='zstd')
 return both
if __name__=='__main__':ground(targets())
