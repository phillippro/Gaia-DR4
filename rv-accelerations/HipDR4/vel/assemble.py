"""Create a unified per-epoch RV archive. A partial file is explicitly marked."""
from fetch import targets
from ground import ground,JREF
from pathlib import Path
import os,sys,numpy as np,pandas as pd
def run(partial=False):
 p=targets()
 base=Path('gaia')
 complete=[i for i in range(13) if (base/f'rvs{i:02d}.json').is_file()]
 assert partial or len(complete)==13
 d=pd.concat([pd.read_parquet(base/f'rvs{i:02d}.parquet') for i in complete],ignore_index=True)
 ids=np.concatenate([p.source_id.iloc[i*800:i*800+800].values for i in complete])
 psel=p[p.source_id.isin(ids)].set_index('source_id')
 assert d.source_id.isin(psel.index).all() and not d.duplicated(['source_id','transit_id']).any()
 v=d[d.rv_validity_flag & np.isfinite(d.obs_time_rv)&np.isfinite(d.radial_velocity)&np.isfinite(d.radial_velocity_error)&(d.radial_velocity_error>0)].copy()
 v['inst']='G';v['origin']='GaiaDR4'
 v['robust']=~v.outlier_status.isin([1,4,5,6,9,11,13,15])
 v['t']=(v.obs_time_rv-(JREF-2455197.5))/365.25
 v['rv']=v.radial_velocity.astype(float)
 v['formal']=v.radial_velocity_error.astype(float)
 v['err']=np.hypot(v.formal,.15)
 v['transit_id']=v.transit_id.astype('Int64')
 v['outlier_status']=v.outlier_status.astype('Int8')
 v['rv_assumed_sb2']=v.rv_assumed_sb2.astype('boolean')
 v['emission_lines']=v.emission_lines.astype('boolean')
 stats=v.groupby('source_id').agg(n=('rv','size'),meanerr=('formal','mean'),first=('obs_time_rv','min'),last=('obs_time_rv','max'))
 z=psel.join(stats)
 print('blocks done',complete,flush=True)
 print('n wrong',((z.n.fillna(0)!=z.n_gaia)).sum(),'errdiff',(z.meanerr-z.gaia_mean_sigma_kms).abs().max(),'timediff',(z['first']-z.gaia_tmin).abs().max(),(z['last']-z.gaia_tmax).abs().max())
 assert z.n.fillna(0).eq(z.n_gaia).all()
 assert np.allclose(z.meanerr,z.gaia_mean_sigma_kms,equal_nan=True,rtol=5e-6)
 assert np.allclose(z['first'],z.gaia_tmin,equal_nan=True,rtol=0,atol=1.e-6) and np.allclose(z['last'],z.gaia_tmax,equal_nan=True,rtol=0,atol=1.e-6)
 g=pd.read_parquet('ground.parquet') if Path('ground.parquet').is_file() else ground(p)
 g=g[g.source_id.isin(ids)]
 cols=['source_id','t','rv','err','inst','robust','formal','origin']
 h=pd.concat([v[cols+['transit_id','outlier_status','rv_assumed_sb2','emission_lines']],g],ignore_index=True)
 assert h[cols].notna().all().all() and np.isfinite(h[['t','rv','err','formal']]).all().all() and h.err.gt(0).all()
 assert h.source_id.nunique()==len(psel)
 h=h.sort_values(['source_id','t','inst']).reset_index(drop=True)
 print('Rows and sources',len(h),h.source_id.nunique())
 print('Gaia raw',len(d),d.source_id.nunique(),'valid',len(v),v.source_id.nunique())
 print(h.groupby(['inst','robust']).agg(n=('source_id','size'),sources=('source_id','nunique'),med_err=('err','median')).to_string())
 print('Gaia outliers',v.outlier_status.value_counts(dropna=False).to_dict())
 for typ,r in [('nominal',h),('robust',h[h.robust])]:
  c=r.groupby('source_id').agg(n=('rv','size'),nzero=('inst','nunique'),t0=('t','min'),t1=('t','max'))
  print(typ,'N',len(r),'sources',len(c),'constraints>0',sum(c.n>c.nzero),'≥10 epochs',sum(c.n>=10),'≥10 and 3yr',sum((c.n>=10)&(c.t1-c.t0>=3)))
  print(typ,'Gaia',len(r[r.inst=='G']),r[r.inst=='G'].source_id.nunique(),'ground',len(r[r.inst!='G']),r[r.inst!='G'].source_id.nunique())
  by=r.groupby(['source_id','inst']).rv.count().unstack(fill_value=0)
  c=c.join(by)
  c['n_dof']=c.n-c.nzero
  psel=psel.join(c.add_prefix(typ+'_'))
 if not partial:
  psel.filter(regex='^hip$|^n_gaia$|^nominal_|^robust_').to_csv('coverage.csv')
 name='rv_partial' if partial else 'rv'
 h.to_parquet(name+'.tmp',compression='zstd',index=False)
 os.replace(name+'.tmp',name+'.parquet')
 return h
if __name__=='__main__':run('--partial' in sys.argv)
