"""Offline verification of the distributed samples, evidence and key statistics."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.special import logsumexp
from posterior import weight,quant
def require(ok,which):
 if not ok:raise ValueError(which)
def verify():
 m=pd.read_csv('tables/models.csv').set_index(['hip','group','model'])
 r=pd.read_csv('tables/repeats.csv')
 require(len(r)==132 and r.groupby(['hip','group','model']).size().eq(3).all(),'three independent starts')
 t=0
 for key,group in r.groupby(['hip','group','model']):
  h,g,k=key
  a=pd.read_parquet(f'posterior/{h}_{g}_{k}.parquet')
  t+=len(a)
  require(set(group.seed)==set(a.seed) and len(a)==group.n.sum(),key)
  require(np.isfinite(a.values).all(),key)
  w=weight(a)
  lz=logsumexp(group.logZ)-np.log(3)
  row=m.loc[key]
  np.testing.assert_allclose(row.logZ,lz,atol=2.e-5)
  np.testing.assert_allclose(quant(a.P.values,w),row[['P16','P50','P84']].values,rtol=2.e-6)
  np.testing.assert_allclose(quant((a.M1*a.q).values*1047.3486,w),row[['mass16','mass50','mass84']].values,rtol=2.e-6)
  if 'inner_P' in a:
   ratio=(a.inner_P/a.P)**(2/3)*((1+a.q_in)/(1+a.q+a.q_in))**(1/3)
   require((ratio*(1+a.inner_ecc)<=1-a.ecc+1.e-10).all(),key)
  if g=='imagefit': require('ln_position' in a and (a.ln_position<=0).all(),key)
 require(len(pd.read_csv('tables/hip62350_scans.csv'))==141,'scan count')
 require(len(pd.read_csv('rvsearch/extra_rv.csv'))==9,'velocity count')
 raw=pd.read_csv('imaging/nirc2_measurements.csv')
 np.testing.assert_allclose(raw[raw.seconds==27].rho_mas.mean(),747.7,atol=.1)
 print('Verified 44 fits, 132 runs,',t,'particles, 141 scan checks, nine RVs, Keck separation.')
if __name__=='__main__':verify()
