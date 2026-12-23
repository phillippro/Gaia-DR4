"""Best-case circular RV signal at actual weighted epochs with nuisance parameters removed.
Not significance, a detection count or a completeness estimate."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
def main():
 partial='--partial' in sys.argv
 out_suffix='_partial' if partial else ''
 h=pd.read_csv('../phot/hosts.csv',usecols=['source_id','hip','M1','clean_host','no_orbit','no_prior_strict','no_prior_known']).set_index('source_id')
 r=pd.read_parquet('rv'+out_suffix+'.parquet')
 h=h.loc[h.index.isin(r.source_id)]
 f=h.copy()
 r=r[r.robust].reset_index(drop=True)
 # Source-level rows and source/instrument subgroups.
 sid=h.index.get_indexer(r.source_id)
 inst=r.groupby(['source_id','inst']).ngroup().to_numpy()
 t=r.t.to_numpy(float);w=1./r.err.to_numpy(float)**2
 def project(z):
  mu=np.bincount(inst,weights=z*w)/np.bincount(inst,weights=w)
  return z-mu[inst]
 def vec(a,b):return np.bincount(sid,weights=a*b*w,minlength=len(h))
 # Projection off the best common slope after fitting one zero-point per instrument.
 u=project(t);tt=vec(u,u)
 def detrend(x):return x-u*np.divide(vec(x,u),tt,where=tt>1.e-12,out=np.zeros(len(h)))[sid]
 rows=[]
 for P in [5,10,20,50]:
  c=project(np.cos(2*np.pi*t/P));s=project(np.sin(2*np.pi*t/P))
  for detr,x,y in [('const',c,s),('line',detrend(c),detrend(s))]:
   xx=vec(x,x);yy=vec(y,y);xy=vec(x,y)
   # Eigenvalues give squared worst/best SNR of a unit-amplitude RV sinusoid.
   a=.5*(xx+yy);b=.5*np.hypot(xx-yy,2*xy)
   bw=np.sqrt(np.maximum(a+b,0));mw=np.sqrt(np.maximum(a,0));lw=np.sqrt(np.maximum(a-b,0))
   for loc,bias in [('best',bw),('rms',mw),('worst',lw)]:
    f[f'unit_{P}_{detr}_{loc}']=bias
   for m0 in [1,5,10,13,30,80]:
    m=m0/1047.5655
    K=2*np.pi*4.74047*m/(h.M1+m)**(2/3)*P**(-1/3)
    # SNR against the constant criterion 5, linear criterion 4.
    threshold=5 if detr=='const' else 4
    for label,sel in [('all',h.M1>0),('clean',h.clean_host),('clean_new',h.clean_host&h.no_prior_known),('clean_no_orbit',h.clean_host&h.no_orbit)]:
     rows.append(dict(group=label,n=int(sel.sum()),period_yr=P,mass_mj=m0,baseline=detr,threshold=threshold,best=int(((K*bw>=threshold)&sel).sum()),rms=int(((K*mw>=threshold)&sel).sum()),worst=int(((K*lw>=threshold)&sel).sum())))
 x=pd.DataFrame(rows)
 print(x[(x.group=='clean_new')&x.mass_mj.isin([5,13,30,80])].to_string(index=False))
 x.to_csv(f'limits_summary{out_suffix}.csv',index=False)
 f.to_parquet(f'limits{out_suffix}.parquet',index=True,compression='zstd')
if __name__=='__main__':main()
