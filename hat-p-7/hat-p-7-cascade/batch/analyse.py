import numpy as np,pandas as pd
from pathlib import Path
from screen import D
def paired(x,col):
 a=x.pivot(index=['id','phase'],columns='B',values=col).astype(int)
 assert not a.isna().any().any()
 d=a[1]-a[0];u=d.groupby(level=0).sum().to_numpy();n=len(u)
 prob=np.array([1.])
 for v in abs(u[u!=0]):
  tmp=np.zeros(2*v+1);tmp[0]=tmp[-1]=.5;prob=np.convolve(prob,tmp)
 p=prob[abs(np.arange(len(prob))-len(prob)//2)>=abs(u.sum())].sum()
 boot=np.random.default_rng(57129).choice(u,(50000,n)).mean(axis=1)*25
 lo,hi=np.percentile(boot,[2.5,97.5]) if u.std()>0 else (np.nan,np.nan)
 loo=(u.sum()-u)*25/(n-1)
 return dict(endpoint=col,systems=n,pairs=len(d),without=a[0].sum(),withB=a[1].sum(),only0=(d<0).sum(),only1=(d>0).sum(),positive=(u>0).sum(),negative=(u<0).sum(),delta=25*u.mean(),lo=lo,hi=hi,p=p,loo_min=loo.min(),loo_max=loo.max())
def analyse():
 s=pd.read_csv('main/screen.csv').sort_values('j').rename(columns={'sec':'screen_sec'})
 t=pd.read_csv('main/tidal.csv')
 assert set(t.j)==set(s[s.trigger!='end'].j) and t.j.is_unique
 a=s.merge(t,on='j',how='left').merge(D[['id','phase','qc','source','tB','mass']],on=['id','phase'])
 assert len(a)==192 and a.source.nunique()==24
 for k,r in a.iterrows():
  j=r.j;pre=np.load('main/s%d.npy'%j) if r.t0>0 else np.zeros((0,7))
  if r.trigger=='end':
   assert r.t0==1e6
   a.loc[k,['status','t','aend','eend','compact','HJ']]=['screen',1e6,*pre[-1,1:3],-1,-1]
  if len(pre):
   a.loc[k,'emax']=max(pre[:,2].max(),r.emax)
   a.loc[k,'qmin']=min((pre[:,1]*(1-pre[:,2])).min(),r.qmin)
   a.loc[k,'qcmin']=min(r.qc,pre[:,5].min(),r.qcmin)
  # Matched early test on a common Newtonian grid only, before handover.
  z=s[s.j==(int(j)^1)]
  n=int(min(r.t0,z.t0.iloc[0])//100)
  a.loc[k,'common']=n*100
  a.loc[k,'cross10']=int(n>0 and (pre[:n,5]<10).any())
  a.loc[k,'excite40']=int(n>0 and (pre[:n,2]>.4).any())
 a['hit']=a.status.eq('HJ');a['tight']=a.compact.ge(0)
 a['exit']=a.status.isin(['disruption','encounter','lost','wide'])
 for code in ('disruption','encounter','lost','wide'):a[code+'_flag']=a.status.eq(code)
 assert (a.hit==a.HJ.ge(0)).all() and (a.loc[a.status.isin(['bound','screen']),'t']>=1e6).all()
 a.to_csv('outcomes.csv',index=False)
 tests=[paired(a,c) for c in ['hit','tight','exit','disruption_flag','encounter_flag','lost_flag','wide_flag']]
 tests.extend([paired(a[a.qc>10],'cross10'),paired(a[a.qc>=8],'excite40')])
 b=pd.DataFrame(tests);b.to_csv('tests.csv',index=False)
 print(b.round(5).to_string(index=False));print(pd.crosstab(a.status,a.B));print(a[a.tight][['j','id','phase','status','t','aend','eend','psi','compact']])
 print('time',a.screen_sec.sum(),a.sec.sum())
if __name__=='__main__':analyse()
