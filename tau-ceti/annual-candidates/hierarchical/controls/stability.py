import pandas as pd,numpy as np
from compare import calib,matrices,prior,whiten,H,grid,groups
cal=calib()
x=pd.read_csv('control_results.csv')
flags=x[x.annual].pivot(index='source_id',columns='model',values='annual').reindex(columns=range(6)).eq(True)
rows=[]
for row in x[x.annual & x.model.eq(3)].itertuples():
 s=row.source_id
 d=pd.read_parquet(f'raw/{s}.parquet').sort_values('t')
 yr=np.floor((d.t-d.t.min())/365.25).astype(int)
 for omit in [-1]+sorted(yr.unique()):
  z=d[yr!=omit];n=len(z)
  if n<20:continue
  X=matrices(z)[0];Y=z.y.to_numpy()
  q=np.linalg.qr(X[2])[0];r=Y-q@(q.T@Y)
  sigma=np.linalg.norm(r)/np.sqrt(n-q.shape[1])
  mu,c=prior(z,row,*cal)
  W=whiten(c,sigma)
  U=np.linalg.qr(W@X[0])[0]
  R=(np.eye(n)-U@U.T)@W
  h=R@H(z.tb.values-z.tb.mean(),np.sin(z.psi.values),np.cos(z.psi.values),grid[:,None],0,0)
  B=np.linalg.qr(h)[0].transpose(0,2,1).reshape(-1,n)
  g=groups(z);rng=np.random.default_rng(s+829)
  noise=(r/np.sqrt(np.maximum(.05,1-(q*q).sum(1))))[:,None]*rng.choice([-1.,1.],(g.max()+1,4000))[g]
  A=R@(np.c_[noise[:,:3000],Y]-mu[:,None])
  score=((B@A).reshape(len(grid),4,-1)**2).sum(1)/(A*A).sum(0)
  cut=np.quantile(score.max(0)[:-1],.99)
  period=grid[score[:,-1].argmax()]
  hit=345<=period<=385 and score[:,-1].max()>cut
  if omit==-1:assert hit
  rows.append((s,not flags.loc[s,2],omit,len(d)-n,period,score[:,-1].max(),cut,hit))
pd.DataFrame(rows,columns=['source_id','new_vs_M2','omit','n_removed','period','power','cut','annual']).to_csv('stability.csv',index=False)
