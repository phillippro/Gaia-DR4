"""Frozen-control experiment. Run with OPENBLAS_NUM_THREADS=1."""
from compare import calib, matrices, prior, whiten, groups, H, grid
from fit import kepler
import numpy as np,pandas as pd
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys
def window(p):return (p>=345)&(p<=385)
def run(row):
 sid=row.source_id
 d=pd.read_parquet('raw/%d.parquet'%sid).sort_values('t')
 assert d.source_id.eq(sid).all() and d.transit_id.is_unique
 X,gate,act=matrices(d)
 n=len(d)
 if n<30 or np.linalg.matrix_rank(X[2])<X[2].shape[1]:return
 y=d.y.to_numpy()
 q=np.linalg.qr(X[2])[0]
 r=y-q@(q.T@y)
 s=np.linalg.norm(r)/np.sqrt(n-q.shape[1])
 mean,cov=prior(d,row,*cal)
 I=np.eye(n);w=whiten(cov,s)
 T=d.tb.values-d.tb.mean()
 a=d.psi.values
 hs=H(T,np.sin(a),np.cos(a),grid[:,None],0,0)
 rng=np.random.default_rng(sid+829)
 g=groups(d)
 noise=(r/np.sqrt(np.maximum(.05,1-(q*q).sum(1))))[:,None]*rng.choice([-1.,1.],(g.max()+1,4000))[g]
 m=1200
 P=rng.uniform(345,385,m)
 e=rng.uniform(0,.6,m)
 O,omega,ph=rng.uniform(0,2*np.pi,(3,m))
 ci=rng.uniform(-1,1,m)
 x,z=kepler(2*np.pi*T[:,None]/P+ph,e)
 a1=x*np.cos(omega)-z*np.sin(omega);a2=ci*(x*np.sin(omega)+z*np.cos(omega))
 A=np.repeat([.5,1,1.5,2],m//4)
 unit=a1*np.cos(a[:,None]-O)+a2*np.sin(a[:,None]-O)
 host=hosts.loc[row.target]
 mass=rng.choice([1,3,5,10],m)/1047.5655
 amp=host.plx*mass/(host.M1+mass)**(2/3)*(P/365.25)**(2/3)
 # Preserve the actual time ordering, systematics and any unrecognized signals.
 Y=np.c_[noise,y,y[:,None]+unit*A*s,y[:,None]+unit*amp]
 out=[]; scores=[]
 for j,(u,L,b) in enumerate(zip(X+[X[0]]*3,[I,I,I,w,whiten(4*cov,s),w],[0,0,0,mean,mean,0])):
  Q=np.linalg.qr(L@u)[0]
  D=L@hs
  B=np.linalg.qr(D-Q@(Q.T@D))[0].transpose(0,2,1).reshape(-1,n)
  R=(I-Q@Q.T)@L@(Y-np.broadcast_to(b,(n,))[:,None])
  score=((B@R).reshape(len(grid),4,-1)**2).sum(1)/(R*R).sum(0)
  peak=score.max(0);period=grid[score.argmax(0)]
  cut=np.quantile(peak[:3000],.99)
  ok=peak>cut
  real=4000
  def rec(start):
   sl=slice(start,start+m)
   return ok[sl]&(abs(period[sl]/P-1)<=.05)
  # Normalize detection strength by the star-specific 1% cut.
  # Log residual reduction avoids truncating high-power detections.
  strength=np.log1p(-np.minimum(peak,.999999999))/np.log1p(-cut)
  inj=strength[real+1:].reshape(2,m)
  good=abs(period[real+1:].reshape(2,m)/P-1)<=.05
  scores.append(np.where(good,inj,0))
  hit=rec(real+1);analog=rec(real+1+m)
  out.append(dict(source_id=sid,target=row.target,G=row.G,c=row.c,ruwe=row.ruwe,n=n,gate=gate,switch=len(act)>0,sigma=s,model=j,cut=cut,raw=peak[real],period=period[real],flag=ok[real],annual=ok[real]&window(period[real]),null=ok[3000:4000].mean(),nullAnn=(ok&window(period))[3000:4000].mean(),recovery=hit.mean(),analog=analog.mean(),**{'a%d'%k:hit[A==v].mean() for k,v in enumerate([.5,1,1.5,2])}))
 np.save('res/%d.npy'%sid,np.asarray(scores,dtype='f'))
 pd.DataFrame(out).to_csv('res/%d.csv'%sid,index=False)
if __name__=='__main__':
 cal=calib();hosts=pd.read_csv('geometry.csv').drop_duplicates('source_id').set_index('source_id')
 Path('res').mkdir(exist_ok=True)
 ex=set(hosts.index)|set(pd.read_csv('refs.csv').id)|set(pd.read_csv('training.csv').id)|set(pd.read_csv('veto.csv').source_id)
 plan=pd.read_csv('master.csv')
 assert plan.source_id.is_unique
 if len(sys.argv)>1:
  keep=set(pd.read_csv('freeze.csv').source_id)
  assert not keep&ex
 else:keep={int(f.stem) for f in Path('raw').glob('*.parquet') if f.is_file()}-ex
 rows=[t for t in plan.itertuples() if t.source_id in keep and not Path('res/%d.npy'%t.source_id).exists()]
 with ThreadPoolExecutor(3) as pool:list(pool.map(run,rows))
 print('processed',len(rows))
