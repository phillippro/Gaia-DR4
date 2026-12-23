"""Posterior predictive RV design. Keep trial injections out of the orbit mixture used to score them."""
import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
import numpy as np,pandas as pd,time
from pathlib import Path
from functools import lru_cache
from scipy.linalg import solve_triangular
from scipy.stats import chi2
import multiprocessing as mp
from summarize import sample,orbit,weight,velocity
names=['w7','w5','double']
NIGHTS=pd.read_csv('nights.csv')
times=NIGHTS.jyear.values
NGRID=[*range(2,13),16,20,24,32,48,64,96]
SIGMA=[1,3,5,10,20]
BASE=6235028

def schedules():
 # Sequential designs, fixed before any injections. Night 1 is an independent baseline.
 banks={}
 for scheme in ['span','anchors','spring','year1']:
  subset=np.arange(len(times))
  if scheme=='spring':subset=subset[((times%1)>.165)&((times%1)<.415)]
  if scheme=='year1':subset=subset[times<2027.55]
  use=[subset[0],subset[-1]]
  while len(use)<max(NGRID):
   sep=abs(times[subset,None]-times[use][None,:]).min(axis=1)
   if scheme=='anchors':
    # Endpoint and middle concentrations balanced among three one-month blocks.
    idx=(len(use)-2)%3
    target=[2028.0,2027.01,2028.99][idx]
    score=np.where(sep>1.9/365.25,-abs(times[subset]-target),-1000.)
    if np.max(score)<-100:score=sep
   else:score=sep
   use.append(subset[np.argmax(score)])
  assert len(set(use))==len(use)
  banks[scheme]=np.array(use)
 return banks
banks=schedules()

def calendar():
 rows=[]
 for scheme,u in banks.items():
  for n,i in enumerate(u):
   rows.append(dict(scheme=scheme,order=n+1,night=i,**NIGHTS.iloc[i].to_dict()))
 pd.DataFrame(rows).to_csv('tables/schedules.csv',index=False)
 return rows

def trajectories():
 Path('cache').mkdir(exist_ok=True)
 for d in ['noE','sky']:
  for k in names:
   a=sample(d,k);b=orbit(a)
   # Keep component velocities separate for independent 180 deg node symmetries.
   pieces=[]
   for j in range(b.shape[1]):
    v=np.empty((len(b),len(times)),dtype=np.float32)
    for i in range(0,len(b),400):
     v[i:i+400]=velocity(b[i:i+400,j:j+1],times-2017.5)
    pieces.append(v)
   np.save('cache/'+d+'_'+k+'.npy',np.stack(pieces,axis=1))

@lru_cache(None)
def library(d,k):
 a=sample(d,k);v=np.load(f'cache/{d}_{k}.npy',mmap_mode='r')
 assert len(v)==len(a)
 return a.rep.values,weight(a),v
def draw(d,k,rng,idx,heldout,training,n):
 rep,w,v=library(d,k)
 weights=w*((rep!=heldout) if training else (rep==heldout));weights/=weights.sum()
 # Systematic resampling of posterior templates, i.i.d. for simulated stars.
 if training:
  index=np.searchsorted(np.cumsum(weights),(np.arange(n)+rng.random())/n)
 else:
  index=rng.choice(len(w),size=n,p=weights)
 a=v[index][:,:,idx].astype(float)
 if d=='sky':
  a*=rng.choice([-1.,1.],size=(*a.shape[:2],1))
 return a.sum(axis=1)

def transform(epochs,sigma,jit=3.,red=0.,season=0.):
 # Independent white jitter in addition to quoted instrumental errors.
 # Optional correlated activity and season zero point error. Correctly whiten both data and templates.
 dt=np.abs(epochs[:,None]-epochs[None,:])
 yr=np.floor(epochs+.25)
 C=(sigma*sigma+jit*jit)*np.eye(len(epochs))+red**2*np.exp(-dt*365.25/20.)+season**2*(yr[:,None]==yr[None,:])
 s=solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True)
 q=np.linalg.qr((s@np.ones(len(C)))[:,None],mode='complete')[0][:,1:]
 A=s.T@q
 assert np.max(abs(A.sum(axis=0)))<1e-10
 return A

def score(Y,X):
 # Centered Gaussian likelihood integrated over a fresh zero point, with a uniform mixture bank.
 # Float64 distances and float32 exponentials after subtracting the minimum.
 xx=np.sum(X*X,axis=1)
 dist=Y@X.T
 dist*=-2;dist+=xx;dist+=np.sum(Y*Y,axis=1)[:,None]
 lo=np.min(dist,axis=1)
 dist-=lo[:,None];dist*=-.5
 e=np.exp(dist.astype(np.float32))
 s=e.sum(axis=1,dtype=np.float64)
 ess=s*s/np.einsum('ij,ij->i',e,e,dtype=np.float64)
 return -.5*lo+np.log(s/len(X)),ess

def trial(job):
 d,scheme,n,sigma,jit,red,season,N,T,seed=job
 idx=banks[scheme][:n];t=times[idx]
 A=transform(t,sigma,jit,red,season)
 storage=[]
 for r in range(4):
  # The entire SMC replication producing the fake orbit is excluded from its scoring bank.
  rng=np.random.default_rng([BASE,seed,r])
  X=[draw(d,k,rng,idx,r,True,T)@A for k in names]
  v=np.concatenate([draw(d,k,rng,idx,r,False,N) for k in names])
  Y=v@A+rng.normal(size=(3*N,n-1))
  scored=[score(Y,x) for x in X]
  l=np.stack([p[0] for p in scored],axis=1)
  ess=np.stack([p[1] for p in scored],axis=1)
  for j,name in enumerate(names):
   z=slice(j*N,(j+1)*N)
   L=l[z];rest=np.delete(L,j,axis=1)
   gap=L[:,j]-rest.max(axis=1)
   rank=np.argmax(L,axis=1)
   v0=np.linalg.norm(Y[z],axis=1)**2
   row=pd.DataFrame(dict(truth=name,rep=r,rank=rank,strong=gap>=np.log(10),
            wrong=np.sort(L,axis=1)[:,-1]-np.sort(L,axis=1)[:,-2]>=np.log(10),
            drift=v0>chi2.ppf(.9973,n-1),ess=ess[z,j],
            pair_gap=L[:,j]-L[:,1-j] if j<2 else np.nan,p_to_double=L[:,j]-L[:,2] if j<2 else np.nan,
            gap=gap,span_ms=np.ptp(v[z],axis=1)))
   row['wrong']&=rank!=j
   storage.append(row)
 trials=pd.concat(storage,ignore_index=True)
 rows=[]
 for j,name in enumerate(names):
  a=trials[trials.truth==name]
  win=a.groupby('rep').strong.mean()
  row=dict(data=d,scheme=scheme,n=n,instr=sigma,jitter=jit,red=red,season=season,per_class=len(a),bank=T,
        truth=name,correct=a.strong.mean(),false_decisive=a.wrong.mean(),top1=(a['rank']==j).mean(),
        fold_min=win.min(),fold_max=win.max(),drift=a.drift.mean(),median_ESS=a.ess.median(),low_ESS=(a.ess<10).mean(),
        strong_well_sampled=(a.strong & (a.ess>=10)).mean(),median_span=a.span_ms.median(),
        pair_correct=(a.pair_gap>=np.log(10)).mean() if j<2 else np.nan,
        pair_wrong=(a.pair_gap<=-np.log(10)).mean() if j<2 else np.nan,
        pair_top=(a.pair_gap>0).mean() if j<2 else np.nan)
  for m,k in enumerate(names):row['pick_'+k]=(a['rank']==m).mean()
  rows.append(row)
 return rows

def jobs():
 # Same held-out truth and training draw sequence within a comparison.
 for s in ['span','anchors','spring','year1']:
  grid=NGRID if s in ('span','anchors') else [2,3,4,6,8,12,16,24,32,48]
  for n in grid:
   for sigma in SIGMA:
    yield ('noE',s,n,sigma,3.,0.,0.,192,2400,77)
 for n in [2,4,6,8,12,16,24,32,48,64,96]:
  for sigma in [1,3,5,10]:
   yield ('sky','span',n,sigma,3.,0.,0.,192,2400,77)
   yield ('noE','span',n,sigma,3.,4.,3.,192,2400,77)
  yield ('noE','span',n,1,0.,0.,0.,192,2400,77)

def execute(tasks,out,workers=6):
 st=time.time();allrows=[]
 with mp.Pool(workers) as p:
  for i,z in enumerate(p.imap_unordered(trial,tasks)):
   allrows.extend(z)
   if i%30==0:print(i,len(tasks),round(time.time()-st,1),flush=True)
 df=pd.DataFrame(allrows).sort_values(['data','scheme','jitter','red','season','instr','n','truth'])
 df.to_csv('tables/'+out,index=False,float_format='%.7g')
 print('Results',out,len(df),df.per_class.sum(),round(time.time()-st,1),flush=True)

if __name__=='__main__':
 calendar();trajectories()
 execute(list(jobs()),'simulation.csv')
