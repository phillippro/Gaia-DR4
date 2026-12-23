"""Joint orbital posterior by adaptive annealed sequential Monte Carlo.

All proposals operate in the prior cube. Each half of the ensemble is updated
using differential moves based only on the other half, in randomized order.
The likelihood analytically integrates common nuisance coordinates and offsets.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import argparse, time, ctypes as ct
import numpy as np
from scipy.special import ndtri,logsumexp
from extra import assess
ROOT=Path(__file__).resolve().parent
TAU=2*np.pi
TARGETS=[62350,46754,72933,89558,70253]
DIM={'single':8,'twin':9,'stellar':9,'double':15}
def logu(x,a,b):return a*np.exp(x*np.log(b/a))

class Like:
 def __init__(self,hip,model,mode="none"):
  self.hip=hip;self.mode=mode
  f=ct.CDLL(str(ROOT/'kepler.so')).eval
  ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
  f.argtypes=[ct.c_int]*6+[ct.c_double]+[ptr]*9
  f.restype=None
  self.f=f
  with np.load(ROOT/'input'/f'{hip}.npz') as a:
   self.d={k:a[k] for k in a.files}
   self.args=[*a['Q'].shape,*a['Z'].shape,float(a['par'])]+[np.ascontiguousarray(t) for t in (a['al'],a['Q'].T,a['pl0'],a['base'],a['vr'],a['Z'].T,a['rv'])]
  self.model=model
  self.dim=DIM[model]
  self.circ=[2,4,5]+([10,12,13] if model=='double' else [])
 def calc(self,b):
  z=np.empty((len(b),6))
  self.f(len(b),b.shape[1],*self.args,np.ascontiguousarray(b),z)
  return z
 def physical(self,x):
  a=self.d; kind=self.model
  n=len(x); P=logu(x[:,0],3.,100.);e=.93*x[:,1]
  star=float(a['mstar'])*np.exp(.10*ndtri(.00135+.9973*x[:,7]))
  G=np.full(n,a['grid'][0,0])
  b=np.empty((n,1+(kind=='double'),8))
  def add(k,i,p,ec,ax,arv):
   ell,ci,node,om=x[:,i+2:i+6].T
   ci=2*ci-1
   K=TAU*4.74047046*arv*np.sqrt((1-ci*ci)/(1-ec*ec))/p
   b[:,k,:]=np.column_stack((p,ec,TAU*((ell-om)%1),ci,TAU*node,TAU*om,ax,K))
  q=logu(x[:,6],.0003,.1)
  inner=np.zeros(n)
  if kind=='double':
   pi=logu(x[:,8],.5,P/3)
   ei=.85*x[:,9]
   inner=logu(x[:,14],.0003,.06)
   ai=np.cbrt(pi*pi*star*(1+inner))*inner/(1+inner)
   add(1,8,pi,ei,ai,ai)
   ratio=(pi/P)**(2/3)*((1+inner)/(1+q+inner))**(1/3)
   e=x[:,1]*np.minimum(.93,1-ratio*(1+ei))
  if kind in ('twin','stellar'):
   q=.80+.2*x[:,6] if kind=='twin' else logu(x[:,6],.10,.8)
   v=q*1000; j=np.minimum(v.astype(int),999)
   g=a['grid'][j]+(v-j)[:,None]*(a['grid'][j+1]-a['grid'][j])
   G=g[:,0]
   rel=np.cbrt(P*P*star*(1+q))
   ax=rel*g[:,2]
   # Spectral centroid interpolates between RP-flux weighting and SB1.
   rv=rel*(g[:,3]+x[:,8]*(q/(1+q)-g[:,3]))
  else:
   ax=rv=np.cbrt(P*P*star*(1+q+inner))*q/(1+q+inner)
  add(0,0,P,e,ax,rv)
  return b,star,q,inner,G
 def full(self,x):
  b,star,q,inner,G=self.physical(x)
  z=self.calc(b)
  phot=-.5*((float(self.d['mg'])-G)/float(self.d['sigma']))**2
  return z[:,0]+z[:,1]+phot+assess(self.hip,b,self.mode), z, phot,b,star,q,inner
 def __call__(self,x):return self.full(x)[0]
 def baseline(self):
  z=self.calc(np.zeros((1,0,8)))[0]
  return z[0]+z[1]-.5*((self.d['mg']-self.d['grid'][0,0])/self.d['sigma'])**2

def smc(L,N,steps,seed):
 assert N%2==0
 r=np.random.default_rng(seed);d=L.dim
 x=r.random((N,d));y=L(x)
 beta=0.;lz=0.;trace=[];fam=np.arange(N)
 cyclic=np.zeros(d,bool);cyclic[L.circ]=True
 scale=1.
 while beta<1:
  lo,hi=beta,1.
  for _ in range(36):
   b=(lo+hi)/2
   w=np.exp((y-y.max())*(b-beta))
   if w.sum()**2/(w@w)>.70*N:lo=b
   else:hi=b
  b=1. if hi>1-1e-10 else lo
  lz+=logsumexp(y*(b-beta))-np.log(N)
  w=np.exp((y-y.max())*(b-beta));w/=w.sum()
  ids=np.minimum(np.searchsorted(np.cumsum(w),(np.arange(N)+r.random())/N),N-1)
  r.shuffle(ids);x=x[ids];y=y[ids];fam=fam[ids];beta=b
  n=N//2;acc=0
  for step in range(steps):
   perm=r.permutation(N)
   for i,j in (perm.reshape(2,n),perm.reshape(2,n)[::-1]):
    u=r.integers(0,n,n);v=(u+r.integers(1,n,n))%n
    diff=x[j[u]]-x[j[v]]
    mask=np.ones((n,d),bool)
    a=r.random(n);thin=a<.24
    mask[thin]=False;mask[thin,r.integers(0,d,thin.sum())]=True
    if d>10:
     mask[(a>=.24)&(a<.42),:8]=False
     mask[(a>=.42)&(a<.58),8:]=False
    factor=scale*2.38/np.sqrt(2*mask.sum(axis=1))
    factor*=r.uniform(.6,1.35,n);factor[r.random(n)<.10]=1.
    prop=x[i]+mask*(diff*factor[:,None]+r.normal(0,2e-6,(n,d)))
    flip=a>.95
    prop[flip]=x[i[flip]]
    ix=[2,4,5] if d<10 or r.random()<.5 else [10,12,13]
    prop[np.ix_(flip,ix)]+=.5
    prop[:,cyclic]%=1.
    ok=np.all((prop>=0)&(prop<=1),axis=1)
    idk=i[ok];prop=prop[ok];ll=L(prop)
    keep=np.log(r.random(len(ll)))<beta*(ll-y[idk])
    x[idk[keep]]=prop[keep];y[idk[keep]]=ll[keep]
    acc+=keep.sum()
  ar=acc/(N*steps)
  scale=np.clip(scale*np.exp(1.25*(ar-.245)),.12,1.8)
  trace.append([beta,lz,ar,len(np.unique(fam)),np.max(y)])
  if len(trace)>240: raise RuntimeError("Tempering failed")
 return x,np.array(trace)
def run(job):
 hip,kind,repeat,n,steps,folder,mode=job
 out=Path(folder)/f'{hip}_{kind}_{repeat}.npz'
 if out.exists():return
 seed=hip+1000000*repeat+100000*list(DIM).index(kind)
 start=time.time();L=Like(hip,kind,mode)
 x,t=smc(L,n,steps,seed)
 ll,z,ph,b,star,q,inner=L.full(x)
 np.savez_compressed(out,x=x,trace=t,like=z,photo=ph,orbit=b,M1=star,q=q,inner=inner,null=L.baseline(),seed=seed,mode=mode)
 print(hip,kind,repeat,len(t),round(t[-1,1],2),round(t[-1,4],2),int(t[-1,3]),np.round(np.percentile(b[:,0,0],[16,50,84]),2),np.round(np.percentile(q*star*1047.3486,[16,50,84]),1),round(time.time()-start,2),flush=True)
if __name__=='__main__':
 import multiprocessing as mp
 a=argparse.ArgumentParser()
 a.add_argument('--workers',type=int,default=6)
 a.add_argument('--n',type=int,default=1800)
 a.add_argument('--steps',type=int,default=24)
 a.add_argument('--repeat',type=int,default=3)
 a.add_argument('--first',type=int,default=0)
 a.add_argument('--out',default='chains')
 a.add_argument('--mode',choices=['cal','none','free','sophie','jitter'],default='none')
 a.add_argument('--stars',type=int,nargs='+',default=TARGETS)
 a.add_argument('--models',nargs='+',default=list(DIM))
 o=a.parse_args();Path(o.out).mkdir(exist_ok=True,parents=True)
 jobs=[(h,k,r,o.n,o.steps,o.out,o.mode) for r in range(o.first,o.first+o.repeat) for k in o.models for h in o.stars]
 with mp.Pool(o.workers) as pool:list(pool.imap_unordered(run,jobs))
