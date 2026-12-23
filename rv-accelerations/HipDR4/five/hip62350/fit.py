"""Run in five/hip62350. Time in Julian years. No ELODIE row enters any likelihood."""
from pathlib import Path
import numpy as np
import csv,sys,ctypes as ct,time,multiprocessing as mp
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from bayes import Like,smc,TAU,logu
from extra import velocity
from scipy.special import ndtri
from functools import lru_cache
ROOT=here.parent
centres={'w7':7.331125,'w5':5.81374}

@lru_cache(None)
def sophie():
 with open(ROOT/'rvsearch/extra_rv.csv') as f:
  rows=[r for r in csv.DictReader(f) if r['hip']=='62350' and r['inst']=='SOPHIE']
 assert len(rows)==4
 jd,v,s=np.array([[float(r[k]) for k in ('jd','rv','err')] for r in rows]).T
 t=(jd-2457936.875)/365.25;post=jd>2455730
 v=v*1e3-8*post-t*.01895706716
 err=np.sqrt((s*1e3)**2+6**2+post*25.2**2)
 Q=np.linalg.qr((1/err)[:,None],mode='complete')[0][:,1:]
 L=Q/err[:,None]
 return t,v,L

def extra(b):
 t,v,L=sophie()
 z=(v-velocity(b,t))@L
 return -.5*(np.sum(z*z,axis=1)-np.sum((v@L)**2))

class Test(Like):
 def __init__(self,dataset,kind):
  self.dataset=dataset;self.kind=kind
  model='single' if kind in ['free','wide','w7','w5','fixed7','fixed5'] else kind
  if dataset=='noE':
   super().__init__(62350,model,'none')
  else:
   self.model=model
   f=ct.CDLL(str(ROOT/'kepler.so')).eval
   ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
   f.argtypes=[ct.c_int]*6+[ct.c_double]+[ptr]*9
   f.restype=None;self.f=f
   with np.load(here/('fixedzero.npz' if dataset=='zero' else 'astrometry.npz')) as a:
    self.d={k:a[k] for k in a.files}
   d=self.d
   self.args=[*d['Q'].shape,0,0,float(d['par'])]+[np.ascontiguousarray(t) for t in (d['al'],d['Q'].T,d['pl0'],d['base'],np.zeros((0,4)),np.zeros((0,0)),np.zeros(0))]
   # No velocity or luminosity term. The q-prior tests use a mass-to-light relation only for photocentre mapping.
   d.update(grid=np.zeros((1001,4)),mstar=1.068576,mg=0.,sigma=1.)
   if model in ('twin','stellar'):
    with np.load(here/'lightgrid.npz') as g:d['grid']=g['grid']
   self.dim=15 if model=='double' else (9 if model in ('twin','stellar') else 8)
   self.circ=[2,4,5]+([10,12,13] if model=='double' else [])
 def physical(self,x):
  if self.kind in ('free','wide'):
   # A true photocentre-only prior. The auxiliary mass draw has no leverage in the likelihood.
   P=logu(x[:,0],.5 if self.kind=='wide' else 3.,500. if self.kind=='wide' else 100.)
   ecc=.93*x[:,1];ci=2*x[:,3]-1;omega=TAU*x[:,5];node=TAU*x[:,4]
   a=logu(x[:,6],.0003,3.)
   K=TAU*4.74047046*a*np.sqrt((1-ci**2)/(1-ecc**2))/P
   b=np.column_stack([P,ecc,TAU*((x[:,2]-x[:,5])%1),ci,node,omega,a,K])[:,None,:]
   return b,np.ones(len(x)),np.zeros(len(x)),np.zeros(len(x)),np.zeros(len(x))
  if self.kind in centres or self.kind.startswith('fixed'):
   xx=x.copy()
   p0=centres['w'+self.kind[-1]]
   dx=.16*(x[:,0]-.5) if self.kind in centres else 0.
   xx[:,0]=(np.log(p0/3)+dx)/np.log(100/3.)
   return super().physical(xx)
  return super().physical(x)
 def __call__(self,x):
  b,m,q,inner,G=self.physical(x)
  z=self.calc(b)
  if self.dataset=='noE':
   return z[:,0]+z[:,1]+extra(b)
  return z[:,0]
 def null(self):return self.calc(np.zeros((1,0,8)))[0,:2].sum()

def run(task):
 dataset,kind,rep=task;start=time.time()
 path=Path('raw')/f'{dataset}_{kind}_{rep}.npz'
 if path.exists():return
 L=Test(dataset,kind)
 seed=12000000+sum((i+1)*ord(c) for i,c in enumerate(dataset+'_'+kind))*100+rep
 n,steps=(3000,32) if kind in ('double','wide') else (2200,25) if kind not in centres else (1800,23)
 x,t=smc(L,n,steps,seed)
 b,m,q,inner,G=L.physical(x);z=L.calc(b)
 if kind in ('free','wide'):
  m=1.068576*np.exp(.10*ndtri(.00135+.9973*x[:,7]))
  target=b[:,0,6]/np.cbrt(m*b[:,0,0]**2)
  q=target.copy()
  for _ in range(12):
   q-=(q/(1+q)**(2/3)-target)*(1+q)**(5/3)/(1+q/3)
  assert np.max(abs(q/(1+q)**(2/3)-target))<1e-7
 if dataset!='noE':assert not np.any(z[:,1])
 np.savez_compressed(path,trace=t,orbit=b,q=q,M1=m,inner=inner,like=z,seed=seed,null=L.null(),mode=dataset)
 print(dataset,kind,rep,np.round(t[-1],2),np.round(np.percentile(b[:,0,0],[16,50,84]),2),round(time.time()-start,1),flush=True)

plan=[('sky','free'),('sky','w7'),('sky','w5'),('noE','w7'),('noE','w5'),('noE','double'),('sky','double'),('noE','single'),('sky','single'),('sky','wide'),('sky','twin'),('sky','stellar'),('zero','free')]
if __name__=='__main__':
 Path('raw').mkdir(exist_ok=True);Path('tables').mkdir(exist_ok=True)
 with mp.Pool(7) as pool:list(pool.imap_unordered(run,[(g,k,i) for i in range(4) for g,k in plan]))
