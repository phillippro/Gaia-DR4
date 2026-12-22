"""Independent injection consistency and timing test. Run in this directory."""
import numpy as np,time
from refine import refine
rng=np.random.default_rng(192837)
T=80;N=512
t=np.sort(rng.uniform(-2.5,2.5,T));psi=rng.uniform(0,2*np.pi,T);pf=rng.uniform(-1,1,T)
sig=rng.uniform(0.04,.065,T);s,c=np.sin(psi),np.cos(psi)
p=np.exp(rng.uniform(np.log(20),np.log(1600),N))
ph,om,node=rng.uniform(0,2*np.pi,(3,N,1));inc=np.arccos(rng.uniform(-.85,.85,(N,1)))
ecc=rng.uniform(.05,.72,(N,1))
m=(2*np.pi*365.25*t/p[:,None]+ph)%(2*np.pi)
l=np.zeros_like(m);h=np.full_like(m,2*np.pi)
for _ in range(55):
    u=.5*(l+h); b=u-ecc*np.sin(u)<m
    l=np.where(b,u,l);h=np.where(b,h,u)
x=np.cos(u)-ecc;y=np.sqrt(1-ecc**2)*np.sin(u)
Y=(np.cos(psi-node)*(np.cos(om)*x-np.sin(om)*y)+np.sin(psi-node)*np.cos(inc)*(np.sin(om)*x+np.cos(om)*y))+.7*pf+5*t*s+3*t*c
st=time.process_time();tw=time.perf_counter()
o=refine(t,psi,pf,Y,sig,p,clip=False)
print('CPU s/fit',(time.process_time()-st)/N,'wall s/fit',(time.perf_counter()-tw)/N,flush=True)
ok=o['chi2']<1.e-5
print('noiseless',ok.sum(),N,'chi2 median',np.median(o['chi2']),flush=True)
for k,z in [('period',p),('parallax',np.full(N,.7)),('ecc',ecc[:,0]),('a0',np.ones(N)),('inclination',inc[:,0])]:
    print(k,'median absolute error',np.median(abs(o[k]-z)),'max of recovered',np.max(abs(o[k][ok]-z[ok])),flush=True)
assert ok.mean()>.90 and np.median(abs(o['a0']-1))<1.e-4
assert np.median(abs(o['inclination']-inc[:,0]))<1.e-4
noisy=Y+rng.normal(size=Y.shape)*sig
st=time.process_time();tw=time.perf_counter()
d=refine(t,psi,pf,noisy,sig,p,clip=False)
print('CPU s/fit',(time.process_time()-st)/N,'wall s/fit',(time.perf_counter()-tw)/N,flush=True)
for k,z,kk in [('period',p,'period'),('parallax',np.full(N,.7),'parallax'),('ecc',ecc[:,0],'e'),('a0',np.ones(N),'a0'),('inclination',inc[:,0],'i')]:
    delta=(d[k]-z)/d['sigma_'+kk]
    print(k,'quantiles of normalized error',np.quantile(delta,[.16,.5,.84]),flush=True)
print('median chi2nu',np.median(d['chi2'])/(T-12),flush=True)
# Independent check of outlier handling, failure flags and shifted period seeds.
Ybad=noisy.copy();Ybad[:,25]+=12.*sig[25]
seed=1/(1/p+0.08/(365.25*np.ptp(t)))
d=refine(t,psi,pf,Ybad,sig,seed)
print('offset 0.08 baseline cycles, >4sigma clip index 25',sum(d['clip']==25),N)
print('offset+outlier, within 1 percent',sum(abs(d['period']/p-1)<.01),N)
assert np.mean(d['clip']==25)>.85
assert np.mean(abs(d['period']/p-1)<.01)>.85
d=refine(t,psi,pf,Ybad[:1],sig,[np.nan])
assert d['clip'][0]==-1 and np.isinf(d['period'][0])
