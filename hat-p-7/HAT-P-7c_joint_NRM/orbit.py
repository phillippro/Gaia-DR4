import kdata as d
import numpy as np,pandas as pd
from astropy.time import Time
def orbit(t):
 L=M[:,None]+t*2*np.pi/P[:,None];E=L+.85*e[:,None]*np.sign(np.sin(L))
 for _ in range(10):E-=(E-e[:,None]*np.sin(E)-L)/(1-e[:,None]*np.cos(E))
 x=np.cos(E)-e[:,None];y=np.sin(E)*np.sqrt(1-e[:,None]**2)
 return x*np.cos(w[:,None])-y*np.sin(w[:,None]),x*np.sin(w[:,None])+y*np.cos(w[:,None]),E
def al(ts):
 u,v,_=orbit(ts);v*=np.cos(i[:,None])
 return 2.975*(u*np.sin(o[:,None])+v*np.cos(o[:,None])),2.975*(u*np.cos(o[:,None])-v*np.sin(o[:,None]))
_,ix=np.unique(d.idg,return_inverse=True)
tg=np.bincount(ix,weights=d.tg)/np.bincount(ix)
Q=np.linalg.qr(d.G/d.sg[:,None])[0]
def project(x):return x-(x@Q)@Q.T
g=project(d.g/d.sg)
def data(k):
 if k=='KPF':
  a=pd.read_csv('KPF_posterior.csv').values;return np.c_[np.ones(len(a))/len(a),a]
 a=np.load(k+'.npy')[:,:-1];a=a[(a[:,1]>2)&(a[:,1]<800)&(a[:,0]>1e-16)];a[:,0]/=a[:,0].sum();return a
allrows=[]
for k in ['KPF','base1','base2','base13']:
 a=data(k);out=[]
 for b in np.array_split(a,len(a)//800+1):
  wt,m,i,P,e,s,ms,M,w,o,star=b.T;i=np.deg2rad(i);B=m/(1047.35*star+m)
  x,y=al(tg);r=project((x[:,ix]*d.east+y[:,ix]*d.north)*s[:,None]/d.sg)
  res=g-B[:,None]*r
  xx,yy=al(Time('2014-08-13T11:36:00').jyear-2017.5)
  out.append(np.c_[b,-xx[:,0]*s,-yy[:,0]*s,(res*r).sum(1),(r*r).sum(1),(res*res).sum(1)])
 u=pd.DataFrame(np.vstack(out),columns='wt mass inc period ecc sma msini M w node star east north cross norm chi'.split());u['sample']=k;allrows.append(u)
 print(k,len(u),np.average(u.chi,weights=u.wt),np.average(u.cross,weights=u.wt),np.average(u.norm,weights=u.wt),flush=True)
pd.concat(allrows).to_pickle('orbits.pkl')
