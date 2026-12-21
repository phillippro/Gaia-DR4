"""Circular orbit profile likelihood, excluding eccentricity, blending and systematics."""
import numpy as np,pandas as pd
rng=np.random.default_rng(1729)
N=400
p=np.geomspace(6,100,501)
out=[]
for P in (12,20,35):
 t=np.r_[np.sort(rng.uniform(-2.75,2.65,55)),7.,7.,12.,12.]
 ang=np.r_[rng.uniform(0,2*np.pi,55),0,np.pi/2,0,np.pi/2]
 x,y=np.cos(ang),np.sin(ang)
 phi=2*np.pi*t
 base=np.array([x,y,t*x,t*y,x*np.cos(phi)+.7*y*np.sin(phi)]).T
 def design(Ps):
  c=2*np.pi*t[None,:]/np.array(Ps)[:,None]
  return np.concatenate([np.broadcast_to(base,(len(Ps),*base.shape)),np.stack([np.cos(c)*x,np.cos(c)*y,np.sin(c)*x,np.sin(c)*y],axis=-1)],axis=-1)
 def rot(u):
  return np.stack([np.cos(u),-np.sin(u),np.sin(u),np.cos(u)],axis=-1).reshape(-1,2,2)
 M=.25; m=30/1047.35; pl=15.
 A=pl*m*(P/(M+m))**(2/3)
 R=rot(rng.uniform(0,6.283,N));R[:,:,1]*=rng.uniform(-1,1,N)[:,None]
 B=A*(R@rot(rng.uniform(0,6.283,N))).reshape(N,4)
 d=design([P])[0]@np.c_[np.zeros((N,4)),np.full(N,pl),B].T
 noise=np.vstack([rng.normal(size=d[:-2].shape),np.random.default_rng(P).normal(size=(2,N))])
 for err in (0,3.,.7,.3):
  sl=slice(None) if err else slice(-4)
  sig=np.r_[np.full(55,.35),err,err,err,err][sl,None]
  Y=d[sl]/sig+noise[sl];D=design(p)[:,sl]/sig
  Q=np.linalg.qr(D,mode='reduced')[0]
  score=((Q.transpose(0,2,1)@Y)**2).sum(1)
  idx=score.argmax(0);phat=p[idx]
  good=score>=score.max(0)-3.84
  lo=p[good.argmax(0)];hi=p[-1-good[::-1].argmax(0)]
  b=(np.linalg.pinv(D[idx])@Y.T[:,:,None])[:,:,0]
  amp=np.linalg.svd(b[:,5:].reshape(-1,2,2),compute_uv=False)[:,0]
  z=amp/b[:,4]/phat**(2/3);mh=z*M**(2/3)
  for _ in range(25):mh=z*(M+mh)**(2/3)
  out.append([P,err,A,np.median(abs(phat/P-1)),np.median(abs(mh/m-1)),np.mean((abs(phat/P-1)<.2)&(abs(mh/m-1)<.3)),np.mean((hi<100)&(lo>6)&(hi/lo<2))])
a=pd.DataFrame(out,columns='P_year Euclid_mas_zero_means_Gaia_only alpha_mas median_abs_P_frac median_abs_mass_frac joint_hit tight_profile'.split())
print(a.to_string(index=False));a.to_csv('two_epochs.csv',index=False)
