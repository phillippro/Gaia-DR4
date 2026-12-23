"""Independent high precision velocities and sensitivity to epoch offsets."""
from pathlib import Path
from functools import lru_cache
import csv
import numpy as np
ROOT=Path(__file__).resolve().parent
@lru_cache(None)
def data(hip):
 with (ROOT/'rvsearch/extra_rv.csv').open() as f:
  rv=[r for r in csv.DictReader(f) if int(r['hip'])==hip]
 with (ROOT.parent/'results/priority_rv.csv').open() as f:
  p=next(r for r in csv.DictReader(f) if int(r['hip'])==hip)
 jd,v,s=np.array([[float(r[c]) for c in ['jd','rv','err']] for r in rv]).T
 t=(jd-2457936.875)/365.25
 v=(v-t*float(p['dvdt']))*1000
 labels=np.array(['E' if r['inst']=='ELODIE' else ('S+' if float(r['jd'])>2455700 else 'S') for r in rv])
 return t,v,s*1000,labels
def velocity(b,t):
 # b is [draw, planet, (P,e,M0,cos i,node,omega,a0_au,K_kms)]
 p,e,m,_,_,om,_,K=np.moveaxis(b,-1,0)[:,:,:,None]
 M=(2*np.pi*t/p+m+np.pi)%(2*np.pi)-np.pi
 E=M+np.sign(M)*.85*e
 for i in range(10):
  d=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
  E-=d
  if np.max(abs(d))<1e-12:break
 return (1000*K*((1-e*e)*np.cos(E)*np.cos(om)-np.sqrt(1-e*e)*np.sin(E)*np.sin(om))/(1-e*np.cos(E))).sum(1)
@lru_cache(None)
def whiten(hip,mode):
 t,v,s,label=data(hip)
 err=np.hypot(s,10. if mode=='jitter' else 6.)
 post=label=='S+';el=label=='E'
 if mode=='free':
  groups=label
 else:
  groups=np.zeros(len(t))
  v=v.copy()
  if hip==62350:
   v[post]-=8.;v[el]+=58.
   err[post]=np.hypot(err[post],25.2)
   err[el]=np.hypot(err[el],43.7)
  elif hip==70253:
   v[el]+=62.
   err[el]=np.hypot(err[el],47.4)
  if mode=='sophie':groups=el
 z=np.column_stack([np.array(groups==k,float)/err for k in np.unique(groups)])
 Q=np.linalg.qr(z,mode='complete')[0][:,z.shape[1]:]
 return v,Q/err[:,None]
def assess(hip,b,mode='cal',vel=None):
 if hip not in (62350,70253) or mode=='none':return np.zeros(len(b))
 v,L=whiten(hip,mode)
 if vel is None:vel=velocity(b,data(hip)[0])
 d=(v-vel)@L
 null=np.sum((v@L)**2)
 return -.5*(np.sum(d*d,1)-null)
