import numpy as np, pandas as pd,os
from scipy.ndimage import gaussian_filter1d,percentile_filter
from scipy.signal import fftconvolve
from scipy.stats import qmc
from scipy.optimize import nnls
from pathlib import Path
from itertools import product
import ctypes
C=299792.458
a=np.load('blocks.npz');idx=a['ind'];bands=a['band'];grid=a['grid'];wave=a['wave'];Q=a['Q'];Y=a['R'];times=a['t'];outer=a['outer'];frac=a['f']/(1+a['f'])
nseg=len(idx);sc=pd.read_csv('scenarios.csv')
velocity=np.arange(-196,197,4);nv=len(velocity);search_spin=[0,25,50,100,150,200,250]
inj_spin=[0,10,25,35,50,75,100,150,200,250]
per=[2,3,5,7,10,15,20,30,45,60,80]
incs=[0,15,30,45,60,75,90]
def track(s,p,i,phase):
 d=sc.iloc[s]
 k=2*np.pi*149597870.7/86400*(d.m2/365.25**2)**(1/3)*d.m_dark/d.m2*p**(-1/3)*np.sin(np.deg2rad(i))
 return outer[s]+k[:,None]*np.sin(2*np.pi*((times-times[2])/p[:,None]+phase[:,None]))
def bank():
 g=np.array(list(product(per,incs,np.arange(24)/24)))
 # uniform in frequency and log period, isotropic inclinations
 u=qmc.Sobol(3,scramble=True,seed=534).random_base2(15)
 p=2*40**u[:,0];p[::2]=1/(1/80+u[::2,0]*(1/2-1/80))
 b=np.vstack([g,np.c_[p,np.rad2deg(np.arccos(u[:,1])),u[:,2]]])
 return b
def project(X):
 return X-(X@Q)@Q.transpose(0,2,1)
def sample_temp(file):
 f=np.load(file);w=f['w'];w=w/(1+2.735182e-4+131.4182/w**2+2.76249e8/w**4)
 g=np.interp(wave,w,f['y'])
 return g/gaussian_filter1d(percentile_filter(g,size=721,percentile=98),160)-1
def templates(s,vrot,variant):
 t=[6500,7000][s]
 if variant=='cool':t-=100
 fn=f'{t}_4.00_-0.0.npz'
 if variant=='weak':fn=f'{t}_4.00_-0.5.npz'
 if variant=='gravity':fn=f'{t}_4.50_-0.0.npz'
 spec=sample_temp(fn);lst=[]
 for v in vrot:
  if v>0:
   vv=np.arange(-v,v+1);u=1-(vv/v)**2;k=.8*u**.5+.3*np.pi*u
   yy=fftconvolve(spec,k/k.sum(),mode='same')
  else:yy=spec
  yy=gaussian_filter1d(yy,6.)
  # local G-to-optical ratio fixed within each window
  xx=yy[idx[:,None,:]-velocity[None,:,None]]*frac[s,idx].mean(axis=1)[:,None,None]
  lst.append(project(xx).astype('f'))
 return np.concatenate(lst,axis=1)
def weights(noc=False):
 ws=[]
 for l in range(3):
  ix=np.where(a['E'][bands==l].mean(axis=0)<1)[0];R=Y[bands==l]
  mat=[];chi=[]
  for i in ix:
   for j in ix[ix<i]:
    mat.append((ix==i)*1.+(ix==j));chi.append(np.median(np.var(R[:,i]-R[:,j],axis=-1)))
  z=nnls(np.array(mat),np.array(chi))[0];w=np.zeros(6);w[ix]=1/np.maximum(z,.009**2)
  if noc:w[0]=0.
  if not noc:print('errors',l,np.round(z**.5,5))
  ws.append(np.diag(w)-np.outer(w,w)/w.sum())
 return np.array(ws)
def makemats():
 D=np.concatenate([templates(s,search_spin,'std') for s in (0,1)],axis=1);n=D.shape[1]
 for l in range(3):
  M=D[bands==l].transpose(1,0,2).reshape(n,-1)
  np.save(f'gram{l}.npy',M@M.T)
 for variant in ['std','weak','cool','gravity']:
  for s in [0,1]:
   J=templates(s,inj_spin,variant);product=[]
   for l in range(3):
    M=D[bands==l].transpose(1,0,2).reshape(n,-1)
    T=J[bands==l].transpose(1,0,2).reshape(nv*len(inj_spin),-1)
    product.append(T@M.T)
   np.save(f'prod{s}_{variant}.npy',np.stack(product))
  print('done',variant,flush=True)
 np.save('dots.npy',Y@D.transpose(0,2,1))
def setup(noc=False):
 W=weights(noc);orig=W[bands]@np.load('dots.npy');b=bank()
 X=[];G=[];gram=[np.load('gram%d.npy'%j,mmap_mode='r') for j in range(3)]
 for s in range(2):
  v=track(s,*b.T);vx=np.rint((v-velocity[0])/4).astype(int)
  assert vx.min()>=0 and vx.max()<nv
  ids=np.unique(vx,axis=0,return_index=True)[1];ids.sort()
  for j,rot in enumerate(search_spin):
   m=s*len(search_spin)+j;r=m*nv
   ids1=vx[ids];g=np.zeros(len(ids))
   for l in range(3):
    mat=gram[l][r:r+nv,r:r+nv]
    for i in range(6):
     for k in range(6):g+=W[l,i,k]*mat[ids1[:,i],ids1[:,k]]
   amp=np.sqrt(np.maximum(g,1.e-10));scale=1/np.maximum(amp,.20*np.median(amp))
   blk=sum(orig[:,i,r+ids1[:,i]] for i in range(6))*scale
   norm=np.sqrt(np.mean(np.sum(blk*blk,axis=0)))
   d=blk.sum(axis=0)/norm
   best=d.argmax();print('peak',noc,s,rot,round(d[best],2),np.round(b[ids[best]],3),np.round(v[ids[best]],1), 'scale',round(norm,2),flush=True)
   X.append(np.c_[np.full(len(ids),s),np.full(len(ids),rot),b[ids],v[ids],d,amp,scale/norm,np.full(len(ids),norm)])
   G.append(ids1+r)
 xp=np.vstack(X);xi=np.vstack(G).astype('i')
 np.savez(f'bank{int(noc)}.npz',rows=xp,ind=xi,raw=orig,W=W)
if __name__=='__main__':
 makemats();setup();setup(True)
