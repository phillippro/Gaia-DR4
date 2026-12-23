"""Projected relative positions, east of north. Node and omega refer to primary, hence minus sign."""
import numpy as np
def companion(b,m,q,plx,epoch,inner=0.):
 p,e,phi,c,node,om=b[:,0,:6].T
 M=(phi+2*np.pi*(epoch-2017.5)/p+np.pi)%(2*np.pi)-np.pi
 E=M+.85*np.sign(M)*e
 for _ in range(12): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 u=np.cos(E)-e;v=np.sqrt(1-e**2)*np.sin(E)
 x=u*np.cos(om)-v*np.sin(om);y=(u*np.sin(om)+v*np.cos(om))*c
 a=-np.cbrt(m*(1+q+inner)*p*p)*plx
 return a*(x*np.sin(node)+y*np.cos(node)),a*(x*np.cos(node)-y*np.sin(node))
if __name__=='__main__':
 from pathlib import Path
 for f in sorted(Path('chains').glob('70253_*.npz')):
  d=np.load(f);E,N=companion(d['orbit'],d['M1'],d['q'],d['like'][:,2],2022.117,d['inner'])
  print(f.stem,np.percentile(np.hypot(E,N),[5,50,95,99.9]),np.percentile(np.degrees(np.arctan2(E,N))%360,[5,50,95]))
