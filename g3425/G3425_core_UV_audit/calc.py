import os
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
root=Path('/tmp/gposter')
os.chdir(root/'wide/sed');exec(Path('analysis.py').read_text().split('def run(')[0]);q=lambda x:np.round(np.quantile(x,[.16,.5,.84]),4)
for path in [Path("/tmp/gposter"),Path("/tmp/gposter")/'wide']:
 P,K,e,o,l,i,N,pi,aj,rj,T,R,lg,E,z,f,T2=np.vstack([np.load(a).reshape(-1,17) for a in sorted(path.glob('chain*.npy'))]).T
 m1=10**lg/27420*R**2
 fm=1.036149e-7*P*K**3*(1-e**2)**1.5
 h=fm/(np.sin(i)**3*m1);B=np.full(len(P),.65)
 for _ in range(8):B-=(B**3+h*B-h)/(3*B**2+h)
 m2=m1*B/(1-B);k2=K*m1/m2
 pri=primary(np.c_[T,E])*(R*pi*2.25461e-11)[:,None]**2;sec=secondary(np.c_[T2,E]);uv=(pri[:,-1]+f*pri[:,0]*sec[:,-1]/sec[:,0])*3631e6
 print(path,'lg/M1/M2/k2/fmass',*[q(a) for a in [lg,m1,m2,k2,fm]],'uv',q(uv),'mag',q(-2.5*np.log10(uv/3631e6)),'p_above_mean/upper',np.mean(uv>14.12),np.mean(uv>14.12+1.645*2.38))
for mass in [1.63,1.70]:
 mm=brentq(lambda m:m**3*.983**3/(mass+m)**2-1.078,1,6);print(mass,mm,22.83*mass/mm)
