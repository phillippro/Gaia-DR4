import os,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import least_squares
A=Path.cwd();root=Path('wide').resolve()
cf=pd.read_csv('rvs.csv')
os.chdir(root/'sed'); ns={}; exec(Path('analysis.py').read_text().split("def run(")[0],ns);os.chdir(A)
for key in 'primary secondary dy ta y sa ca pf inst vr dv orbit mobs sig'.split():globals()[key]=ns[key]
ns['tall']=np.r_[ns['tall'],cf.bjd-2457400]
dy=np.hypot(dy,.0153736981859641)
dt=(ta-2457936.875)/365.25;X=np.c_[sa,ca,sa*dt,ca*dt]
def getB(H):
 b=np.ones_like(H)*.65
 for _ in range(8):b-=(b**3+H*b-H)/(3*b**2+H)
 return b
def photos(T1,R1,T2,R2,E,pi,n=1):
 a=primary(np.stack(np.broadcast_arrays(T1,E),axis=-1))*np.atleast_1d(R1)[:,None]**2
 b=secondary(np.stack(np.broadcast_arrays(T2,E),axis=-1))*np.atleast_1d(R2)[:,None]**2*n
 flux=(a+b)*np.atleast_1d(pi*2.25461e-11)[:,None]**2
 return b[:,0]/a[:,0],-2.5*np.log10(flux[:,:6]),flux[:,-1]*3631e6
