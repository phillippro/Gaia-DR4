import numpy as np,ctypes as ct,sys,emcee
from scipy.optimize import least_squares
from scipy.special import logsumexp
from numpy import pi,cos,sin,sqrt,log
num=4;A=np.loadtxt('a'+str(num));V=np.loadtxt('v'+str(num))
if 'norvs' in sys.argv: V=V[V[:,3]>0]
if 'allrv' in sys.argv:
 from astropy.table import Table
 from astropy.time import Time
 import glob
 t=Table.read(glob.glob('data/r608*')[0],format='votable');ok=np.isfinite(t['radial_velocity'].filled(np.nan)+t['radial_velocity_error'].filled(np.nan))&(t['radial_velocity_error'].filled(0)>0);t=t[ok];V=np.array([Time(t['obs_time_rv']+2455197.5,format='jd',scale='tcb').tdb.jd-2458000,t['radial_velocity'],t['radial_velocity_error'],np.zeros(len(t))]).T
t,th,pf,y,er,_=A.T
T=np.r_[t,V[:,0]];na=len(t)
lib=ct.CDLL('./orb.so');func=lib.calc;ptr=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
func.argtypes=[ct.c_int]*3+[ptr]*4+[ct.c_double]*2;func.restype=None
def orbit(q,d=0,r=0):
 q=np.ascontiguousarray(np.atleast_2d(q),dtype=float)
 z=np.empty((len(q),len(T),3));m=np.empty((len(q),5))
 func(len(T),len(q),num,T,q,z,m,d,r)
 return z,m
X=np.c_[sin(th),cos(th),t*sin(th)/365.25,t*cos(th)/365.25]
H=np.eye(4)/100**2
groups=[V[:,3]==j for j in np.unique(V[:,3])]
# normal priors for AL and RV offsets, prior sd 100 mas or mas/yr and 300 km/s
def like(q,d=0,r=0,res=False):
 z,meta=orbit(q,d,r)
 a=y-q[:,7,None]*(pf+z[:,:na,0]*sin(th)+z[:,:na,1]*cos(th))
 var=er**2+np.exp(2*q[:,9,None]);W=X.T[None,:,:]/var[:,None,:];F=W@X+H
 b=np.linalg.solve(F,W@a[:,:,None]);al=a-(X@b)[:,:,0]
 chi=(al**2/var).sum(1)+(b[:,:,0]**2).sum(1)/100**2
 L=chi+log(2*pi*var).sum(1)+np.linalg.slogdet(F)[1]+8*log(100.)
 R=V[:,1]-z[:,na:,2];out=[al/np.sqrt(var),b[:,:,0]/100]
 for g in groups:
  j=int(V[g,3][0]);v=V[g,2]**2+(np.exp(2*q[:,10,None]) if j==0 else (np.exp(2*q[:,11,None]) if num==22 or j==2 else 0.0))
  v=np.atleast_2d(v);f=(1/v).sum(1)+1/300**2;gam=(R[:,g]/v).sum(1)/f
  dr=(R[:,g]-gam[:,None])/sqrt(v)
  L+=np.sum(dr**2+log(2*pi*v),axis=1)+(gam/300)**2+log(f*300**2)
  out.extend([dr,gam[:,None]/300])
 if res:return np.hstack(out)
 return -L/2,meta
