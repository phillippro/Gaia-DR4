import numpy as np,pandas as pd
from astropy.table import Table
from scipy.stats import f
from scipy.optimize import differential_evolution,minimize_scalar,brentq
d=Table.read('GD66.xml',format='votable')
i,j=np.where(np.array(list(d['used_by_agis_al']),dtype=bool))
def col(k):
 a=np.array(list(d[k]),float)
 return a[i,j] if a.ndim==2 else a[i]
t=(col('obs_time_tcb')+col('obs_time_bary_corr'))/31557600e9-7.5
s=np.sin(np.deg2rad(col('scan_pos_angle')));c=np.cos(np.deg2rad(col('scan_pos_angle')))
y=col('centroid_pos_al');err=col('centroid_pos_error_al')
A=np.array([s,c,s*t,c*t,col('parallax_factor_al'),col('colour_factor_al')]).T
g=np.unique(i,return_inverse=True)[1];n=g.max()+1
print(len(t),n,t.min(),t.max(),err.min(),err.max())
def avg(x):return np.bincount(g,x/err**2)/np.bincount(g,1/err**2)
def group(X):return np.stack([avg(x) for x in X.T],axis=1)
def orbit(p):
 a=t*2*np.pi/p
 return np.array([s*np.cos(a),s*np.sin(a),c*np.cos(a),c*np.sin(a)]).T
T=avg(t);B=group(A);Y=avg(y);E=1/np.sqrt(np.bincount(g,1/err**2))
import sys
from scipy.special import logsumexp
fac=int(sys.argv[1]) if len(sys.argv)>1 else 1
wt=int(sys.argv[2]) if len(sys.argv)>2 else 0
tag=str(fac)+str(wt)
w=1/E if wt else np.ones(n)
Q=np.linalg.qr(B*w[:,None])[0];R=np.eye(n)-Q@Q.T
r=R@(Y*w);r0=r@r
ci,cw=np.polynomial.legendre.leggauss(16*fac)
om=np.arange(48*fac)*2*np.pi/(48*fac)
u,h=np.meshgrid(om,ci);U=np.cos(u.ravel());V=np.sin(u.ravel());H=h.ravel()
scale=17.444660876/499.00478/np.sqrt(1-H**2)
W=np.repeat(cw/2/len(om),len(om))
P=np.arange(200*fac)*.025/fac+3+.0125/fac
amp=(np.arange(100*fac)+.5)*.1/fac
phi=(np.arange(96*fac)+.5)*2*np.pi/(96*fac)
a=amp[:,None,None]
def prep(label,degree):
 time,y1,dy=pd.read_csv(label+'.csv').values.T
 x=time-2008; X=np.array([x**k for k in range(degree+1)]).T
 j=np.geomspace(.03,10,36*fac);v=dy[None,:]**2+j[:,None]**2
 G=X.T@(X[None,:,:]/v[:,:,None]);C=np.linalg.inv(G)
 base=-.5*(np.log(v).sum(1)+np.linalg.slogdet(G)[1])
 base[[0,-1]]-=np.log(2)
 M=np.eye(len(x))[None,:,:]/v[:,:,None]-(X@C@X.T)/v[:,:,None]/v[:,None,:]
 def ll(p):
  D=np.column_stack([y1,np.sin(x*2*np.pi/p),np.cos(x*2*np.pi/p)])
  m=D.T@M@D
  z=amp[:,None]*np.cos(phi);l=amp[:,None]*np.sin(phi)
  k=np.array([np.ones_like(z),-2*z,-2*l,z*z,2*z*l,l*l]).reshape(6,-1)
  return logsumexp(base[:,None]-.5*(m[:,[0,0,0,1,1,2],[0,1,2,1,2,2]]@k),axis=0).reshape(z.shape)
 return ll
labels=['M09lin','D13lin','D13quad','M09quad']
funcs=[prep(k[:3],1 if k.endswith('lin') else 2) for k in labels]
def gaia(p):
 Z=R@(group(orbit(p))*w[:,None])
 th=phi[:,None]+9.5*2*np.pi/p
 c0=np.cos(th);s0=np.sin(th)
 b=np.stack([U*c0-V*H*s0,-U*s0-V*H*c0,V*c0+U*H*s0,-V*s0+U*H*c0],axis=2)*scale[None,:,None]
 z=b@(Z.T@r);v=np.sum((b@(Z.T@Z))*b,axis=2)
 return np.array([((1+(aa/r0)*(aa*v-2*z))**(-21.5))@W for aa in amp])
out=[];ga=[]
for p in [*P,4.5,5.69]:
 out.append([f(p) for f in funcs]);ga.append(gaia(p))
np.savez('raw'+tag+'.npz',logt=out,bf=ga,p=P,a=amp,phi=phi)
