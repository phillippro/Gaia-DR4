import numpy as np,pandas as pd
from scipy.optimize import minimize_scalar,differential_evolution
d=pd.read_parquet('epoch_astrometry.parquet')
ix,j=np.where(np.array(d.used_by_agis_al.tolist())==True)
def col(k):
 a=d[k].to_numpy()
 return np.array(a.tolist())[ix,j].astype(float) if isinstance(a[0],np.ndarray) else a[ix].astype(float)
t=(col('obs_time_tcb')+col('obs_time_bary_corr'))/31557600e9-7.5
s=np.sin(np.radians(col('scan_pos_angle')));c=np.cos(np.radians(col('scan_pos_angle')))
y=col('centroid_pos_al');err=col('centroid_pos_error_al')
A=np.array([s,c,s*t,c*t,col('parallax_factor_al'),col('colour_factor_al')]).T
g=np.unique(ix,return_inverse=True)[1];n=g.max()+1
print(len(t),n,t.min(),t.max(),err.min(),err.max())
def orb(m):
 M=t*2*np.pi/2.94+m
 E=M+.85*np.sin(M)
 for _ in range(10):E-=(E-.863*np.sin(E)-M)/(1-.863*np.cos(E))
 x= np.cos(E)-.863;z=np.sqrt(1-.863**2)*np.sin(E)
 return np.array([x*s,z*s,x*c,z*c]).T
def ls(B,h):
 w=1/(err**2+h*h)
 b=np.linalg.solve((B.T*w)@B,B.T@(w*y))
 r=y-B@b
 return .5*np.sum(w*r*r+np.log(2*np.pi/w)),b,np.mean(r*r)**.5
def fit(B):
 h=minimize_scalar(lambda h:ls(B,h)[0],bounds=(0,1),method='bounded').x
 return h,*ls(B,h)
for B in (A[:,:5],A):
 print(fit(B))
def test(B):
 h0,L0,b0,r0=fit(B)
 grid=np.arange(720)*np.pi/360
 vals=[fit(np.c_[B,orb(m)])[1] for m in grid]
 m=grid[np.argmin(vals)]
 m=minimize_scalar(lambda m:fit(np.c_[B,orb(m)])[1],bounds=(m-.009,m+.009),method='bounded').x
 h,L,b,r=fit(np.c_[B,orb(m)])
 sv=np.linalg.svd(b[-4:].reshape(2,2),compute_uv=False)
 print('M0',h0,L0,b0,r0,'M1',h,L,b,r,'phase',np.degrees(m),'sv',sv,'2dll',2*(L0-L),'dbic',5*np.log(len(y))+2*(L-L0))
 def fixed(v):
  m,u,a,q,h=v
  U=np.array([np.cos(u),np.sin(u)])
  V=np.array([np.cos(a),np.sin(a)])
  C=np.hypot(.0845,q)*np.outer(U,V)+q*np.outer([-U[1],U[0]],[-V[1],V[0]])
  D=B.copy();D[:,4]+=orb(m)@C.ravel()
  return ls(D,h)
 for seed in [1,2,3]:
  z=differential_evolution(lambda v:fixed(v)[0],[(0,2*np.pi),(-np.pi,2*np.pi),(-np.pi,2*np.pi),(-.15,.15),(0,1)],seed=seed,popsize=24,tol=1e-8)
  print('Timing',z.x,fixed(z.x),'2dll',2*(z.fun-L),'vs0',2*(z.fun-L0))
 # Transit wild bootstrap, fixed null jitter, re-search phase in each realization
 rng=np.random.default_rng(1234)
 W=1/np.hypot(err,h0)
 Q=np.linalg.qr(B*W[:,None])[0]
 R=(y-B@b0)*W
 S=np.zeros((len(y),n));S[np.arange(len(y)),g]=R
 signs=rng.choice([-1.,1.],size=(n,5000));mx=np.zeros(5000);obs=0
 for m in grid[::2]:
  O=orb(m)*W[:,None];F=np.linalg.qr(O-Q@(Q.T@O))[0]
  mx=np.maximum(mx,np.sum(((F.T@S)@signs)**2,axis=0));obs=max(obs,np.sum((F.T@R)**2))
 print('wild',obs,(1+sum(mx>=obs))/5001,np.percentile(mx,[90,95,99]))
test(A[:,:5]);test(A)
def avg(x):
 return np.bincount(g,x/err**2)/np.bincount(g,1/err**2)
A=np.array([avg(x) for x in A.T]).T
t,s,c,y=map(avg,[t,s,c,y]);err=1/np.sqrt(np.bincount(g,1/err**2));g=np.arange(n)
test(A)
