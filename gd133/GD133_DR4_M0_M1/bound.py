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
def avg(x):
 return np.bincount(g,x/err**2)/np.bincount(g,1/err**2)
A=np.array([avg(x) for x in A.T]).T
t,s,c,y=map(avg,[t,s,c,y]);err=1/np.sqrt(np.bincount(g,1/err**2));g=np.arange(n)
from scipy.stats import f
B=A
df=n-B.shape[1]-4
Q=np.linalg.qr(B)[0]
def upper(m,level):
 O=orb(m);Z=O-Q@(Q.T@O)
 b=np.linalg.lstsq(Z,y,rcond=None)[0]
 r=y-Q@(Q.T@y)-Z@b
 return np.linalg.norm(b.reshape(2,2),2)+np.sqrt(4*f.ppf(level,4,df)*(r@r)/df)/np.linalg.svd(Z,compute_uv=False)[-1]
for level in [.95,.99]:
 grid=np.linspace(0,2*np.pi,3601); vals=[upper(m,level) for m in grid];m=grid[np.argmax(vals)]
 print(level,-minimize_scalar(lambda x:-upper(x,level),bounds=(m-.002,m+.002),method='bounded').fun)
