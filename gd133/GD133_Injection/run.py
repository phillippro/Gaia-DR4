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
from scipy.stats import f
def avg(v):
 return np.bincount(g,v/err**2)/np.bincount(g,1/err**2)
A=np.array([avg(x) for x in A.T]).T
t,s,c,y=map(avg,[t,s,c,y])
Q=np.linalg.qr(A)[0];R=np.eye(n)-Q@Q.T
r=R@y
P=np.unique(np.r_[np.round(np.geomspace(.3,10,33),3),.5,.9,.95,.98,.99,1.,1.01,1.02,1.05,1.1,1.5,2,2.94,3,4,5,7,8])
ecc=[0,.3,.6,.863,.95]
def basis(p,e,m):
 M=2*np.pi*t/p+np.asarray(m)[:,None];E=M+.85*e*np.sign(np.sin(M))
 for _ in range(10):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 assert abs(E-e*np.sin(E)-M).max()<1e-9
 x=np.cos(E)-e;z=np.sqrt(1-e**2)*np.sin(E)
 return np.stack([x*s,z*s,x*c,z*c],axis=2)
def mass(a):
 k=a/26.178680986/p**(2/3)
 v=k*(.61)**(2/3)
 for _ in range(35):v=k*(.61+v)**(2/3)
 return v*1047.35
def angle(v):
 m=v/1047.35
 return 26.178680986*p**(2/3)*m/(.61+m)**(2/3)
freq=np.unique(np.r_[np.linspace(.1,1/.3,136),1/P])
templates=[];meta=[]
for e,l in zip(ecc,[1,5,8,12,16]):
 for nu in freq:
  m=np.arange(l)*2*np.pi/l
  templates.append(np.linalg.qr(R@basis(1/nu,e,m))[0].transpose(0,2,1))
  meta.extend([(1/nu,e,v) for v in m])
H=np.ascontiguousarray(np.concatenate(templates).reshape(-1,n),dtype='f')
print('templates',len(meta),len(P))
rng=np.random.default_rng(133)
def noise(N):
 return rng.choice([-1.,1.],size=(N,n))*(r/np.sqrt(R.diagonal()))
def score(v):
 u=np.asarray(v,dtype='f')@H.T
 return np.einsum('ijk,ijk->ij',u.reshape(len(v),-1,4),u.reshape(len(v),-1,4))
obs=score(r[None,:])[0]
null=np.concatenate([score(noise(250)).max(1) for _ in range(80)])
thr=np.quantile(null,.99)
print('obs',obs.max(),meta[obs.argmax()],'threshold',thr,'p',(1+sum(null>=obs.max()))/20001)
np.savetxt('null_cal.txt',null)
pd.DataFrame(meta,columns=['P','e','M_rad']).assign(score=obs).to_csv('fullscan.csv',index=False)
N=1024
u,v,m=rng.uniform(0,2*np.pi,(3,N));q=rng.uniform(-1,1,N)
U=np.array([np.cos(u),np.sin(u)]).T;V=np.array([np.cos(v),np.sin(v)]).T
C=(U[:,:,None]*V[:,None,:]+q[:,None,None]*np.roll(U,1,axis=1)[:,:,None]*np.roll(V,1,axis=1)[:,None,:]*np.array([[1,-1],[-1,1]])).reshape(N,4)
# Reuse noise and orientations across grid points to reduce curve-to-curve noise.
noise0=noise(N)
Y=(noise0.astype('f')@H.T).reshape(N,-1,4)
D=thr-np.einsum('ijk,ijk->ij',Y,Y)
def crossings(S):
 out=[]
 for lo in range(0,N,128):
  sl=slice(lo,lo+128)
  X=(S[sl].astype('f')@H.T).reshape(128,-1,4)
  a=np.einsum('ijk,ijk->ij',X,X)
  b=np.einsum('ijk,ijk->ij',X,Y[sl])
  hi=(np.sqrt(np.maximum(0,b*b+a*D[sl]))-b)/np.maximum(a,1e-30)
  out.extend(np.where(D[sl]<=0,0,hi).min(1))
 return np.array(out,dtype=float)
def limit(p,e):
 M=np.arange(3600 if e else 1)*np.pi/1800
 Z=R@basis(p,e,M)
 L,w,Vh=np.linalg.svd(Z,full_matrices=False)
 proj=L.transpose(0,2,1)@r
 b=Vh.transpose(0,2,1)@(proj/w)[:,:,None]
 norm=np.linalg.svd(b.reshape(-1,2,2),compute_uv=False)[:,0]
 se=np.sqrt((r@r-(proj**2).sum(1))/54)/w[:,-1]
 return [(norm+np.sqrt(4*f.ppf(level,4,54))*se).max() for level in [.95,.99]]
rows=[]
periods=np.array(meta)[:,0]
for e in ecc:
 for p in P:
  S=np.einsum('ijk,ik->ij',basis(p,e,m),C)
  a=crossings(S)
  mm=mass(a)
  x,y99=limit(p,e)
  row=dict(P_yr=p,e=e,M50=np.quantile(mm,.5),M90=np.quantile(mm,.9),M95=np.quantile(mm,.95),M90_lo=np.sort(mm)[902],M90_hi=np.sort(mm)[940],upper95=mass(x),upper99=mass(y99),alpha95_mas=x,alpha99_mas=y99,detect32=np.mean(mm<=32))
  for label,amp in [("M90",angle(row["M90"])),("32",angle(32.))]:
   z=score(noise0+S*amp)
   row["match"+label]=np.mean((z.max(1)>thr)&(abs(periods[z.argmax(1)]/p-1)<=.1))
  rows.append(row)
  if p==2.94:
   print(row)
   if e==.863:
    print('fixed timing recovered',np.mean(score(noise0+S*(.0845*26.17868/np.sqrt(1-q*q))[:,None]).max(1)>thr))
    for mult in [.5,1.,2.]:
     amp=np.quantile(a,.9)*mult
     print('direct check',amp,np.mean(score(noise0+S*amp).max(1)>thr),np.mean(a<amp))
 pd.DataFrame(rows).to_csv('grid.csv',index=False)
 print('done',e)
