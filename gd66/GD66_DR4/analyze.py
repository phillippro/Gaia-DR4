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
for X,z,w in [(A,y,1/err),(B,Y,1/E),(B,Y,np.ones(n))]:
 beta=np.linalg.lstsq(X*w[:,None],z*w,rcond=None)[0]
 print(beta,np.std(z-X@beta))
plx=17.444660876
def angle(p,m):return plx*p**(2/3)*(m/1047.35)/(.64+m/1047.35)**(2/3)
def mass(p,a):return brentq(lambda m:angle(p,m)-a,0,1000)
def stats(p,weight=False):
 w=1/E if weight else np.ones(n)
 X=B*w[:,None];O=group(orbit(p))*w[:,None];z=Y*w
 Q=np.linalg.qr(X)[0];Z=O-Q@(Q.T@O);r=z-Q@(Q.T@z)
 b=np.linalg.lstsq(Z,r,rcond=None)[0];r1=r-Z@b
 df=n-10;var=r1@r1/df
 sv=np.linalg.svd(b.reshape(2,2),compute_uv=False)
 F=(r@r-r1@r1)/4/var
 u=sv[0]+np.sqrt(4*f.ppf(.95,4,df)*var)/np.linalg.svd(Z,compute_uv=False)[-1]
 return locals()
for p in [4.5,5.39,5.69,5.99]:
 a=stats(p);print(p,a['sv'],a['F'],f.sf(a['F'],4,n-10),a['u'],mass(p,a['u']),angle(p,2.36))
from scipy.stats import ncf
def design(v):
 a,h,q=v
 U=np.array([np.cos(a),np.sin(a)]);V=np.array([np.cos(h),np.sin(h)])
 return (np.hypot(1,q)*np.outer(U,V)+q*np.outer([-U[1],U[0]],[-V[1],V[0]])).ravel()
def test(p,k,weight=False):
 a=stats(p,weight);Z=a['Z'];b=a['b'];r=a['r'];df=a['df'];var=a['var'];w=a['w']
 def obj(v):
  delta=Z@(design(v)*k-b)
  return delta@delta
 z=differential_evolution(obj,[(-np.pi,np.pi)]*2+[(-4,4)],seed=344,tol=1e-9)
 om=design(z.x)*k
 delta=z.fun/var
 print('fit',p,k,weight,'q',z.x[-1],'rms',*[np.mean((x/w)**2)**.5 for x in (r,a['r1'],r-Z@om)],'dchi',delta,'p4',f.sf(delta/4,4,df),'p1',f.sf(delta,1,df))
for p,k in [(4.5,plx*3.8/499.00478),(5.69,angle(5.69,2.36)),(5.69,plx*5/499.00478)]:
 for w in [False,True]:test(p,k,w)
def trial():
 rng=np.random.default_rng(66);N=20000
 P=1/np.unique(np.r_[np.linspace(.1,1/.3,501),1/4.5,1/5.69])
 Q=np.linalg.qr(B)[0];R=np.eye(n)-Q@Q.T
 H=np.vstack([np.linalg.qr(R@group(orbit(p)))[0].T for p in P])
 def scan(y):
  u=(y@H.T).reshape(len(y),-1,4)
  pow=np.einsum('ijk,ijk->ij',u,u)
  return pow.max(1),P[pow.argmax(1)]
 r=R@Y
 noise=(r/np.sqrt(np.diag(R)))*rng.choice([-1,1],(N,n))
 def peaks(y):return np.hstack([np.array(scan(b)) for b in np.array_split(y,40)])
 null=peaks(noise)[0];cut=np.quantile(null,.99);o,pmax=scan(r[None,:])
 print('blind',cut,o,pmax,(1+sum(null>=o[0]))/(N+1))
 rows=[]
 a,h=rng.uniform(-np.pi,np.pi,(2,N));ci=rng.uniform(-1,1,N)
 for p,k in [(4.5,plx*3.8/499.00478),(5.69,angle(5.69,2.36)),(5.69,plx*5/499.00478)]:
  Z=stats(p)['Z'];Qz=np.linalg.qr(Z)[0]
  local=np.quantile(((noise@Qz)**2).sum(1),.99)
  for tag,q in [('edge',ci*0),('isotropic',ci/np.sqrt(1-ci**2))]:
   C=np.array([design(x) for x in zip(a,h,q)])*k
   ysim=noise+C@Z.T
   power,per=peaks(ysim)
   fix=((ysim@Qz)**2).sum(1)
   rec=dict(P=p,alpha_sini=k,orientation=tag,local=np.mean(fix>local),blind=np.mean(power>cut),match10=np.mean((power>cut)&(abs(per/p-1)<.1)),weaker_at_P=np.mean(fix<=np.sum((r@Qz)**2)))
   print(rec);rows.append(rec)
 pd.DataFrame(rows).to_csv('recovery.csv',index=False)
trial()
