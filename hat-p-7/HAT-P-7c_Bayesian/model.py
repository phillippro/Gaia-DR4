from data import *
from scipy.optimize import least_squares
def project(X,y,err):
 Q=np.linalg.qr(X/err[:,None])[0]
 def f(v):
  u=(y-v)/err
  return u-Q@(Q.T@u)
 return f
def setup(quad=False,floor=0,exact=False):
 global ga,ra,ta,time,gi,ti
 ga=project(G,g,np.hypot(sg,floor*np.sqrt(np.bincount(idg)[idg])))
 ra=project(R[:,:5],rv,np.hypot(sr,np.array([5,10,9,40])[j]))
 ta=project(B if quad else B[:,:2],dt,s)
 def compress(x,key):
  _,ix=np.unique(key,return_inverse=True)
  return np.bincount(ix,weights=x)/np.bincount(ix),ix
 x,gi=compress(tg,idg);z,ti=compress(tt,tt if exact else np.round(tt,2))
 time=np.r_[tr,x,z]
setup()
def orbit(q):
 lp,lm,e,M,w,ci,o=q
 p=np.exp(lp);m=np.exp(lm)/1047.35
 a=m*(p/(1.5+m))**(2/3)
 n=2*np.pi/p;L=M+n*time;E=L+e*np.sin(L)
 for k in range(7):E-=(E-e*np.sin(E)-L)/(1-e*np.cos(E))
 C=np.cos(E);S=np.sin(E);b=np.sqrt(1-e*e);si=np.sqrt(1-ci*ci)
 sw,cw=np.sin(w),np.cos(w);so,co=np.sin(o),np.cos(o)
 X=a*((C-e)*cw-b*S*sw);Y=a*((C-e)*sw+b*S*cw)
 v=4740.47*a*n*si*(b*C*cw-S*sw)/(1-e*C)
 al=2.975*((east*so+north*co)*X[len(tr)+gi]+ci*(east*co-north*so)*Y[len(tr)+gi])
 return v[:len(tr)],al,499.005*si*Y[len(tr)+gi.max()+1+ti]
def res(q):
 v,al,delay=orbit(q)
 return np.concatenate([ra(v),ga(al),ta(delay)])
lo=np.array([np.log(8),np.log(2),0,-100,-100,-.99999,-100])
hi=np.array([np.log(500),np.log(500),.93,100,100,.99999,100])
def opt(q,i=None,val=None):
 mask=np.arange(7)!=i
 q=np.array(q,float)
 if i is not None:q[i]=val
 def f(a):
  q[mask]=a
  return res(q)
 r=least_squares(f,q[mask],bounds=(lo[mask],hi[mask]),ftol=2e-8,max_nfev=220)
 q[mask]=r.x
 return np.r_[2*r.cost,q]
def show(r):
 c,p,m,e,M,w,u,o=r
 return np.round([c,np.exp(p),np.exp(m),e,M%(2*np.pi),w%(2*np.pi),np.degrees(np.arccos(u)),o%(2*np.pi)],4)
if __name__=='__main__':
 rng=np.random.default_rng(77)
 for k in range(90):
  a=opt([rng.uniform(2.6,5),rng.uniform(3,5),rng.uniform(.01,.7),*rng.uniform(0,6,2),rng.uniform(-.9,.9),rng.uniform(0,6)])
  print(*a,flush=True)
