from combine import *
import ctypes as ct,math as ma,dynesty,sys
fn=ct.CDLL('./engine.so').run;fn.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p];fn.restype=None
rows=[];times=[];chi0=0
for k,(ts,H,y,err) in enumerate([(tr,R,rv,rerr),(tg,G,g,sg),(tt,B,dt,s)]):
 key=idg if k==1 else np.arange(len(ts))
 _,idx=np.unique(key,return_inverse=True)
 ts1=np.bincount(idx,weights=ts)/np.bincount(idx)
 Q=np.linalg.qr(H/err[:,None])[0]
 y=y/err;y=y-Q@(Q.T@y);chi0+=y@y
 a=np.zeros((len(y),19));a[:,:4]=np.c_[idx+len(times),idx*0+k,1/err,y]
 if k==1:a[:,4:6]=np.c_[east,north]
 a[:,6:6+Q.shape[1]]=Q
 rows.extend(a);times.extend(ts1)
times=np.array(times);rows=np.array(rows);out=np.zeros(5)
args=times.ctypes.data,len(times),rows.ctypes.data,len(rows),out.ctypes.data
def stats(p):
 fn(p.ctypes.data,*args)
 a,b,d,y,z=out.tolist();det=a*d-b*b
 x=(d*y-b*z)/det;w=(a*z-b*y)/det
 return chi0-x*y-w*z,x,w,d/det,-b/det,a/det,det
def logl(p):
 c,x,w,xx,xw,ww,det=stats(p)
 return -.5*c-.5*ma.log(det)-ma.log(x*x+w*w+xx+ww+1e-16)
def prior(u):
 return u*[ma.log(1000/8),.95,2*ma.pi,1.99998,2*ma.pi]+[ma.log(8),0,0,-.99999,0]
if __name__=='__main__':
 seed=int(sys.argv[1]);nl=int(sys.argv[2])
 rng=np.random.default_rng(seed)
 sam=dynesty.NestedSampler(logl,prior,5,nlive=nl,rstate=rng,bound='multi',sample='rwalk',walks=22,periodic=[2,4])
 sam.run_nested(dlogz=.08,print_progress=False)
 r=sam.results
 print(mode,r.ncall.sum(),r.logz[-1],r.logzerr[-1],flush=True)
 result=[]
 for p,lw in zip(r.samples,r.logwt-r.logz[-1]):
  c,x,w,xx,xw,ww,det=stats(p)
  v=rng.multivariate_normal([x,w],[[xx,xw],[xw,ww]],size=10)
  lp,e,M,ci,o=p;per=ma.exp(lp);si=ma.sqrt(1-ci**2)
  for h1,h2 in v:
   rho=ma.hypot(h1,h2);f=rho/si/per**(2/3);star=rng.normal(1.51,.045)
   m=f*star**(2/3)
   m=max(m,f**3+2*star)
   for i in range(12):m-=(m-f*(m+star)**(2/3))/(1-2*f/3/(m+star)**(1/3))
   weight=ma.exp(lw)*(x*x+w*w+xx+ww)/rho**2/(1-2*m/(3*(star+m)))
   result.append([weight,m*1047.35,ma.degrees(ma.acos(ci)),per,e,((m+star)*per**2)**(1/3),m*si*1047.35,M,ma.atan2(h2,h1),o,star,c])
 np.save(mode+str(seed),result)
