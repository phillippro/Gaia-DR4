import numpy as np
from run import R,A
import glob
x=np.median(np.vstack([np.load(f) for f in glob.glob('b0_*.npy')]),0)
T,V,E,J=R.T;G=np.eye(6)[J.astype(int)]
C=np.diag(E**2+G@x[:6]**2)
for j,h in zip([0,1,5],x[6:9]):C+=h**2*np.outer(G[:,j],G[:,j])*np.exp(-abs(T[:,None]-T)/x[9])
W=np.linalg.inv(np.linalg.cholesky(C))
q=np.linalg.qr(W@np.c_[G,T])[0];W-=q@(q.T@W)
P=np.geomspace(730,10957,181)
def trig(t,p):
 z=2*np.pi*t/p
 return np.c_[np.cos(z),np.sin(z)]
def search(hip):
 rng=np.random.default_rng(897)
 a=A if hip else A[:-2]
 t,s,b,sig,v=a[:,:5].T;Q=np.linalg.qr(a[:,5:])[0]
 U=(np.eye(len(t))-Q@Q.T)/sig
 obs=np.r_[W@V,v-Q@(Q.T@v)]
 def design(p):
  F=trig(t,p)
  return W@trig(T,p),U@np.c_[s[:,None]*F,b[:,None]*F]
 def basis(p):
  m,n=design(p);D=np.zeros((len(obs),6));D[:len(T),:2]=m;D[len(T):,2:]=n
  return np.linalg.qr(D)[0].T
 L=np.vstack([basis(p) for p in P])
 def score(d):return ((L@d).reshape(len(P),6,-1)**2).sum(1)
 null=np.concatenate([score(rng.normal(size=(len(obs),500))).max(0) for _ in range(20)])
 thr=np.percentile(null,99);r=score(obs)[:,0]
 print(hip,'peak',P[r.argmax()],r.max(),thr,(null>=r.max()).mean(),flush=True)
 for years in [5,10,(5.2**3/.595)**.5,20,25]:
  p=years*365.25;n=2000
  i=rng.uniform(-1,1,n);l,o,w=rng.uniform(0,2*np.pi,(3,n))
  K=28.4329*years**(-1/3)*.595**(-2/3)
  for e in [0,.05,.3,.6,.8]:
   def kepler(times):
    m=times[:,None]*2*np.pi/p+l
    z=m+e*np.sin(m)
    for _ in range(10):z-=(z-e*np.sin(z)-m)/(1-e*np.cos(z))
    assert np.max(abs(z-e*np.sin(z)-m))<1e-8
    return np.cos(z),np.sin(z)
   f=np.sqrt(1-e**2);c,h=kepler(T)
   rv=K*np.sqrt(1-i*i)*(f*c*np.cos(w)-h*np.sin(w))/(1-e*c)
   c,h=kepler(t);u=(c-e)*np.cos(w)-f*h*np.sin(w);v1=((c-e)*np.sin(w)+f*h*np.cos(w))*i
   al=K*p*.0048155*(s[:,None]*(u*np.cos(o)-v1*np.sin(o))+b[:,None]*(u*np.sin(o)+v1*np.cos(o)))
   inj=np.vstack([W@rv,U@al])
   z=(L@inj).reshape(len(P),6,n);d=(L@obs).reshape(len(P),6,1)
   aa=(z*z).sum(1);bb=(2*z*d).sum(1)
   for mass in [.3,.5,1]:
    st=r[:,None]+mass*bb+mass**2*aa;det=st.max(0)>thr
    out.append([int(hip),years,e,mass,det.mean(),(det&(abs(P[st.argmax(0)]/p-1)<.25)).mean()])
out=[]
for hip in [True,False]:search(hip)
np.savetxt('eccentric.csv',out,delimiter=',',header='hip,year,e,Mj,detected,period_within25pct',comments='',fmt='%.6g')
