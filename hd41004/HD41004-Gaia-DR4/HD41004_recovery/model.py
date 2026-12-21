import numpy as np,csv
I=[r['transit_id'] for r in csv.DictReader(open('emp_centroids.csv'))]
T,H,pf,C=np.loadtxt('emp_centroids.csv',delimiter=',',skiprows=1,usecols=[1,2,3,4]).T
y=np.loadtxt('image_q_centroids.csv')
s,d=np.sin(H),np.cos(H)
X=np.c_[s,d,pf,T*s,T*d,C,T*T*s,T*T*d,np.sin(3*H),np.cos(3*H)]
Q=np.eye(len(T))-X@np.linalg.pinv(X);df=len(y)-X.shape[1]
rv=np.vstack([np.load('rv3_%s.npz'%k)['a'] for k in [15,42]])
def axis(P,m):
 return 25.17*(P/365.25)**(2/3)*(m/1047.35)/(.70+m/1047.35)**(2/3)
def project(a):
 P,e,om,ph,K=a[:,:5].T
 return P*86400*K*np.sqrt(1-e*e)/(2*np.pi*149597870700)*25.17
def orbit(a,ci,node,alpha,t=T,h=H):
 P,e,om,ph=a[:,:4].T
 M=2*np.pi*((2451545+365.25*(17.5+t)-2452500)/P[:,None]-ph[:,None])
 E=M+.85*e[:,None]*np.sign(np.sin(M))
 for _ in range(11):E-=(E-e[:,None]*np.sin(E)-M)/(1-e[:,None]*np.cos(E))
 x=np.cos(E)-e[:,None];z=np.sqrt(1-e[:,None]**2)*np.sin(E)
 U=alpha[:,None]*(x*np.cos(om[:,None])-z*np.sin(om[:,None]))
 V=(alpha*ci)[:,None]*(x*np.sin(om[:,None])+z*np.cos(om[:,None]))
 r=h-node[:,None]
 return U*np.cos(r)+V*np.sin(r),U*np.sin(r)-V*np.cos(r)
def draws(N,seed):
 rng=np.random.default_rng(seed);L=[]
 for m in [3.3,5,5.88,7,10,13]:
  ok=project(rv)<axis(rv[:,0],m)
  a=rv[rng.choice(np.flatnonzero(ok),N)]
  alpha=axis(a[:,0],m)
  ci=np.sqrt(1-(project(a)/alpha)**2)*rng.choice([-1,1],N)
  L.append(np.c_[a[:,:5],ci,rng.uniform(0,2*np.pi,N),alpha,np.full(N,m)])
 return np.vstack(L)
