from fast import *
rng=np.random.default_rng(887)
N=400;rows=[]
for m in [5.88,7,8,9,10]:
 sel=project(rv)<axis(rv[:,0],m);a=rv[rng.choice(np.flatnonzero(sel),N)]
 alpha=axis(a[:,0],m);ci=np.sqrt(1-(project(a)/alpha)**2)*rng.choice([-1,1],N)
 rows.append(np.c_[a[:,:5],ci,rng.uniform(0,2*np.pi,N),alpha,np.full(N,m)])
A=np.vstack(rows);Y=fast(A,0);g=np.cumsum(np.r_[0,np.diff(T)*365.25>4]);R=Q@y
Z=np.vstack([Y+rng.normal(size=Y.shape)*np.linalg.norm(R)/np.sqrt(df),Y+rng.choice([-1,1],(len(Y),max(g)+1))[:,g]*R/np.sqrt(np.diag(Q))])@Q
# Compare probability M>5.88 from two independent banks. U95 <= 5.88 iff this probability is <=0.05.
out=[]
for seed in (311,812):
 r=np.load('bank%d.npz'%seed);B=(r['B']@Q).astype('f');S=r['A'][:,8]>5.88
 bb=(B*B).sum(1);P=[]
 for z in np.array_split(Z.astype('f'),100):
  d2=bb[:,None]+(z*z).sum(1)-2*B@z.T
  w=d2.min(0)/d2
  for i in range(4):w*=w
  P.extend((w[S].sum(0,dtype=float)/w.sum(0,dtype=float)))
 out.append(P)
P=np.array(out).T
np.savetxt('stress.csv',np.c_[np.repeat([0,1],len(A)),np.vstack([A,A]),P],delimiter=',',header='grouped,P,e,omega,phase,K,cosi,node,alpha,mass,tail311,tail812',comments='')
for x in np.split(P,10):print(len(x),np.sum(x<.05,axis=0),np.sum((x[:,0]<.05)!=(x[:,1]<.05)),flush=True)
