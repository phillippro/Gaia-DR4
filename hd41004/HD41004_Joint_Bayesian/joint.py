import numpy as np,sys
from scipy.special import logsumexp
mode=int(sys.argv[1]);seed=int(sys.argv[2]);r=np.load(f'rv{mode}_{seed}.npz')
rng=np.random.default_rng(seed+100)
a=r['a'];w=r['w'];keep=w>1e-11;a=a[keep];w=w[keep];w/=sum(w)
P,e,omega,phase,K,gamma,trend,sd=a.T
T,H,pf,C,Gaia,analytic,q054=np.loadtxt('emp_centroids.csv',delimiter=',',skiprows=1,usecols=[1,2,3,4,5,6,9]).T
y=np.loadtxt('image_q_centroids.csv')
qhi=np.loadtxt('variants.csv',delimiter=',',skiprows=1)[:,4]
s,d=np.sin(H),np.cos(H);X=np.c_[s,d,pf,T*s,T*d,C,T*T*s,T*T*d,np.sin(3*H),np.cos(3*H)]
M=2*np.pi*((2451545+365.25*(17.5+T)-2452500)/P[:,None]-phase[:,None])
E=M+.85*e[:,None]*np.sign(np.sin(M))
for _ in range(14):E-=(E-e[:,None]*np.sin(E)-M)/(1-e[:,None]*np.cos(E))
assert np.max(abs(E-e[:,None]*np.sin(E)-M))<1e-8
x=np.cos(E)-e[:,None];z=np.sqrt(1-e[:,None]**2)*np.sin(E)
u=x*np.cos(omega[:,None])-z*np.sin(omega[:,None]);v=x*np.sin(omega[:,None])+z*np.cos(omega[:,None])
B=np.stack([u*d,u*s,v*s,-v*d],axis=1)
proj=P*86400*K*np.sqrt(1-e*e)/(2*np.pi*149597870700)*25.17
# random shifts of stratified cos(i) and uniform nodes
N=128 if mode>=3 else 512
ci=2*(np.arange(N)+rng.random((len(a),N)))/N-1
node=rng.uniform(0,2*np.pi,ci.shape)
co=np.cos(node);si=np.sin(node)
alpha=proj[:,None]/np.sqrt(1-ci*ci)
beta=np.stack([co,si,ci*co,ci*si],axis=2)*alpha[:,:,None]
# exact inversion, in solar units before conversion
def mass(A,star):
 f=(A/25.17)**3/(P[:,None]/365.25)**2
 m=(f*star**2)**(1/3)
 for _ in range(10):m=(f*(star+m)**2)**(1/3)
 return m*1047.35
m=mass(alpha,.70)
def compute(tag,Y,X,group=False):
 if group:
  g=np.cumsum(np.r_[True,np.diff(T)*365.25>4]);W=np.linalg.cholesky(np.linalg.inv(.5*np.eye(len(T))+.5*(g[:,None]==g))).T
 else:W=np.eye(len(T))
 Q=(np.eye(len(T))-W@X@np.linalg.pinv(W@X))@W
 D=B@Q.T;R=Q@Y
 A=D@D.transpose(0,2,1);b=D@R
 chi=R@R+np.sum(beta*(beta@A-2*b[:,None,:]),axis=2)
 assert chi.min()>0
 return -.5*(len(T)-X.shape[1])*np.log(chi/(R@R))
def save(tag,L,prior=1):
 logwt=np.log(w[:,None]/N)+L+np.log(prior)
 norm=logsumexp(logwt);wt=np.exp(logwt-norm)
 ind=rng.choice(wt.size,60000,p=wt.ravel());i,j=np.unravel_index(ind,wt.shape)
 data=np.c_[a[i],ci[i,j],node[i,j],m[i,j],alpha[i,j],L[i,j]]
 print(mode,seed,tag,'orbit avg LR',np.exp(norm),'RV ESS',1/sum(wt.sum(1)**2),'mass',np.percentile(data[:,10],[16,50,84,95]),'i',np.percentile(np.degrees(np.arccos(abs(data[:,8]))),[5,50]),'p13',wt[m>13].sum(),flush=True)
 np.savez_compressed(f'{mode}_{seed}_{tag}.npz',a=data)
if mode==1:
 save('rvonly',np.zeros_like(ci))
 for tag,Y,A,grp in [('corr',y,X,True),('jerk',y,np.c_[X,s*T**3,d*T**3],False),('q054',q054,X,False),('q075',qhi,X,False),('Gaia',Gaia,X,False),('noharm',y,X[:,:8],False)]:
  save(tag,compute(tag,Y,A,grp))
L=compute('base',y,X)
save('base',L)
if mode==1:
 save('flatK',L,(K/(w@K))[:,None])
 ep=e**(-.133)*(1-e)**2.03
 save('lowe',L,(ep/(w@ep))[:,None])
