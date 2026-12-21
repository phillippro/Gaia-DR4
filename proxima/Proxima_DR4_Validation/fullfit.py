import numpy as np,sys,dynesty
from scipy.linalg import block_diag
from scipy.special import logsumexp
mode=sys.argv[1]; seed=int(sys.argv[2])
rng=np.random.default_rng(seed)
a=np.loadtxt('full.txt');t,s,c=a[:,:3].T
u,y,r,j,F,H,B=np.loadtxt('modern.txt').T
def proj(X,C):
 W=np.linalg.inv(C);B=W@X
 return W-B@np.linalg.inv(X.T@B)@B.T
def kernel(t,scale):return np.exp(-.5*((t[:,None]-t)/scale)**2)
A=np.diag(a[:,-1]**2+.060**2)
if mode!='ind' or mode in ['corr','cycle','wide','circ','astro','rv','low','high','fixed']:A+=.04**2*kernel(t,2)
if mode=='optim':A=np.diag(a[:,-1]**2+.025**2)
G=proj(a[:,1:7],A)
X=np.array([j==k for k in range(6)]+[f(2*np.pi*u/p) for p in [11.1868,5.122] for f in (np.sin,np.cos)]).T
if mode!='raw':
 for k in range(1,6):
  for val in (F,H,B):
   X=np.c_[X,np.where(j==k,val,0)]
R=np.diag(r*r+np.choose(j.astype(int),[1.3,2.,1.7,.65,.65,1.])**2)+1.6**2*kernel(u,120)*np.exp(-2*np.sin(np.pi*(u[:,None]-u)/83)**2)
if mode=='cycle':R+=.85**2*kernel(u,500)
if mode=='slow':G=proj(a[:,1:7],A+.04**2*kernel(t,100))
if mode=='strong':G=proj(a[:,1:7],A+.065**2*kernel(t,6))
V=proj(X,R)
# Piecewise linear basis for slow c RV only
from scipy.sparse import csr_matrix
l=(u-u.min())/10; k=l.astype(int);f=l-k
J=csr_matrix((np.r_[1-f,f],(np.tile(np.arange(len(u)),2),np.r_[k,k+1])))
keep=J.getnnz(0)>0;J=J[:,keep]
u=u.min()+10*np.where(keep)[0];v=J.T@(V@y);V=J.T@(V@J)
if mode=='astro':v*=0
if mode=='astro':V*=0
if mode=='rv':G*=0
g=G@a[:,-2]
T=np.r_[t,u]*2*np.pi;n=len(t)
def prior(x):
 p=800*5**x[0] if mode=='wide' else 1200*2.5**x[0]
 h=2*x[2]-1
 if mode in ['low','high']:h=np.cos(np.deg2rad(35 if mode=='low' else 70))
 if mode=='fixed':p=1900
 return np.array([p,.3*100**x[1],h,*list(2*np.pi*x[3:6]),0 if mode=='circ' else .65*x[6]])
def ll(x):
 p,m,h,O,w,L,e=x
 M=T/p+L-w
 E=M.copy()
 for _ in range(5):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 C=np.cos(E);S=np.sin(E);q=np.sqrt(1-e*e)
 co,so,cw,sw=np.cos(O),np.sin(O),np.cos(w),np.sin(w)
 alpha=768.024*(p/365.25)**(2/3)*.122**(-2/3)*m*3.00349e-6
 z=alpha*((C[:n]-e)*((s*so+c*co)*cw+(s*co-c*so)*sw*h)+q*S[:n]*(-(s*so+c*co)*sw+(s*co-c*so)*cw*h))
 b=alpha/768.024*10879131/p*np.sqrt(1-h*h)*(q*C[n:]*cw-S[n:]*sw)/(1-e*C[n:])
 return z@g-.5*z@G@z+b@v-.5*b@V@b
sam=dynesty.NestedSampler(ll,prior,7,nlive=300,rstate=rng,bound='multi',sample='rwalk',walks=23)
sam.run_nested(dlogz=.12,print_progress=False)
res=sam.results
x=res.samples;wt=np.exp(res.logwt-res.logz[-1])
np.savez_compressed('full'+mode+str(seed),x=x,wt=wt,ll=res.logl,logZ=res.logz[-1],err=res.logzerr[-1])
print(mode,seed,res.logz[-1],res.logzerr[-1],res.logl.max())
