from bayes import *
import bayes as b,pandas as pd
from scipy.special import logsumexp
def init(k):
 b.period={0:0,12:12.0568,41:41.226}[k]
 b.lower=np.array([-.5,0,-.5,np.log(.002),-1,-np.pi,-np.pi]);b.upper=np.array([.5,.9,.5,np.log(.5),1,np.pi,np.pi])
def prior_coords(q):
 x=transform(q)
 if b.period:
  x[:,16]=(1/q[:,16]-1/b.period)*np.ptp(t)
  x[:,18]/=q[:,16];x[:,19]=np.log(x[:,19]);x[:,20]=np.cos(x[:,20])
  x[:,16:]=(x[:,16:]-b.lower)/(b.upper-b.lower)
 x[:,:16]=np.linalg.solve(L,(x[:,:16]-mu).T).T
 return x
D=pd.read_csv('apogee.csv')
U=1/(D.err.values**2+np.geomspace(.03,2,65)[:,None]**2)
import model as mod
def target(z):
 p,q=evaluate(z)
 tmp=mod.T;mod.T=np.r_[tmp[:n],D.t.values]
 R=D.rv.values-model(q)[:,n:];mod.T=tmp
 R-=R.mean(axis=1)[:,None]
 ll=.5*(np.log(U).sum(1)-np.log(U.sum(1))-R**2@U.T+(R@U.T)**2/U.sum(1))
 return p+logsumexp(ll,axis=1)
def sample(k,N,K):
 init(k);rng=np.random.default_rng(8100+k);file=np.load('joint%d.npz'%k)
 z=prior_coords(file['q'][rng.choice(8192,N,replace=False)])
 post=target(z);acc=[]
 for it in range(K):
  ii,jj=rng.integers(0,N,(2,N));y=z.copy()
  sl=slice(16,None) if k and it%3==0 else slice(0,16) if it%3==1 else slice(None)
  y[:,sl]+=2.38/np.sqrt(2*y[:,sl].shape[1])*(z[ii,sl]-z[jj,sl])+rng.normal(size=y[:,sl].shape)*.005
  if k:
   y[:,16:]=1-abs((y[:,16:]%2)-1)
   if it%3!=1:
    for j in [18,21,22]:y[:,j]=(z[:,j]+rng.normal(0,.035,N))%1
  p=target(y)
  ok=np.log(rng.random(N))<p-post
  z[ok]=y[ok];post[ok]=p[ok];acc.append(ok.mean())
  if it in (39,79,K-1):
   q=evaluate(z)[1];print(k,it,np.mean(acc),np.median(q[:,16:],axis=0),flush=True)
   np.savez(f'update{k}_{it}.npz',q=q,logp=post)
if __name__=='__main__':sample(int(sys.argv[1]),2048,120)
