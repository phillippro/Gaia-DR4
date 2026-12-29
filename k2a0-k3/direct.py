import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from rejuvenate import init,prior_coords,D
from model import *
import bayes as b,model as mod,emcee,pandas as pd,sys
# Analytically marginalize linear AL and velocity terms. Draw parallax using
# its Gaussian conditional from AL as a change of variable with exact Jacobian.
def physical(x):
 z=x[:,:-2];q=z.copy();q[:,:16]=b.mu+z[:,:16]@b.L.T
 if b.period:q[:,16:]=b.lower+(b.upper-b.lower)*z[:,16:]
 return b.unpack(q)
def evaluate(x,details=False):
 q=physical(x)
 tmp=mod.T
 try:
  mod.T=np.r_[T,D.t.values]
  z=model(q)
 finally:mod.T=tmp
 A=y-z[:,:n];W=1/(s*s+np.exp(2*q[:,14,None]))
 G=X.T@(W[:,:,None]*X);rhs=(W*A)@X
 cov=np.linalg.inv(G)
 beta=(cov@rhs[:,:,None])[:,:,0]
 r=A-beta@X.T
 lAL=.5*((np.log(W)-r*r*W).sum(1)-np.linalg.slogdet(G)[1])
 beta+=cov[:,:,2]*(x[:,-2]/np.sqrt(cov[:,2,2]))[:,None]
 par=beta[:,2]
 vel=z[:,n:]*(28.70274/par[:,None])
 def inst(R,e,j):
  w=1/(e**2+j[:,None]**2)
  g=(w*R).sum(1)/w.sum(1)
  return .5*((np.log(w)-w*(R-g[:,None])**2).sum(1)-np.log(w.sum(1))),g,w.sum(1)**-.5
 lg,gg,sg=inst(v-vel[:,:len(u)],sv,np.exp(q[:,15]))
 la,ga,sa=inst(D.rv.values-vel[:,len(u):],D.err.values,np.exp(x[:,-1]))
 lp=np.log(np.abs(np.sin(q[:,4]))*np.sin(q[:,11]))-.5*x[:,-2]**2
 if details:return q,beta,cov,gg,sg,ga,sa,lAL,lg,la
 return lAL+lg+la+lp
def logpost(x):
 a=x[:,:16]@b.L.T+b.mu
 j=[0,1,2,3,4,7,8,9,10,11,14,15]
 m=((a[:,j]>b.lo[j])&(a[:,j]<b.hi[j])).all(1)
 m&=(abs(a[:,[5,6,12,13]]-b.mu[[5,6,12,13]])<np.pi).all(1)
 m&=(x[:,-1]>np.log(.03))&(x[:,-1]<np.log(2))
 if b.period:m&=((x[:,16:-2]>0)&(x[:,16:-2]<1)).all(1)
 p=np.full(len(x),-np.inf)
 if m.any():p[m]=evaluate(x[m])
 return p
if __name__=='__main__':
 k=int(sys.argv[1]);init(k);np.random.seed(870+k)
 q=np.load('physical%d.npz'%k)['q']
 N=96;z=prior_coords(q[np.random.choice(len(q),N,replace=False)])
 x=np.c_[z,np.random.randn(N),np.random.uniform(-3,-.4,N)]
 sampler=emcee.EnsembleSampler(N,x.shape[1],logpost,vectorize=True,moves=[(emcee.moves.DEMove(),.85),(emcee.moves.StretchMove(a=1.45),.15)])
 for j in range(6):
  state=sampler.run_mcmc(x if not j else None,150)
  print(k,j,sampler.acceptance_fraction.mean(),np.median(physical(state.coords)[:,16:18],0),flush=True)
 np.savez_compressed('mcmc%d.npz'%k,x=sampler.get_chain(),lp=sampler.get_log_prob())
