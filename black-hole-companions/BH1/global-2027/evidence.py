from bank import *
from scipy.special import logsumexp
from scipy.linalg import null_space
from scipy.optimize._numdiff import approx_derivative
from itertools import product
n=len(y);esp=np.isin(z,['E23','E25'])
f,D,W,res,sig=fit()
_,ww=design(sig,False);D0,_=design(sig,False)
J=approx_derivative(model,p)
X=np.c_[D0,J*ww[:,None]]
U=null_space(X.T)
R=(y-model(p))*ww
g=U.T@R
act=D[N:n,-4:][esp]*.003
et=T[N:][esp];dt=et[:,None]-et
V=U[N:][esp]
def covs():
 for amp,tau,jitter in product([0,2,4,8],[.6,5,25],[0,3,6]):
  cov=act@act.T+np.outer(1/sig[esp],1/sig[esp])*1e-6*(amp**2*np.exp(-.5*(dt/tau)**2)+jitter**2*np.eye(len(dt)))
  A=np.eye(len(g))+V.T@cov@V
  L=np.linalg.cholesky(A)
  H=np.linalg.inv(L)
  v=H@g
  ll=-np.log(np.diag(L)).sum()-.5*v@v
  yield amp,tau,jitter,ll,H
def load():
 q=[];v=[];seeds=[]
 for file in sorted(Path('.').glob('bank[0-9]*npz')):
  d=np.load(file);q.extend(d['q']);v.extend(d['v']);seeds.extend([file.stem]*len(d['q']))
 q=np.array(q);v=np.array(v);seeds=np.array(seeds)
 assert len(q)>=2048
 return q,v,seeds
def integrate(q,v):
 h=(v[:,:n]*ww)@U
 logw=[];noise=[];score=[]
 nodes,w=np.polynomial.legendre.leggauss(48)
 m=np.exp((nodes+1)*np.log(300)/2)/15
 for amp,tau,jit,ll,H in covs():
  r=h@H.T
  a=r@(H@g);b=np.einsum('ij,ij->i',r,r)
  l=a[:,None]*m-.5*b[:,None]*m**2
  logw.append(ll);noise.append([amp,tau,jit,ll])
  score.append(logsumexp(l+np.log(w/2),axis=1))
 logw=np.array(logw)-logsumexp(logw);score=np.array(score)
 return np.c_[noise,np.exp(logw)],np.stack([score[0],logsumexp(score+logw[:,None],axis=0),logsumexp(score[9:]+logw[9:,None],axis=0)-logsumexp(logw[9:])])
def summarize(q,v,seeds,tag):
 ok=np.isfinite(v[:,0])
 noise,r=integrate(q[ok],v[ok]);rows=[]
 if tag=='Nbody':pd.DataFrame(noise,columns=['GP_ms','day','extra_ms','lnZ0_relative','weight']).to_csv('noise.csv',index=False)
 for j in range(4):
  a=q[:,0]==j;ix=a[ok];b=r[:,ix]
  splits=[np.exp(logsumexp(b[1,seeds[ok][ix]==s])-np.log(np.sum(seeds[ok][ix]==s))) for s in np.unique(seeds[ok][ix])]
  logbf=logsumexp(b,axis=1)-np.log(ix.sum())
  eff=np.exp(2*logsumexp(b[1])-logsumexp(2*b[1]))
  rows.append([tag,j,a.sum(),ix.sum(),*logbf,np.exp(logbf[1]),eff,np.std(splits)/np.sqrt(len(splits)),min(splits),max(splits)])
 return rows
if __name__=='__main__':
 q,v,seeds=load()
 rows=summarize(q,v,seeds,'Nbody')
 vk=[]
 for j,P,e,phase,i,o,w in q:
  ax=(P/365.25)**(2/3)*mass/(M+mass)**(2/3)
  k=2*pi*1731.45684*ax*np.sin(i)/P/np.sqrt(1-e*e)
  vk.append(orbit(te,P,e,phase-ts*2*pi/P,i,o,w,k,ax*p[3])[0])
 rows+=summarize(q,np.array(vk),seeds,'Kepler')
 d=pd.DataFrame(rows,columns='model band n admissible lnBF_white lnBF_mix lnBF_GP BF ESS split_se minBF maxBF'.split())
 print(d.round(4).to_string(index=False));d.to_csv('evidence.csv',index=False)
