# Independent RV calculation with linear cos/sin coefficients and Sobol quadrature.
import numpy as np
from scipy.stats import qmc
from scipy.special import logsumexp
import sys
seed=int(sys.argv[1]);fixed=int(sys.argv[2])
rng=np.random.default_rng(seed)
d=np.loadtxt('Zucker2004.tsv',skiprows=37)
t=d[:,1]-2452500;v=1000*(d[:,2]-42.5)
X=np.c_[t*0+1,t/365.25];pin=np.linalg.pinv(X);y=v-X@pin@v
res=[];weights=[]
Z=qmc.Sobol(3,seed=seed).random_base2(18 if fixed else 20)
for z in np.split(Z,len(Z)//2048):
 P=np.full(len(z),963.) if fixed else 500*3.2**z[:,0];e=.95*z[:,1];phase=z[:,2]-.5
 M=(t[None,:]/P[:,None]-phase[:,None])*2*np.pi
 E=M+.85*e[:,None]*np.sign(np.sin(M))
 for _ in range(9):E-=(E-e[:,None]*np.sin(E)-M)/(1-e[:,None]*np.cos(E))
 ce=np.cos(E);se=np.sin(E)
 B=np.stack([(1-e[:,None]**2)*ce,-np.sqrt(1-e[:,None]**2)*se],axis=2)/(1-e[:,None,None]*ce[:,:,None])
 R=B-X@(pin@B);A=R.transpose(0,2,1)@R
 cov=np.linalg.inv(A);mean=(cov@(R.transpose(0,2,1)@y)[:,:,None])[:,:,0]
 chi=(((R@mean[:,:,None])[:,:,0]-y)**2).sum(1)
 nu=len(t)-4
 coeff=mean+(np.linalg.cholesky(cov)@rng.normal(size=(len(z),2,1)))[:,:,0]*np.sqrt(chi/rng.chisquare(nu,len(z)))[:,None]
 K=np.linalg.norm(coeff,axis=1);w=np.arctan2(coeff[:,1],coeff[:,0])%(2*np.pi)
 wt=-nu/2*np.log(chi)-.5*np.log(np.linalg.det(A))-2*np.log(K)
 offset=(v-(B@coeff[:,:,None])[:,:,0])@pin.T
 scatter=np.sqrt((chi+(((R@(coeff-mean)[:,:,None])[:,:,0])**2).sum(1))/len(t))
 ok=(K>=5)&(K<=500)
 res.append(np.c_[P,e,w,phase,K,offset,scatter][ok]);weights.append(wt[ok])
a=np.vstack(res);lw=np.concatenate(weights);q=np.exp(lw-logsumexp(lw))
print(seed,fixed,1/(q@q),q.max())
idx=np.searchsorted(np.cumsum(q),(np.arange(12000)+rng.random())/12000)
np.savez('rv%d_%d.npz'%(3+fixed,seed),a=a[idx],w=np.ones(len(idx))/len(idx))
