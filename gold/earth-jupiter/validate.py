"""Hold out half the injections to test how often sparse catalogues mimic a high R."""
import population as pop
import numpy as np,pandas as pd
from scipy.special import logsumexp
pop.setup()
s=pop.sims.recovered.to_numpy().reshape(len(pop.hosts),6,pop.num)[:,:4,pop.num//2:]
E=pop.response(part=1)
b,q,p,lw=pop.sampler(seed=81,order=13)
model=np.c_[(1-b)*(1-q),(1-b)*q,b*(1-p),b*p]
rng=np.random.default_rng(90025)
idx=np.arange(len(pop.hosts))
P=model@E[:,0,:].T
log0=np.log(P)
base=lw+log0.sum(axis=1)
array=np.stack([np.log(model@E[:,j,:].T)-log0 for j in [1,2,3]])
prows=[]
order=np.argsort(p/q)
ratio=(p/q)[order]
for truth in [1,5]:
    for k in range(1000):
        hasb=rng.random(len(idx))<.04
        hasa=rng.random(len(idx))<np.where(hasb,.1*truth,.1)
        true=hasa.astype(int)+2*hasb
        detected=s[idx,true,rng.integers(0,s.shape[2],len(idx))]
        flag=detected>0
        w=base+array[detected[flag]-1,:,idx[flag]].sum(axis=0)
        w=np.exp(w-logsumexp(w))
        lo,med,hi=np.interp([.025,.5,.975],np.cumsum(w[order])-.5*w[order],ratio)
        prows.append((truth,k,(detected==3).sum(),lo,med,hi,lo<=truth<=hi,w@(p>q),1/(w@w)))
out=pd.DataFrame(prows,columns='true_R repeat pairs lo median hi covers p_enhance ess'.split())
out.to_csv('results/mock_surveys.csv',index=False)
for i,d in out.groupby('true_R'):
    print('true R',i,'coverage',d.covers.mean(),'median of medians',d['median'].median(),'frac above 5',np.mean(d['median']>=5),'fraction lo>1',np.mean(d.lo>1),'n0',np.mean(d.pairs==0),'median ESS',d.ess.median())
