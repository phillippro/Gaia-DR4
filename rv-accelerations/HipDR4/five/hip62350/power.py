"""Marginal power of a prespecified linear RV contrast, with independent nightly errors."""
from simulate import banks,times,weight,sample,library,SIGMA
import numpy as np,pandas as pd
from scipy.special import ndtr

def main():
 rows=[]
 # A favorable control for trend detection, alternate between early 2027 and late 2028.
 endpoints=[]
 for i in range(48):
  endpoints.extend([i*2,len(times)-1-i*2])
 for model in ['w7','w5','double']:
  a=sample('deep',model);w=weight(a)
  b=np.load(f'cache/deep_{model}.npy',mmap_mode='r')
  for name in ('span','anchors','spring','edges'):
   ix=np.array(endpoints) if name=='edges' else banks[name]
   # Sufficient statistics for the slope projection, averaging over all weighted particles.
   T=times[ix]-2028.
   v=b[:,:,ix].sum(axis=1,dtype=float)
   S=np.zeros(len(w));V=np.zeros(len(w))
   for n,t in enumerate(T,1):
    S+=v[:,n-1];V+=t*v[:,n-1]
    if n<2:continue
    x=T[:n]
    q=(V-x.mean()*S)/np.linalg.norm(x-x.mean())
    for sig in SIGMA:
     z=q/np.hypot(sig,3.)
     prob=ndtr(-3.-z)+ndtr(z-3.)
     rows.append(dict(truth=model,scheme=name,n=n,instr=sig,jitter=3,prob=w@prob))
 t=pd.DataFrame(rows)
 t.to_csv('tables/trend.csv',index=False,float_format='%.9g')
 print(t[t.prob>=.9].groupby(['truth','scheme','instr']).n.min().unstack())
 pd.DataFrame(dict(order=np.arange(1,97),night=endpoints,date=np.array(pd.read_csv('nights.csv').date)[endpoints])).to_csv('tables/trend_edges.csv',index=False)

if __name__=='__main__':main()
