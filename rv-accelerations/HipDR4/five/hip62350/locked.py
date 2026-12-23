"""Sensitivity test fixing only the two single-body periods, sampling all other orbital parameters."""
from simulate import *
from fit import run
from posterior import fields
from scipy.special import logsumexp
import simulate
import functools
original=simulate.library

@functools.lru_cache(None)
def load_locked(d,k):
 if d=='locked' and k=='double':return original('deep',k)
 return original(d,k)

def main():
 with mp.Pool(3) as pool:
  list(pool.imap_unordered(run,[('noE',k,j) for j in range(4) for k in ['fixed7','fixed5']]))
 rows=[]
 for k in ['fixed7','fixed5']:
  tabs=[]
  for j in range(4):
   z=np.load(f'raw/noE_{k}_{j}.npz')
   t=z['trace'];b=z['orbit'];ll=t[-1,1]
   a=pd.DataFrame(b[:,0,:],columns=fields);a['logZ_run']=ll;a['rep']=j;a['seed']=int(z['seed'])
   a['M1']=z['M1'];a['q']=z['q']
   tabs.append(a)
   rows.append(dict(model=k,rep=j,seed=int(z['seed']),n=len(a),lnZ=ll,acceptance=t[-1,2],families=t[-1,3]))
  a=pd.concat(tabs,ignore_index=True)
  model='w'+k[-1]
  a.to_parquet(f'posterior/locked_{model}.parquet',index=False,compression='zstd',use_dictionary=False,use_byte_stream_split=True)
  b=orbit(a)
  v=np.empty((len(b),1,len(times)),dtype=np.float32)
  for i in range(0,len(b),400):
   v[i:i+400,0,:]=velocity(b[i:i+400],times-2017.5)
  np.save(f'cache/locked_{model}.npy',v)
 pd.DataFrame(rows).to_csv('tables/locked_runs.csv',index=False)
 tasks=[('locked','span',n,s,3,0.,0.,256,5300,918) for n in [2,4,6,8,12,16,24,32,48,64,96] for s in [1,3,5,10]]
 execute(tasks,'fixed_period.csv',3)

simulate.library=load_locked
if __name__=='__main__':main()
