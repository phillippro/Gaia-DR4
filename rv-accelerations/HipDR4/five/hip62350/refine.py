"""Increase training density for the main RV design. Each of four held-out folds includes independent SMC seeds."""
from fit import *
from summarize import fields,weight
import pandas as pd
from scipy.special import logsumexp
def collect():
 summary=[];diagnostics=[]
 for k in ['w7','w5','double']:
  ls=[];tabs=[]
  for j in range(20 if k=='double' else 12):
   z=np.load(f'raw/noE_{k}_{j}.npz')
   t=z['trace'];ll=t[-1,1];ls.append(ll)
   b=z['orbit']
   a=pd.DataFrame(b[:,0],columns=fields)
   if k=='double':
    for l,key in enumerate(fields):a['inner_'+key]=b[:,1,l]
   a['logZ_run']=ll;a['rep']=j%4;a['seed']=int(z['seed'])
   tabs.append(a)
   diagnostics.append(dict(model=k,seed=int(z['seed']),rep=j%4,n=len(a),lnZ=ll,families=t[-1,3],acceptance=t[-1,2],P50=a.P.median()))
  a=pd.concat(tabs,ignore_index=True)
  w=weight(a)
  summary.append(dict(model=k,n=len(a),lnZ=logsumexp(ls)-np.log(len(ls)),sd=np.std(ls,ddof=1),
     p_in_window7=w@(abs(np.log(a.P.values/centres['w7']))<.08),
     p_inner_window7=w@(abs(np.log(a.inner_P.values/centres['w7']))<.08) if k=='double' else np.nan))
  a.to_parquet(f'posterior/deep_{k}.parquet',index=False,compression='zstd',compression_level=6,use_byte_stream_split=True,use_dictionary=False)
 pd.DataFrame(summary).to_csv('tables/deep.csv',index=False)
 pd.DataFrame(diagnostics).to_csv('tables/deep_runs.csv',index=False)
 print(pd.DataFrame(summary))
if __name__=='__main__':
 with mp.Pool(7) as pool:list(pool.imap_unordered(run,[('noE',k,i) for i in range(4,20) for k in (['double','w7','w5'] if i<12 else ['double'])]))
 collect()
