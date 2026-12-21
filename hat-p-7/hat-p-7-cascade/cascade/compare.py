import pandas as pd, numpy as np
d=pd.read_csv('draws.csv');s=pd.read_csv('uniform/result.csv');f=pd.concat([pd.read_csv('follow'+c+'/result.csv') for c in 'AB'])
p=s.merge(f[['k','B','status','aend','eend','qmin','t']],how='left',on=['k','B'],suffixes=('_screen','_post')).join(d[['qc','sma','ecc','mass','IB']],on='k').sort_values(['k','B'])
p['outcome']=p.status_post.fillna(p.status_screen.map({'flag':'early_flag','stable':'no_trigger'}))
p.to_csv('paired.csv',index=False)
print(pd.crosstab(p.outcome,p.B));print(pd.crosstab(p[p.qc>10].outcome,p[p.qc>10].B))
print(p[p.outcome=='HJ'][['k','B','t_post','qmin','aend_post','eend_post']])
