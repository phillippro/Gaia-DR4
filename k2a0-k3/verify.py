import numpy as np,pandas as pd
import model as m
from scipy.special import logsumexp
from rejuvenate import init,prior_coords,target
from derive import stats
D=pd.read_csv('apogee.csv')
for k in [0,12,41]:
 init(k);h=np.load('physical%d.npz'%k);q=h['q']
 z=prior_coords(q)
 err=target(z)-h['logp']
 print(k,q.shape,np.max(abs(err)),np.unique(q,axis=0).shape)
 assert np.max(abs(err))<1e-6
 d=stats(k,q)
 orig=pd.read_csv('posterior%d.csv'%k,index_col=0)
 print('quantiles maxdiff',np.max(abs(orig.loc[d.columns].values-d.quantile([.025,.16,.5,.84,.975]).T.values)))
