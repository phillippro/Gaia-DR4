from derive import stats
from apogee import extra
import numpy as np,pandas as pd
for k in (0,12,41):
 q=np.load(f'update{k}_119.npz')['q']
 assert np.median(q[:,0])>600
 d=stats(k,q);d['apo_rms']=extra(q)[1]
 d.quantile([.025,.16,.5,.84,.975]).T.to_csv(f'posterior{k}.csv')
 if k:print(k,(d.radial_gap<0).mean())
