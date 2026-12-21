import pandas as pd,numpy as np
a=pd.read_csv('../cascade/draws.csv').iloc[50:74].copy();a['id']=a.index
d=a.loc[a.index.repeat(4)].copy();d['phase']=list(range(4))*24
d[['Mb','Mc','MB']]=np.random.default_rng(1921219).uniform(0,2*np.pi,(96,3))
d.to_csv('ic.csv',index=False)
