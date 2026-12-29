import pandas as pd,numpy as np
def read(f):return pd.read_csv(f,sep=' ',names='id h n years flag energy drift'.split(),index_col='id')
v=read('half').join(read('progress'),rsuffix='_1')
assert len(v)==42
v['share']=pd.read_csv('pred.csv').groupby('id').share.first()
v.sort_index().to_csv('stability_100k.csv')
print(pd.crosstab(v.flag,v.flag_1))
print(v[v.flag!=v.flag_1].iloc[:,:6])
print(v.query('flag==0')[['energy','drift','share']].describe())
print(v.query('flag==0 and flag_1==0').share.quantile([.16,.5,.84]))
print(v.query('flag==1').years.describe())
print(v.query('flag==0 and energy<0.001').shape)
