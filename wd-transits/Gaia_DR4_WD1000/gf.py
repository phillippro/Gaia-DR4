from astropy.io import fits
import pandas as pd,numpy as np
f=fits.open('gf');print([n for n in f[1].columns.names if 'wd' in n.lower()])
x=f[1].data
s=pd.read_csv('targets.csv')
i=np.isin(x['source_id'],s.DR3_source_id)
o=pd.DataFrame({'DR3_source_id':x['source_id'][i].astype('int64'),'PWD':x['pwd'][i].astype(float)})
y=s.merge(o,how='left');print(len(y),y.PWD.describe(),sum(y.PWD>=.9));y[['source_id','DR3_source_id','PWD']].to_csv('pwd.csv',index=False)
