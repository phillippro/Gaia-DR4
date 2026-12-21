import numpy as np,pandas as pd
from basic import *
weights=np.array([fits.getheader(f)['ELAPSED'] for f in sorted(glob.glob('spectra/KP*'))])
dates=np.loadtxt('dates')
dat=np.vstack([dates[:2],np.average(dates[2:],axis=0,weights=weights[2:])])
x=pd.read_csv('rvorders.csv').query("typ=='star' and c>.30")
r=[]
for j,g in x.groupby(['arm','sm','flat']):
 q=g.pivot(index='k',columns='j',values='rv').dropna()
 r.append([*j,len(q),*(q.subtract(q[1],axis=0).median().values)])
pd.DataFrame(r,columns='arm smooth flat orders jul23 mar25 jul25'.split()).to_csv('alternatives.csv',index=False)
df=pd.DataFrame(dat,columns='bjd berv inner'.split())
df['rv']=np.median(np.array(r)[:4,4:],axis=0);df['assumed_error']=[100,40,50]
df.to_csv('night.csv',index=False);print(df)
