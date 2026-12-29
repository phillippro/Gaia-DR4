from astropy.io import fits
import numpy as np,pandas as pd
vis=pd.read_csv('../follow/visits.csv',comment='#')
rows=[]
for a in vis.itertuples():
 with fits.open('../follow/'+a.file) as hd:
  f,e,b,w,sky,_,tr=[g.data.astype(float).ravel() for g in hd[1:8]]
  w=w/(1+a.vrel/299792.458)
  ok=(b==0)&(tr>.93)&(e>0)&(e<.03*f)&(sky<.04*f)
  for n in range(11,17):
   c=1.e10/(10967758.34*(1/16-1/n**2))
   sel=(abs(w-c)<1.45)&ok;side=(abs(w-c)<8)&(abs(w-c)>3)&ok
   rows.append([a.mjd,n,c,sel.sum(),side.sum(),1.-np.mean(f[sel])/np.median(f[side]) if sel.sum()>=9 and side.sum()>=35 else np.nan])
df=pd.DataFrame(rows,columns=['mjd','Br','center','core','cont','depth']);df.to_csv('hydrogen.csv',index=False)
print(df.pivot(index='mjd',columns='Br',values='depth'))
