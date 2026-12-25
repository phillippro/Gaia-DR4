import numpy as np
import pandas as pd
from itertools import combinations
import os
p=np.array([[0,0],[-91,21],[-87,-30],[-77,-56],[-73,26],[-64,-69],[-46,21],[-23,-40],[-5,-19]])
tri=np.array([[p[i]-p[j],p[j]-p[k],p[k]-p[i]] for i,j,k in combinations(range(9),3)])
def measure(f):
 # The archived phase-table analysis does not need to scan raw FITS files.
 from fft import fft
 a=fft(f);y,x=(tri+256).transpose(2,0,1)
 return np.angle(a[y,x].prod(axis=1))
if __name__=='__main__':
 tab=pd.read_csv('cal.csv')
 tab=pd.concat([tab,pd.read_csv('keck.csv').query("object=='KOI-0002'")])
 obs={}
 for n,g in tab.groupby('object'):
  z=np.array([measure('data/'+f) for f in g.koaid if os.path.exists('data/'+f)])
  if len(z):
   obs[n]=z;print(n,len(z),np.std(z.mean(0))*57.3,np.std(z,axis=0).mean()*57.3,flush=True)
 np.savez('cp.npz',**obs)
