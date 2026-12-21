import numpy as np,pandas as pd,glob
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from pathlib import Path
import matplotlib.pyplot as plt
C=299792.458
lines=[('Ca I',4226.728),('Fe I',4383.545),('5041 region',5041.75),('Mg I',5167.321),('Mg I',5172.684),('Mg I',5183.604)]
rows=[];fig,axs=plt.subplots(2,3,figsize=(10,5),sharex=True,sharey=True)
for fn in sorted(glob.glob('3*.fits')):
 hd=fits.open(fn)[0];H=hd.header;w=10*hd.data[0];s=hd.data[1];er=hd.data[4 if len(hd.data)==28 else 2];print(fn,H['DATE-OBS'],H['RA'],H['DEC'])
 valid=np.isfinite(w+s+er)&(er>0)
 def flux(l,v,sigma=2.):
  cen=l*(1+v/C);m=valid&(np.abs(w-cen)<4*sigma*l/C);ww=np.exp(-.5*((w[m]-cen)*C/l/sigma)**2)/er[m]**2
  return np.sum(ww*s[m])/ww.sum(),np.sqrt(np.sum((ww*er[m])**2))/ww.sum()
 vg=np.arange(-55,41,1.);profiles=np.array([[flux(l,v)[0] for v in vg] for name,l in lines[-3:]])
 v0=vg[np.nanargmin(np.median(profiles,axis=0))];print('rv',v0)
 for ax,(name,l) in zip(axs.flat,lines):
  vs=np.arange(-35,36,1.);meas=np.array([flux(l,v+v0) for v in vs])
  j=np.nanargmin(np.where(abs(vs)<=(18 if l==5041.75 else 5),meas[:,0],np.inf))
  rows.append([fn,H['DATE-OBS'],l,v0,vs[j],meas[j,0],meas[j,1]])
  ax.plot(vs,meas[:,0],lw=.9,label=H['DATE-OBS']);ax.set_title(f'{name} {l:.2f}');ax.axhline(.203,color='grey',lw=.7,ls=':');ax.set_ylim(-.03,1.05)
fig.supxlabel('Velocity relative to Mg triplet (km/s)');fig.supylabel('Pipeline-normalized flux, smoothed');axs.flat[-1].legend(fontsize=6);fig.tight_layout();fig.savefig('core.png',dpi=180)
d=pd.DataFrame(rows,columns=['file','date','air_A','Mg_shift_kms','offset_kms','r_core','formal_sigma']);d.to_csv('cores.csv',index=False)
print(d.pivot(index='date',columns='air_A',values='r_core').round(3));print(d.pivot(index='date',columns='air_A',values='formal_sigma').round(3))
