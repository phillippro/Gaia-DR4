from pathlib import Path
from astropy.io import fits
import numpy as np,pandas as pd
from scipy.ndimage import gaussian_filter1d, percentile_filter
from scipy.signal import fftconvolve
root=Path('wide').resolve(); C=299792.458
x=fits.getdata(root/'wave');x=x/(1+2.735182e-4+131.4182/x**2+2.76249e8/x**4)
grid=np.arange(C*np.log(5000),C*np.log(5250),1);wave=np.exp(grid/C)
lines=np.array([5167.321,5172.684,5183.604]);rv=np.array([-32.763,19.787])
result=[]
for name,r in zip(['60770','61017'],[11.67,-23.746]):
 w,y=np.loadtxt('G3425_'+name+'_origin.txt').T
 obs=np.interp(lines*(1+r/C),w,gaussian_filter1d(y,.85))
 for T in [6100,6500,6900]:
  flux=np.interp(wave,x,fits.getdata(root/str(T)));pseudo=gaussian_filter1d(percentile_filter(flux,size=721,percentile=98),170)
  for rot in [10,20,35,50,75,100,150,200,250]:
   vel=np.arange(-rot,rot+1);u=np.clip(1-(vel/rot)**2,0,None);ker=.8*np.sqrt(u)+.3*np.pi*u
   s=gaussian_filter1d(fftconvolve(flux/pseudo,ker/ker.sum(),mode='same'),np.hypot(2.,.85*.05/5183*C))
   fc=np.interp(C*np.log(lines)-rv[int(name=='61017')],grid,s)
   for a,b,d in zip(lines,obs,fc):result.append([name,a,T,rot,b,d,b/(d-b) if d>b else np.inf,(1+.255)*b-.255*d])
df=pd.DataFrame(result,columns='name line t rotation obs model maxf primary'.split());df.to_csv('line_test.csv',index=False)
print(df.query('t==6500 and line>5183').round(4).to_string(index=False))
