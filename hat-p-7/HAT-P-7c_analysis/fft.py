import numpy as np,pandas as pd,glob
from astropy.io import fits
from scipy.ndimage import median_filter,maximum_filter,gaussian_filter
def fft(f):
 a=fits.getdata(f).astype(float)
 b=median_filter(a,3); a=np.where(abs(a-b)>np.maximum(1200,b*1.5),b,a)
 y,x=np.unravel_index(gaussian_filter(a,2).argmax(),a.shape)
 u,v=np.indices(a.shape);r=np.hypot(u-y,v-x);a=(a-np.median(a[r>140]))*np.exp(-(r/75)**4)
 return np.fft.fftshift(np.fft.fft2(a))
d=sorted(glob.glob('data/*20140813*'))
ft=np.mean([abs(fft(f)) for f in d],axis=0)
yx=np.array(np.where((maximum_filter(ft,9)==ft)&(ft>ft.max()*.01))).T-256
yx=yx[(yx**2).sum(1)<130**2]
if __name__=='__main__':print(len(yx),yx[:40].T)
