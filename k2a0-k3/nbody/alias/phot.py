import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,pandas as pd,glob
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.linalg import block_diag
from scipy.stats import median_abs_deviation as mad
from scipy.signal import find_peaks
rng=np.random.default_rng(458517791)
P=[3.896,2.341,41.29,24.06,7.792,4.682]
records=[]
def clean(key,x,y,binning=True):
 good=np.isfinite(x+y)
 x=x[good].astype(float);y=y[good].astype(float)
 if binning:
  b=np.floor(x*24);a=pd.DataFrame(dict(x=x,y=y)).groupby(b).median();x,y=a.x.values,a.y.values
 else:
  ii=x.argsort();x,y=x[ii],y[ii]
 y=(y/np.median(y)-1)*1e3
 ok=np.abs(y-np.median(y))<5*mad(y,scale='normal')
 x,y=x[ok],y[ok]
 records.extend([[key,u,v] for u,v in zip(x,y)])
def extract():
 for f in sorted(glob.glob('lc*.fits')):
  h=fits.open(f);d=h[1].data;assert h[0].header['TICID']==458517791
  a=d['QUALITY']==0
  for c in ['PDCSAP','SAP']:clean(c+f[2:4],d['TIME'][a],d[c+'_FLUX'][a])
 for f in sorted(glob.glob('tess-s*9x9*fits')):
  h=fits.open(f);d=h[1].data;s=f[8:10]
  z=d['FLUX'].astype(float);good=(d['QUALITY']==0)&np.isfinite(z).all((1,2));x=d['TIME'][good];z=z[good]
  row,col=np.indices((9,9));y0,x0=np.unravel_index(np.median(z,axis=0).argmax(),(9,9));r=np.hypot(row-y0,col-x0);bg=np.median(z[:,r>=4],axis=1)
  for rad in [1.6,2.6]:clean('FFI'+str(rad)+'_'+s,x,(z[:,r<rad]-bg[:,None]).sum(1))
  clean('BKG'+s,x,bg)
 d=fits.getdata('EPOCH_PHOTOMETRY.fits')
 assert np.all(d['source_id']==1310908754150989824)
 for c in ['g','bp','rp']:clean(c,d[c+'_obs_time'],d[c+'_flux'],False)
 d=fits.getdata('EPOCH_PHOTOMETRY_CCD.fits')
 clean('ccd',np.array([np.nanmedian(z) for z in d['af_obs_time']]),np.array([np.nanmedian(z) for z in d['af_flux']]),False)
 pd.DataFrame(records,columns=['key','time','ppt']).to_csv('phot.csv',index=False)
def period(key,x,y,deg=2):
 # common frequency, independent polynomial per sector
 T=key[0].isupper();X=np.vander((x-x.mean())/np.ptp(x),deg+1 if T else 1)
 Q=np.linalg.qr(X)[0];z=y-Q@(Q.T@y)
 F=np.linspace(1/12,2,660) if T else np.arange(1/100,2,1/(5*np.ptp(x)))
 F=np.r_[1/np.array(P),F]
 def make(f):
  u=2*np.pi*f[:,None]*x;H=np.stack([np.cos(u),np.sin(u)],2);H-=Q@(Q.T@H)
  return H
 Y=z[:,None]
 if T:
  j=np.floor((x-x.min())/.75).astype(int)
  Y=np.c_[z,z[:,None]*rng.choice([-1,1],(j.max()+1,999))[j]]
 else:
  j=np.floor(x).astype(int);j=np.unique(j,return_inverse=True)[1]
  Y=np.c_[z,z[:,None]*rng.choice([-1,1],(j.max()+1,999))[j]]
 peak=[];null=np.zeros(Y.shape[1])
 for group in np.array_split(F,max(1,len(F)//450)):
  H=make(group);U=np.linalg.qr(H)[0]
  v=U.transpose(0,2,1).reshape(-1,len(x))@Y
  W=(v[::2]**2+v[1::2]**2)/(z@z)
  peak.extend(W[:,0]);null=np.maximum(null,W.max(axis=0))
  if group[0]==F[0]:
   amps=np.linalg.norm((np.linalg.pinv(H[:len(P)])@z),axis=1)
   fap=np.mean(W[:len(P)]>=W[:len(P),:1],axis=1)
 peak=np.array(peak);i=peak[len(P):].argmax()+len(P)
 print(key,len(x),round(z.std(),3),round(1/F[i],5),round(peak[i],3),np.mean(null>=peak[i]),np.round(amps,3),fap,flush=True)
 return [key,len(x),z.std(),1/F[i],peak[i],np.mean(null>=peak[i]),*amps,*fap]
if __name__=='__main__':
 extract()
 a=pd.read_csv('phot.csv')
 for deg in [2,1]:
  result=[period(k,g.time.values,g.ppt.values,deg) for k,g in a.groupby('key') if deg==2 or k[0].isupper()]
  pd.DataFrame(result,columns=['key','n','std','peak','power','global']+[str(p) for p in P]+['f'+str(p) for p in P]).to_csv('phot%d.csv'%deg,index=False)
