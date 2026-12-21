from reduce import *
from scipy.ndimage import binary_dilation
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
from astropy import units as un
iers.conf.auto_download=False
cf=np.load('cfht.npz');hi=np.load('hires.npz')
times=Time(np.r_[hi['time'],cf['dates']],format='mjd',scale='utc',location=EarthLocation.from_geodetic(-155.47,19.826,4180))
bj=(times.tdb+times.light_travel_time(SkyCoord(94.2787658,23.7302172,unit='deg'))).jd
print('BJD',bj)
# smooth to approximately 6 km/s sigma and sample at 4 km/s
ys=[];errors=[]
for i,(y,w) in enumerate(cf['data']):
 yy=smooth(np.clip(y,-.4,1.8),np.sqrt(36-(1.75 if i==3 else 2.05)**2))
 er=smooth(np.sqrt(1/np.maximum(w,.0001)),5)
 ys.append(yy);errors.append(er)
yh=np.zeros(len(grid));wh=np.zeros(len(grid));reg=pd.read_csv('registration.csv')
for row in reg.itertuples():
 i=row.order-1
 if row.heldout_p90>5 or row.peak_r<.88:continue
 u=hi['u'][i];q=hi['ok'][i].astype(bool);y=hi['flux'][i];var=hi['var'][i]
 q&=(var>0)&(y>0)&(y<1700)
 if q.sum()<200:continue
 valid=(grid>=u[q][0]+10)&(grid<=u[q][-1]-10)
 dat=np.interp(grid,u[q],y[q]);er=np.interp(grid,u[q],np.sqrt(var[q]))
 w=np.where(valid,1/np.maximum(er,23)**2,0)
 yv=smooth(dat,np.sqrt(36-2**2-row.extra_sigma**2))
 yh+=yv*w;wh+=w
yh/=np.maximum(wh,1.e-15)
ys=np.vstack([yh/1000,ys]);errors=np.vstack([1/np.sqrt(np.maximum(wh,1.e-16))/1000,errors])
models=pd.read_csv('../synthesis/full.csv').iloc[[0,3]]
models.to_csv('scenarios.csv',index=False)
def orbital(d):
 M=(bj-2457400)*2*np.pi/d.P+d.lam-d.om;E=M.copy()
 for _ in range(6):E-=(E-d.e*np.sin(E)-M)/(1-d.e*np.cos(E))
 U=(np.cos(E)-d.e)*np.cos(d.om)-np.sqrt(1-d.e**2)*np.sin(E)*np.sin(d.om)
 return -d.K*(U/(1-d.e*np.cos(E))+d.e*np.cos(d.om))*(1+d.m1/d.m2)
outer=np.stack([orbital(d) for d in models.itertuples()]);print('rel',outer)
def flux(t,g):
 u=0
 for mt,z in [('ckp00',.76),('ckm05',.24)]:
  l=int(t//250)*250
  for tt,frac in [(l,1-(t-l)/250),(l+250,(t-l)/250)]:
   sd=fits.getdata('../synthesis/'+mt+'/'+str(tt));w=sd['WAVELENGTH'];u+=frac*z*np.interp(wave,w,sd[g])
 return smooth(u,1400)
ratios=np.stack([flux(d.t_ms,'g40')/flux(d.t,'g25')*(d.r_ms/d.r)**2 for d in models.itertuples()])
print('ratios',ratios[:,np.searchsorted(wave,[4300,4600,4900,5100,5400])])
idx=[];bands=[];stat=[];meta=[]
for label,(lower,upper) in enumerate([(4230,4520),(4520,5100),(5105,5460)]):
 for s in range(int(np.searchsorted(wave,lower)),int(np.searchsorted(wave,upper))-1536,1536):
  seg=np.arange(s,s+1536,4)
  if any((wave[seg[0]]<a+19)&(wave[seg[-1]]>a-19) for a in [4340,4861]):continue
  ww=wave[seg];F=ys[:,seg];sig=errors[:,seg];x=np.linspace(-1,1,len(seg))
  ref=.52*F[1]+.28*F[4]+.20*F[3];ref/=np.percentile(ref,97)
  # normalize each spectrum to strength of primary within window, then remove low-order terms
  X=np.stack([np.ones_like(x),x,x**2,x**3,ref,x*ref,np.gradient(ref),np.gradient(np.gradient(ref))],axis=1)
  Q=np.linalg.qr(X)[0];cfac=np.linalg.lstsq(X,F.T,rcond=None)[0][4]
  a=F/np.maximum(cfac[:,None],.3)
  R=a-(a@Q)@Q.T;err=1.4826*np.median(abs(R-np.median(R,axis=1)[:,None]),axis=1)
  use=np.ones(6,bool)
  if label==2:use[0]=False
  if label==0:use[[2,5]]=False
  # high-noise CFHT exposures in bluest orders
  if label==1 and np.min(ww)<4630:continue
  mask=(np.percentile(sig,90,axis=1)<.36)&(cfac>.48)&(cfac<1.8)&(err<.12)&(np.max(abs(R),axis=1)<.68)
  meta.append([label,len(idx),ww[0],ww[-1],*np.round(err,4),*np.round(cfac,3),*mask.astype(int)])
  if not np.all(mask[use]):continue
  R[~use]=0;err[~use]=1.e3
  idx.append(seg);bands.append(label);stat.append((R,err,Q))
out=pd.DataFrame(meta,columns=['band','n','start','stop']+[c+str(i) for c in ['err','scale','ok'] for i in range(6)])
out.to_csv('windows.csv',index=False)
idx=np.array(idx);bands=np.array(bands)
print('blocks',np.unique(bands,return_counts=True),len(idx))
r,err,q=[np.array(x) for x in zip(*stat)]
for l in np.unique(bands):
 print(l,np.round(np.median(err[bands==l],axis=0),4))
np.savez_compressed('blocks.npz',ind=idx,band=bands,R=r,E=err,Q=q,outer=outer,t=bj,f=ratios,grid=grid,wave=wave)
