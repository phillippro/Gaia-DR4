import numpy as np,pandas as pd,glob
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d as smooth, percentile_filter as pct, median_filter
from scipy.optimize import minimize_scalar
from pathlib import Path
C=299792.458;raw=Path('raw')
def air(w):return w/(1+2.735182e-4+131.4182/w**2+2.76249e8/w**4)
grid=np.arange(-1200,88100,1.);wave=4100*np.exp(grid/C)
def ph(path):
 f=np.load(path);x=air(f['w']);y=f['y'];return np.interp(wave,x,y)
def hp(y,sg=3):
 return smooth(y,sg)-smooth(y,42)
def ccf(logx,obs,model,shifts):
 obs=obs-obs.mean();obs/=np.sqrt(obs@obs+1.e-25)
 p=np.stack([np.interp(logx-v,grid,model) for v in shifts])
 p-=p.mean(axis=1)[:,None];a=(p@obs)/(np.linalg.norm(p,axis=1)+1e-20)
 k=a.argmax();v=shifts[k]
 if k>0 and k<len(a)-1:v+=.5*(shifts[1]-shifts[0])*(a[k-1]-a[k+1])/(a[k+1]+a[k-1]-2*a[k]+1e-20)
 return v,a[k]
def cfht():
 tm=ph("4900_2.50_-0.0.npz");mh=hp(tm/smooth(tm,180),4)
 tbl=[];ids={}; arrs=[]
 for f in sorted(raw.glob('3*.fits')):
  a,h=fits.getdata(f,header=True);x=10*a[0].astype(float);y=a[1].astype(float);e=a[4 if len(a)==28 else 2].astype(float)
  num=np.zeros_like(grid);wt=num.copy()
  for p in np.split(np.arange(len(x)),np.flatnonzero(np.diff(x)<0)+1):
   if len(p)<200:continue
   p=p[30:-30]
   m=(x[p]>=wave[0]-1)&(x[p]<=wave[-1]+1);p=p[m]
   if len(p)<100:continue
   k=(wave>=x[p[0]])&(wave<=x[p[-1]])
   v=np.interp(wave[k],x[p],y[p]);er=np.interp(wave[k],x[p],e[p]);med=median_filter(v,11)
   keep=np.isfinite(v+er)&(er>.001)&(er<1)&(abs(v)<3)&(abs(v-med)<np.maximum(.7,5*er))
   ww=np.where(keep,1/np.maximum(er,.009)**2,0);num[k]+=ww*np.nan_to_num(v);wt[k]+=ww
  day=h['DATE-OBS'];ids.setdefault(day,[]).append(len(arrs));arrs.append([num,wt])
  tbl.append([f.stem,day,h['MJD-OBS']+h['EXPTIME']/172800,h['EXPTIME'],h['INSTMODE']])
 out=[];dates=[]
 for day,ix in ids.items():
  n,w=np.sum([arrs[t] for t in ix],axis=0);ok=w>0; y=np.interp(grid,grid[ok],n[ok]/w[ok])
  y=np.clip(y,-.5,2)
  yh=hp(y,4);vs=[]
  for q in np.arange(39000,83400,3000):
   sl=(grid>q)&(grid<q+2800)
   v,r=ccf(grid[sl][::4],yh[sl][::4],mh,np.arange(-52,41,2))
   if r>.42:vs.append(v)
  rv=np.median(vs);tmid=np.average([tbl[j][2] for j in ix],weights=[tbl[j][3] for j in ix])
  print(day,len(ix),tmid,rv,np.std(vs),np.median(np.sqrt(w[(wave>5000)&(wave<5400)])),flush=True)
  dates.append(tmid)
  qy=np.interp(grid+rv,grid,y);qw=np.interp(grid+rv,grid,w)
  out.append((qy,qw))
 np.savez('cfht.npz',data=out,dates=dates)
 pd.DataFrame(tbl,columns='ID date mjd_mid exposure mode'.split()).to_csv('cfht.csv',index=False)
def hires():
 a=np.loadtxt(next(raw.glob('HI*ids.gz'))); d,h=fits.getdata(next(raw.glob('HI*Flux*gz')),header=True);var=fits.getdata(next(raw.glob('HI*Var*gz')))
 data=np.load('cfht.npz')['data'];m=np.average(data[:,0],axis=0,weights=data[:,1]+.0001)
 yy=hp(m,6)
 def terms(x,o):return np.polynomial.chebyshev.chebvander2d((x-1250)/900,(o-9)/8,[3,4]).reshape(len(x),-1)
 mat=terms(a[:,2],a[:,1]);coef=np.linalg.lstsq(mat,a[:,3],rcond=None)[0]
 p=np.arange(d.shape[1]);print('arc rms',np.std(mat@coef-a[:,3]))
 rows=[]
 for i,y in enumerate(d):
  wave0=terms(p,np.full_like(p,i+1))@coef
  u=C*np.log(wave0/4100)
  z=np.clip(y,0,1700);z=hp(z,1.0)
  print(i+1,np.round(wave0[[0,-1]],1),end=' ')
  for j in range(5):
   sl=slice(400+j*320,716+j*320)
   if np.std(z[sl])<1:continue
   v,r=ccf(u[sl],z[sl],yy,np.arange(-225,226,3.))
   print('%.0f/%.2f'%(v,r),end=' ');rows.append([i+1,j,v,r])
  print()
 np.savez('coarse.npz',u=np.stack([C*np.log((terms(p,np.full_like(p,i+1))@coef)/4100) for i in range(16)]),flux=d,var=var,time=float(h['MJD'])+h['EXPTIME']/172800)
if __name__=='__main__':cfht();hires()
