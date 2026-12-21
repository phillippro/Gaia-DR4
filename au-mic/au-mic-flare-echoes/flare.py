import glob,numpy as np,pandas as pd
from astropy.io import fits
from scipy.signal import find_peaks
from scipy.optimize import least_squares
P=[(1330.38416,8.4631427,.0645,89.5,.374),(2454.8973,18.85882,.1101,89.,.249)]
def orbit(t,p):
 epoch,period,a,i,R=p
 ph=((t-epoch)/period+.5)%1-.5
 z=np.cos(2*np.pi*ph)*np.sin(np.deg2rad(i));alpha=np.arccos(-z)
 weight=(np.sin(alpha)+(np.pi-alpha)*np.cos(alpha))/np.pi
 return ph,499.005*a*(1-z),weight*(abs(ph)<.5-.095/period)
def mad(x):return np.nanmedian(abs(x-np.nanmedian(x)))*1.4826
def roll(x,n):return pd.Series(x).rolling(n,center=True,min_periods=1).median().values
def load(f):
 h=fits.open(f);sec=h[0].header['SECTOR'];assert h[0].header['TICID']==441420236
 d=h[1].data;dt=round(86400*np.nanmedian(np.diff(d.TIME)));ix=(d.QUALITY==0)&np.isfinite(d.TIME+d.PDCSAP_FLUX)
 t=d.TIME[ix];F=d.PDCSAP_FLUX[ix].astype(float);S=d.SAP_FLUX[ix].astype(float)
 transit=np.zeros(len(t),bool)
 for p in P:transit|=abs(orbit(t,p)[0]*p[1])<.115
 y=F/roll(F,round(7200/dt)+1)-1;noise=mad(np.diff(y))/np.sqrt(2)
 loc=find_peaks(y,height=max(6*noise,.0015),distance=round(1200/dt),prominence=4*noise)[0]
 loc=[k for k in loc if not transit[k] and k>10 and k+10<len(y) and sum(y[k-2:k+3]>2.5*noise)>=3 and max(np.diff(t[k-3:k+4]))<1.5*dt/86400]
 print(sec,dt,len(t),noise,len(loc),sum(transit),np.max(y))
 return sec,dt,t,F,S,transit,y,noise,loc
def shape(x,v):
 a,t,r,d,e,g=v[:6];z=x-t;l=np.maximum(0,z)
 return a*np.where(z<0,np.exp(-.5*(np.minimum(z,0)/r)**2),(1-g)*np.exp(-l/d)+g*np.exp(-l/e))
def flare(x,v):
 return shape(x[:,None]+np.arange(-8,9,4),v).mean(axis=1)
def model(x,v):return flare(x,v)+v[6]+v[7]*x/600
def fit(x,y,n,v=None):
 if v is None:v=[max(.001,y.max()),-5,45,100,550,.35,0,0]
 return least_squares(lambda p:(y-model(x,p))/n,v,bounds=([0,-85,3,12,180,0,-.05,-.03],[.3,85,400,450,2800,1,.05,.03]),x_scale='jac',max_nfev=140)
def run():
 catalog=[];z=[];a=[]
 for f in sorted(glob.glob('tess*.fits')):
  s,dt,t,F,S,tr,y,n,loc=load(f)
  for k in loc:
   r=dict(sector=s,btjd=t[k],amp=y[k],noise=n,planet=False)
   for p,name in zip(P,'bc'):
    r['phase_'+name],r['delay_'+name],r['weight_'+name]=orbit(t[k],p)
   catalog.append(r)
   if dt!=20:continue
   ix=np.where((t-t[k]>-490/86400)&(t-t[k]<910/86400))[0]
   if len(ix)<56 or np.any(tr[ix]) or np.diff(t[ix]).max()*86400>105:continue
   x=(t[ix]-t[k])*86400;u=F[ix]/np.median(F[ix[:10]])-1
   fit0=fit(x,u,n);v=fit0.x;res=u-model(x,v)
   r.update(peak=v[0],rise=v[2],fast=v[3],slow=v[4],rms=np.std(res)/n,ED=np.trapz(flare(x,v),x) if hasattr(np,'trapz') else np.trapezoid(flare(x,v),x))
   if v[0]<6*n or r['rms']>2 or np.max(abs(res))>6*n or abs(v[1])>80 or v[2]>250:continue
   r['planet']=True;z.append([x,u,S[ix]/np.median(S[ix[:10]])-1]);a.append(v)
 pd.DataFrame(catalog).to_csv('flares.csv',index=False)
 np.savez('windows.npz',v=a,z=np.array(z,dtype=object))
 print('fits',len(a))
if __name__=='__main__':run()
