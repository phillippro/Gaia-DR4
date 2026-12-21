from pathlib import Path
import numpy as np,pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar
from astropy.io import fits
from astropy.time import Time
from lxml import etree
import sys
D=Path(sys.argv[1] if len(sys.argv)>1 else 'sed')
C=299792.458; spds=[10,50,100,150,200]; hres=1.;step=7.
wr=fits.getdata('wave')
models={k:fits.getdata(str(k)) for k in [4900,6200,6300]}
a25=fits.getdata(D/'6250');a47=fits.getdata(D/'4750');a50=fits.getdata(D/'5000')
wg=a25['WAVELENGTH'].astype(float)
pri=a47['g25']*.508+a50['g25']*.492;sec=a25['g40']
root=etree.parse(str(D/'G'));gp=np.array([[float(a.text) for a in row][:2] for row in root.xpath("//*[local-name()='TR']")])
# CCM extinction on Gaia optical G range, E(B-V)=0.4821
w=gp[:,0];x=1e4/w;y=x-1.82
a=np.polyval([.32999,-.77530,.01979,.72085,-.02427,-.50447,.17699,1],y);b=np.polyval([-2.09002,5.30260,-.62251,-5.38434,1.07233,2.28305,1.41338,0],y)
m=x<1.1;a[m]=.574*x[m]**1.61;b[m]=-.527*x[m]**1.61
wt=w*gp[:,1]*10**(-.4*.4821*(3.1*a+b))
area=.17*np.trapezoid(wt*np.interp(w,wg,pri),w)/np.trapezoid(wt*np.interp(w,wg,sec),w)
def vel(jd):
 M=(2*np.pi*(jd-2457400)/879.3406+1.4216-1.6608);e=.0549;E=M
 for _ in range(6):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 nu=np.arctan2(np.sqrt(1-e*e)*np.sin(E),np.cos(E)-e)
 return 22.8321*(np.cos(nu+1.6608)+e*np.cos(1.6608))
def smooth(v,width):return gaussian_filter1d(v,width,mode='nearest')
def continuum(wv,fl):return fl/smooth(fl,600/(C*np.log(wv[1]/wv[0])))-1
def rot(v,s):
 xx=np.arange(-s,s+1)/s;u=np.maximum(1-xx**2,0);ker=(.8*np.sqrt(u)+.3*np.pi*u);return np.convolve(v,ker/ker.sum(),'same')
def make(arm,drop=False,maskha=False):
 lo,hi=(5000,5200) if arm=='B' else (6400,6600)
 grid=np.arange(C*np.log(lo),C*np.log(hi),step);wave=np.exp(grid/C)
 hr=np.arange(grid[0]-2400,grid[-1]+2400,1.);wh=np.exp(hr/C)
 templates={}
 for k,spec in models.items():
  val=np.interp(wh,wr,spec)
  for speed in ([0] if k==4900 else spds):
   t=rot(val,speed) if speed else val
   t=smooth(t,C/7500/2.355);templates[k,speed]=continuum(wh,t)
 Y=[];W=[];vrel=[];meta=[]
 for p in sorted(Path('.').glob('*.fits')):
  with fits.open(p) as h:
   if 'COADD_'+arm not in h or abs(h[0].header['RA']-94.27876)>.001:continue
   hd=h['COADD_'+arm];d=hd.data[0];date=hd.header['DATE-OBS'];jd=Time(date.replace(':0.000',':00.000')).jd;v1=vel(jd);sn=hd.header['SNR']
   if drop and p.stem=='774504023':continue
   w,f,iv,mask=[np.array(d[k]) for k in ['WAVELENGTH','FLUX','IVAR','ORMASK']]
   good=(mask==0)&(iv>0)&np.isfinite(f)&(f>0)
   xx=C*np.log(w.astype(float));fg=np.interp(hr,xx[good],f[good]);spect=continuum(wh,fg)
   def objective(shift):
    g=np.interp(grid+shift,hr,spect);tmp=np.interp(grid,hr,templates[4900,0])
    m=np.abs(wave-6564.6)>10
    return -np.corrcoef(g[m],tmp[m])[0,1]
   measured=minimize_scalar(objective,bounds=(v1-10.71-22,v1-10.71+22),method='bounded').x
   sam=grid+measured;vrel.append(-1.497*v1)
   Y.append(np.interp(sam,hr,spect))
   # Scalar weight by night; mask flagged pixels, red epoch with nebular subtraction.
   use=np.interp(sam,xx,good.astype(float))>.999
   if arm=='R' and (maskha or p.stem=='1107704175'):use&=np.abs(wave-6564.6)>9
   W.append(use*sn**2);meta.append([p.stem,arm,date,sn,measured,v1-10.71,vrel[-1]])
 Y=np.array(Y);W=np.array(W);sw=W.sum(axis=0);primary=(Y*W).sum(axis=0)/np.maximum(1,sw)
 # Project out a common unknown primary spectrum and night-dependent depth, RV, LSF errors.
 rt=np.sqrt(W); u=rt/np.maximum(1,np.sqrt(sw))
 def center(x):return x-u*(u*x).sum(axis=0)
 cols=[]
 for term in [primary,np.gradient(primary),np.gradient(np.gradient(primary))]:
  for i in range(len(Y)-1):
   a=np.zeros_like(Y);a[i]=term;cols.append(center(rt*a).ravel())
 U=np.linalg.svd(np.array(cols).T,full_matrices=False)[0]
 def proj(X):
  x=center(rt*X).ravel();return (x-U@(U.T@x)).reshape(Y.shape)
 r=proj(Y)
 # Broad-band ratio to local continuum ratio (smooth over each 200 A arm).
 m=(wg>=lo)&(wg<=hi);lr=area*np.mean(sec[m])/np.mean(pri[m]);frac=lr/(1+lr)
 P=[];I=[]
 for s in spds:
  def pat(k):return np.array([np.interp(grid-v,hr,templates[k,s]) for v in vrel])
  P.append(proj(pat(6200)))
  # Inject into observed normalized flux replacing an empirical primary contribution;
  # same observed residual/noise. 6250 K injection vs 6200 K search.
  I.append(proj(Y+frac*((pat(6200)+pat(6300))/2-primary))-r)
 return wave,r,np.array(P),np.array(I),np.array(meta),lr
def analyze(label,arms,blockwidth=5):
 A=[];L=[];signals=0
 for wave,r,P,I,meta,ratio in arms:
  block=((wave-wave[0])/blockwidth).astype(int);a=P*r
  A.append(np.stack([a[:,:,block==b].sum(axis=(1,2)) for b in np.unique(block)],axis=1))
  signals+=np.einsum('aij,bij->ab',P,I)
  L.append(np.einsum('aij,aij->a',P,P))
 A=np.concatenate(A,axis=1);sig=np.sqrt((A*A).sum(axis=1));raw=A.sum(axis=1)/sig
 rng=np.random.default_rng(49039);flips=rng.choice([-1.,1.],(20000,A.shape[1]));null=flips@A.T/sig
 crit=np.quantile(null.max(axis=1),.99);out=[]
 for j,s in enumerate(spds):
  response=signals[:,j]/sig
  rec=np.mean((null+response).max(axis=1)>crit)
  out.append([label,blockwidth,s,crit,raw[j],(raw+response).max(),response[j],rec,np.mean(null.max(axis=1)>=raw[j])])
 return out
if __name__=='__main__':
 b=make('B');r=make('R');print('ratios',b[-1],r[-1]);pd.DataFrame(np.vstack([b[-2],r[-2]]),columns=['obsid','arm','UTC','SNR','primary_RV','orbital_RV','v2_minus_v1']).to_csv('nights.csv',index=False)
 res=[]
 for label,arms in [('BR',[b,r]),('blue',[b]),('red',[r]),('no_Halpha',[b,make('R',maskha=True)]),('omit_best',[make('B',drop=True),make('R',drop=True)])]:
  for width in ([3,5,10] if label=='BR' else [5]):res+=analyze(label,arms,width)
 d=pd.DataFrame(res,columns=['test','block_A','vsini','threshold','raw_score','injected_max','injected_response','power','raw_FAP_bank']);d.to_csv('power.csv',index=False);print(d.query("test=='BR' and block_A==5").to_string(index=False))
