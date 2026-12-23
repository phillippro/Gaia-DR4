"""Cross-correlate LAMOST DR11 low-resolution data and measure H-alpha EW."""
import numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from astropy.io import fits
C=299792.458
spectra=[]
results=[]
for obs in [92610126,881908028]:
    with fits.open(f'raw/lamost_{obs}.fits.gz') as f:
        h=f[0].header
        d=f[1].data[0]
        x,y,iv=[d[name].astype(float) for name in ['WAVELENGTH','FLUX','IVAR']]
        f0=y/gaussian_filter1d(y,25)
        spectra.append((x,f0,iv))
        v=C*h['Z']
        lam=x/(1+h['Z'])
        side=((lam>6540)&(lam<6555))|((lam>6574)&(lam<6589))
        use=(lam>6559)&(lam<6570)
        continuum=np.polyval(np.polyfit(lam[side]-6564.61,y[side],1),lam-6564.61)
        ew=np.sum((1-y[use]/continuum[use])*np.gradient(lam)[use])
        err=np.sqrt(np.sum((np.gradient(lam)[use]/continuum[use])**2/iv[use]))
        results.append(dict(obsid=obs,date_utc=h['DATE-OBS'],exptime_s=h['EXPTIME'],rv_kms=v,err_kms=C*h['Z_ERR'],
            halpha_ew_A=ew,err_stat_A=err))
pd.DataFrame(results).to_csv('63082902_lamost.csv',index=False)
print(pd.DataFrame(results).to_string(index=False))
x1,y1,iv1=spectra[0]
x2,y2,iv2=spectra[1]
fn=CubicSpline(np.log(x2),y2)
cc=[]
for a,b in [(4140,4550),(4550,5020),(5020,5390),(5390,5640),(5850,6220),(6350,6830),(7040,7130),(7400,7500),(8400,8700),(4140,5640),(5850,6830)]:
    mask=(x1>a)&(x1<b)&(iv1>0)&(iv2>0)&(y1>0)&(y1<1.3)&(y2<1.3)
    y=y1[mask]-np.mean(y1[mask])
    def ncc(dv):
        z=fn(np.log(x1[mask])+dv/C)
        z-=np.mean(z)
        return -np.dot(y,z)/np.sqrt(np.dot(y,y)*np.dot(z,z))
    m=minimize_scalar(ncc,bounds=(-180,60),method='bounded')
    cc.append(dict(lo_A=a,hi_A=b,rv2_minus_rv1_kms=m.x,corr=-m.fun))
pd.DataFrame(cc).to_csv('63082902_lamost_xcorr.csv',index=False)
print(pd.DataFrame(cc))
