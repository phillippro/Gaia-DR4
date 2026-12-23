"""Gaia DR4 mean XP, 2MASS and AllWISE continuum consistency and stellar UV estimate.
Use extinction, astropy, pandas, numpy, scipy. Run with cwd containing raw/."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.interpolate import interp1d
from astropy.io import fits
from astropy.table import Table
from extinction import ccm89
from fetch import targets

RSUN_PC=6.957e8/3.08567758149e16
C=2.99792458e17 # nm s-1
GRID=['ckm05','ckp00','ckp02']
TS=np.arange(4000,6300,250)
IR=['2MASS.J','2MASS.H','2MASS.Ks','WISE.W1','WISE.W2']
bands={}
for band in IR+['GALEX.FUV','GALEX.NUV','TESS.Red']:
    file=Path('raw/'+band+'.xml')
    x,y=Table.read(file,format='votable').to_pandas().to_numpy().T
    meta=lambda name:float(re.search('name="'+name+'" value="([^"]+)"',file.read_text()).group(1))
    x=x/10
    resp=y*x**meta('DetectorType')
    resp=resp/np.trapezoid(resp*C/x**2,x)*1e26
    bands[band]=(x,resp,meta('ZeroPoint'))
def band_flux(band,w,f):
    x,s,_=bands[band]
    return np.trapezoid(np.interp(x,w,f)*s,x)
def read_catalog(tic,catalog):
    return pd.read_csv(f'raw/{tic}_{catalog}.tsv',sep='\t',comment='#',dtype=str).iloc[2]
def fit(tic):
    # Distances = inverse catalogue orbital parallax after correction from GAMS.
    if tic==52869343:
        d,teff0,ebv0,esig,emax,r0=1000/2.36972995,5821,0.09,.035,.2,.96
    else:
        d,teff0,ebv0,esig,emax,r0=1000/7.23789763,4397,.032,.025,.054,.66
    m=read_catalog(tic,'mass')
    v=read_catalog(tic,'wise')
    mags=np.array([m['Jmag'],m['Hmag'],m['Kmag'],v['W1mag'],v['W2mag']],float)
    irflux=np.array([bands[b][2] for b in IR])*10**(-.4*mags)
    g,z,sz=pd.read_csv(f'{tic}_xp.csv').values.T
    bins=np.concatenate(([345,365,385,405,425],np.arange(450,1001,25)))
    def bin_flux(f):
        return np.array([np.mean(f[(g>=a)&(g<b)]) for a,b in zip(bins,bins[1:])])
    data=np.r_[bin_flux(z),irflux]
    fitmask=np.r_[bins[:-1]>=425,np.ones(5,bool)]
    fracerr=np.r_[np.full(len(bins)-1,.035),np.full(5,.045)]
    summary=[]
    prof=[]
    for met in GRID:
        allspec=[]
        for temp in TS:
            m=fits.getdata(f'raw/{met}_{temp}.fits')
            wave=m['WAVELENGTH'].astype(float)/10
            allspec.append(.01*m['g45'].astype(float))
        spec=interp1d(TS,np.array(allspec),axis=0)
        av1=ccm89(np.clip(wave*10,1000,33000),3.1,3.1)
        # infrared extension beyond 3.3 μm
        av1[wave>3300]*=(wave[wave>3300]/3300)**-1.61
        def model(p):
            t,r,ebv=p
            f=spec(t)*(r*RSUN_PC/d)**2*10**(-.4*av1*ebv)
            pred=np.r_[bin_flux(np.interp(g,wave,f)),[band_flux(b,wave,f) for b in IR]]
            return pred,f
        def residuals(p):
            pred,f=model(p)
            return np.r_[((pred/data-1)/fracerr)[fitmask],(p[0]-teff0)/200,(p[2]-ebv0)/esig]
        result=least_squares(residuals,[teff0,r0,ebv0],bounds=([4000,.4,0],[6250,1.4,emax]))
        t,r,e=result.x
        pred,f=model(result.x)
        fu,nu=[band_flux('GALEX.'+b,wave,f)*1e6 for b in ['FUV','NUV']]
        summary.append(dict(tic=tic,metal=met,d_pc=d,teff_K=t,radius_sun=r,ebv=e,chi2_eff=np.sum(result.fun**2),
                            opt_ir_rms=np.sqrt(np.mean((pred[fitmask]/data[fitmask]-1)**2)),
                            blue_ratio_345_365=data[0]/pred[0],FUV_uJy=fu,NUV_uJy=nu,
                            TESS_Jy=band_flux('TESS.Red',wave,f),XP_TESS_total_Jy=band_flux('TESS.Red',g,z)))
        for k,b in enumerate([f'{a}–{b} nm' for a,b in zip(bins,bins[1:])]+IR):
            prof.append(dict(tic=tic,metal=met,band=b,fitted=fitmask[k],unit='Jy' if b in IR else 'W/m2/nm',
                             obs=data[k],model=pred[k],ratio=data[k]/pred[k]))
    return summary,prof
if __name__=='__main__':
    allres=[fit(tic) for tic in targets]
    for k,name in enumerate(['sed_summary','sed_comparison']):
        out=pd.DataFrame(sum([r[k] for r in allres],[]))
        out.to_csv(name+'.csv',index=False)
        if not k:print(out.to_string(index=False))
