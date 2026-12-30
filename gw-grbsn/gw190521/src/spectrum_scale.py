"""What luminosity scale is suggested by the pre-event SDSS spectrum?

Use narrow window medians, not a spectral decomposition. Both corrections are
population averages. This diagnostic supplies context, never the thermal cap.
"""
import hashlib
import numpy as np
from astropy.io import fits
from astropy.cosmology import Planck15
from phot import DATA,RES,rows,write,Z
from raw_ztf import RA,DEC
from brightness import atten
from thermal import maxF

def spectrum():
    path=DATA/'sdss.fits'
    rec=next(q for q in rows('origins.csv',RES) if q['file']=='data/aux/spectra/sdss.fits')
    assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256']
    with fits.open(path) as f:
        hdr=f[0].header
        assert (hdr['PLATEID'],hdr['MJD'],hdr['FIBERID'])==(1987,53765,452)
        assert hdr['BUNIT']=='1E-17 erg/cm^2/s/Ang'
        spec=f['SPECOBJ'].data[0]
        sep=np.hypot((spec['PLUG_RA']-RA)*np.cos(np.radians(DEC)),spec['PLUG_DEC']-DEC)*3600
        assert sep<.3 and abs(spec['Z']-Z)<1.e-6 and spec['CLASS'].strip()=='QSO'
        a=f['COADD'].data
        wave=10.**a['loglam'].astype(float)
        flux=a['flux'].astype(float)*1.e-17
        ok=np.isfinite(flux)&(a['ivar']>0)&(a['and_mask']==0)
        return wave,flux,ok,float(sep)

def run():
    wave,flux,ok,sep=spectrum()
    dist=Planck15.luminosity_distance(Z).to_value('cm')
    out=[]
    for center,bc in [(3000.,5.15),(5100.,9.26)]:
        for width in [50.,100.,25.,200.]:
            in_window=abs(wave/(1.+Z)-center)<width/2.
            keep=in_window&ok
            assert keep.sum()>=10
            for ebv in [.0115,0.]:
                scale=4*np.pi*dist**2
                y=wave[keep]*flux[keep]*scale/atten(.1*wave[keep],ebv)
                L=np.median(y)
                out.append(dict(plate=1987,mjd=53765,fiber=452,separation_arcsec=sep,
                          rest_A=center,width_A=width,ebv=ebv,n=int(keep.sum()),excluded=int((~ok&in_window).sum()),
                          lambda_Llambda=L,mean=np.mean(y),mad=np.median(abs(y-L)),bc=bc,
                          scale_erg_s=L*bc,ratio_to_1e48=L*bc/1.e48,flux_bound=maxF(L*bc)))
    write('historical_spectrum.csv',out)
    print(out[0],out[8])
if __name__=='__main__':run()
