"""Gaia DR4 error renormalisation, FoV only. Credit ESA/Gaia/DPAC/CU5.
Source https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization
These data were prepared by Saad Ahmed and Dafydd Wyn Evans.
"""
from pathlib import Path
import zipfile
import numpy as np
from functools import lru_cache

@lru_cache(maxsize=3)
def bins(band):
    name={'g':'Gfov','bp':'Bp','rp':'Rp'}[band.lower()]
    with zipfile.ZipFile(Path(__file__).with_name('coefficients.zip')) as z:
        with z.open('dr4-coefficients-for-photometric-error-renormalization/AdditionalErrors'+name+'.csv') as f:
            mag,add=np.loadtxt(f,delimiter=',',skiprows=1,usecols=[0,1],unpack=True)
    assert np.all(np.diff(mag)>0) and np.all(add>=0)
    return mag,add

def renorm(mag,err,band='g'):
    """Use the corresponding DR4 magnitude and raw epoch flux error (electrons/s).
    Interpolate within the table, clamp outside it and add in quadrature.
    """
    mag=np.ma.asarray(mag,dtype=float).filled(np.nan)
    e=np.ma.asarray(err,dtype=float).filled(np.nan)
    a=np.interp(mag,*bins(band))
    return np.where((e>0)&np.isfinite(e)&np.isfinite(mag),np.hypot(e,a),np.nan)
