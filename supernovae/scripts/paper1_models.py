"""Simulate observer-frame spectra for a rest-frame blackbody continuum."""
from pathlib import Path
import numpy as np
import pandas as pd
from paper1_inputs import CACHE

Z=.2326
RV=3.1
GRID=CACHE/'xp_models.npz'


def ccm89(wave,ebv):
    """Cardelli et al. 1989, restricted to 300-1200 nm, foreground only."""
    x=1000./wave
    y=x-1.82
    a=np.polynomial.polynomial.polyval(y,[1,.17699,-.50447,-.02427,.72085,.01979,-.77530,.32999])
    b=np.polynomial.polynomial.polyval(y,[0,1.41338,2.28305,1.07233,-5.38434,-.62251,5.30260,-2.09002])
    a=np.where(x<1.1,.574*x**1.61,a)
    b=np.where(x<1.1,-.527*x**1.61,b)
    a=np.where(x>=3.3,1.752-.316*x-.104/((x-4.67)**2+.341),a)
    b=np.where(x>=3.3,-3.090+1.825*x+1.206/((x-4.62)**2+.263),b)
    return ebv*(RV*a+b)


def model(wave,temp,ebv=.03):
    # Scale is the dereddened F_lambda at observed 550 nm, W m^-2 nm^-1.
    arg=1.438776877e7*(1+Z)/temp
    f=(550/wave)**5*np.expm1(arg/550)/np.expm1(arg/wave)
    return 1.e-19*f*10**(-.4*ccm89(wave,ebv))


def build(path=GRID):
    import gaiaxpy
    print('Building GaiaXPy DR4 coefficient grid',gaiaxpy.__version__,flush=True)
    wave=np.arange(300.,1201.)
    temp=np.geomspace(4000,1.e6,56)
    ebvs=[.03,0.,.06]
    fs=[model(wave,t,e) for e in ebvs for t in temp]
    frames=pd.DataFrame(dict(source_id=np.arange(1,len(fs)+1),flux=fs))
    m,_=gaiaxpy.simulate(frames,wave,save_file=False,disable_info=True)
    assert list(m.source_id)==list(frames.source_id)
    out={'temp':temp,'ebvs':ebvs,'version':gaiaxpy.__version__}
    for b in ['bp','rp']:
        out[b]=np.vstack(m[b+'_coefficients']).reshape((len(ebvs),len(temp),-1))
        assert np.isfinite(out[b]).all()
    path.parent.mkdir(exist_ok=True,parents=True)
    np.savez(path,**out)
    print('Saved',path)


if __name__=='__main__':
    build()


def physical_grid(grid):
    """Remove GaiaXPy's additive catalogue offset before using superposition.

    The DR4 simulator returns catalogue-like coefficients. Its anti-correction
    must not be multiplied by source amplitude or repeated for each basis
    vector. The difference fit models the linear component; variations of the
    catalogue offset with total source brightness are a separate sensitivity.
    """
    from gaiaxpy.input_reader.input_correction import prepare_corrections, correct_coefficients
    corr=prepare_corrections()
    d=dict(grid)
    for b in ('bp','rp'):
        a=grid[b]
        d[b]=np.stack([correct_coefficients(x,corr[b],b) for x in a.reshape(-1,a.shape[-1])]).reshape(a.shape)
    return d
