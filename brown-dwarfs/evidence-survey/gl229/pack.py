"""Compress just the selected high-resolution spectral orders and atmosphere.
Bring compact science arrays to the fitting jobs. Full public FITS stay separate.
"""
from inputs import *
def pack():
    with np.load(F/'combined.npz') as z:
        a={k:z[k] for k in ['WAVE','FLUX','ERR','QUAL']}
    with np.load(D.parent/'hirise'/'reference.npz') as z:
        sky={k:z[k] for k in ['skyx','wet','dry']}
    # Per-detector logarithmic wavelength is smooth; keep coefficients only.
    x=C*np.log(a['WAVE'])
    t=np.linspace(-1.,1.,2048)
    X=np.polynomial.chebyshev.chebvander(t,7)
    cf=x@np.linalg.pinv(X).T
    err=np.max(abs(cf@X.T-x))
    print('km/s compression error',err)
    assert err<.001
    for tag,ii in enumerate([np.arange(3,9),np.arange(9,15)]):
        y,e=a['FLUX'][:,ii],a['ERR'][:,ii]
        ok=(np.isfinite(y)&np.isfinite(e)&(e>0)&(a['QUAL'][:,ii]==0))
        med=np.nanmedian(np.where(ok,y,np.nan),axis=-1,keepdims=True)
        assert (med>0).all()
        flux=np.where(ok,y/med,0.).astype('f4')
        error=np.where(ok,e/med,0.).astype('f4')
        use=(sky['skyx']>x[:,ii].min()-120.)&(sky['skyx']<x[:,ii].max()+120.)
        np.savez_compressed(D/('order%d.npz'%tag),segments=ii,cf=cf[:,ii],flux=flux,error=error,
                    **{k:v[use] for k,v in sky.items()})
        print(tag,sky['skyx'][use].size,np.median(np.diff(sky['skyx'][use])),np.sum(ok))
if __name__=='__main__':pack()

