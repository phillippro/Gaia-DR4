"""Fixed-period ExoFit test on the calibrated Tau Ceti transit astrometry.

This reproduces the project's two reductions using the supplied package.
No period, eccentricity or model-detection probability is estimated here.
"""
from open_exofit import BASE, exofit
from exofit.astrometry import profile_thiele_innes,design
from exofit.orbit import G,MJ_MS,DAY,AU
from exofit.data import Dataset
from exofit.notebook.astrometry_figure_data import astrometry_figure_data,scan_series_data
from dataclasses import replace
import numpy as np
import pandas as pd
from scipy.optimize import brentq

EPOCH=2457936.875
P=385.2
MSTAR=0.812
D=BASE/'data'
METHODS=('median','weighted')


def read(name):
    return pd.read_csv(D/(name+'.tsv'),sep='\t',dtype=dict(transit_id=str),float_precision='round_trip')


def save(name,d):
    pd.DataFrame(d).to_csv(D/(name+'.tsv'),index=False,sep='\t',float_format='%.16g')


def close(x,y,atol=1.e-8):
    np.testing.assert_allclose(x,y,rtol=0.,atol=atol)


def rms(x):
    return np.sqrt(np.mean(np.asarray(x)**2))


def basis(x,p=P):
    angle=2*np.pi*(x['time']-EPOCH)/p
    v=np.column_stack([x['north'],x['east']])
    return np.column_stack([v*np.cos(angle[:,None]),v*np.sin(angle[:,None])])


def geom_corr(x,p=P):
    # Multiple correlation, not a Pearson coefficient between posterior samples.
    X=design(x,EPOCH)
    M=X[:,[0,1,3,4]]
    def partial(y):
        return y-M@np.linalg.lstsq(M,y,rcond=None)[0]
    u=partial(X[:,2])
    B=partial(basis(x,p))
    fit=B@np.linalg.lstsq(B,u,rcond=None)[0]
    return np.linalg.norm(fit)/np.linalg.norm(u)


def fit(data,keep=None,p=P):
    if keep is None:
        keep=np.ones(len(data.y),bool)
    train=replace(data,x={k:a[keep] for k,a in data.x.items()},y=data.y[keep],err=data.err[keep])
    # ExoFit's nine-parameter circular solution and a nested 5p fit use unit
    # relative weights for visits in BOTH reductions. The CCD weights differ.
    x=design(data.x,EPOCH)
    v0=np.linalg.lstsq(x[keep],train.y,rcond=None)[0]
    v,model=profile_thiele_innes(train,p,0.,0.,EPOCH)
    A=np.column_stack([x,basis(data.x,p)])
    close(model,A[keep]@v)
    close(np.linalg.lstsq(A[keep],train.y,rcond=None)[0],v)
    y0=data.y-x@v0
    y1=data.y-A@v
    return v0,v,y0,y1


def elements(coefs,plx,p=P):
    # ExoFit TI output is [Ncos,Ecos,Nsin,Esin]. With column vectors
    # (north,east), the apparent stellar ellipse is R(node) D R(phase).
    M=np.asarray(coefs).reshape(2,2).T
    u,s,vt=np.linalg.svd(M)
    a,b=s
    ix=np.sign(np.linalg.det(u))
    iy=np.sign(np.linalg.det(vt))
    U=u@np.diag([1.,ix])
    V=np.diag([1.,iy])@vt
    close(U@np.diag([a,ix*iy*b])@V,M)
    inc=np.degrees(np.arccos(np.clip(ix*iy*b/a,-1.,1.)))
    node=np.degrees(np.arctan2(U[1,0],U[0,0]))%360
    phase=np.degrees(np.arctan2(V[1,0],V[0,0]))%360
    if node>=180.:
        node-=180.
        phase=(phase+180.)%360.
    # The dark-secondary parameterization is only a mapping back to the
    # fitted stellar photocentre for ExoFit's physical forward model.
    def semimajor(mj):
        mass=mj*MJ_MS
        rel=(G*(MSTAR+mass)*(p/(2*np.pi))**2)**(1/3.)
        return plx*rel*mass/(MSTAR+mass)
    mass=brentq(lambda m:semimajor(m)-a,0.,200.,xtol=1.e-13)
    k=2*np.pi*AU/DAY/p*np.sqrt(a*a-b*b)/plx
    return dict(alpha=a,minor=b,incl=inc,node=node,phase_star=phase,
                companion_M0=(phase+180)%360.,equivalent_mjup=mass,implied_K=k)


def physical(data,v,p=P):
    info=elements(v[5:],v[2],p)
    c={key:val for key,val in zip(['astro.x','astro.y','astro.parallax','astro.pmra','astro.pmdec'],v[:5])}
    c.update({'star.mass':MSTAR,'b.period':p,'b.ecc':0.,'b.omega':0.,'b.incl':info['incl'],
       'b.node':info['node'],'b.M0':info['companion_M0'],'b.mass':info['equivalent_mjup']})
    cfg=dict(methods=['gaia'],planets=['b'],time_scale='tcb',epoch=EPOCH,parameters=c,
             photocentric=False,dynamics='keplerian',use_numba=False)
    # Systemic perspective already appears in the direction cosines and pf.
    model=exofit.JointFit(cfg,datasets=[data])
    q=model.parameters.initial
    sys=model.system(q)
    close(sys.orbits['b'].K,info['implied_K'])
    pred=model.predict(data,system=sys)
    close(pred,design(data.x,EPOCH)@v[:5]+basis(data.x,p)@v[5:])
    return info,model,q


def make_data(g,y,method):
    x={k:g[k].to_numpy().copy() for k in ('time','east','north','pf','group')}
    m=dict(input_kind='absolute',band='G',planets=['b'],fit_jitter=False)
    return Dataset('gaia',method,'Gaia DR4',m,x,np.asarray(y),np.ones(len(g)))


