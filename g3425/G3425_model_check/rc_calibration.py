"""Run from the G3425_joint_fit.zip extraction, with directory of matches.csv as argument."""
import numpy as np
import pandas as pd
import sys
from pathlib import Path
from scipy.special import logsumexp
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d
wd=Path("."); stars=pd.read_csv(wd/'matches.csv',dtype={'source_id':str})
Z=np.linspace(-.4,.4,1601)
def calibration(sample,scale,random,extra):
    """Log-normal common distance scale and robust two-component residual likelihood."""
    t=np.linspace(-5,5,161)
    loglike=-.5*t[:,None]**2+np.zeros((len(t),len(Z)))
    for r in sample.itertuples():
        true=r.external_plx*np.exp(-scale*t[:,None])
        # Shift the published magnitude/colour correction differentially, leaving its absolute zero free.
        residual=r.parallax-true - (r.tentative_parallax_bias-(-.065734))-Z
        sigma=np.hypot(r.parallax_error,random*true)
        wide=np.hypot(sigma,.30)
        loglike+=np.logaddexp(np.log(.95/sigma)-.5*(residual/sigma)**2,
                               np.log(.05/wide)-.5*(residual/wide)**2)
    lp=logsumexp(loglike,axis=0)
    p=np.exp(lp-lp.max())
    if extra:p=gaussian_filter1d(p,extra/(Z[1]-Z[0]),mode='constant',truncate=8)
    dev=-2*np.log(np.maximum(p/p.max(),1e-280))
    cdf=np.cumsum(p)/p.sum()
    return PchipInterpolator(Z,dev),np.interp([.16,.50,.84],cdf,Z),Z[np.argmax(p)]
