"""Shared sample, period grid and C++ bindings for the two-filter range study."""
import ctypes as ct
from functools import lru_cache
import json
import os
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
sys.path.insert(0,str(PARENT))
from model import (ARRAY, BENCH, D, I, KEEP, LL, MODELS, NIT, SEED, TARGET, VAR,
                   WIDTH, YEAR, Injection, digest, evaluate, geometry, head,
                   initialise, join, lib, noise, scale, wave)
import run as single
from reduce import MIN_POWER, crossing, tsv, wilson

ARCHIVE = HERE/'work'
PUB = ARCHIVE/'publish'
LAWS = ('grouped','mixture')
OLD = (10.,20.,28.31,40.,62.29,80.,100.,125.,150.,182.625,TARGET,
       250.,300.,335.,365.25,400.)
LANDMARKS = tuple(sorted(OLD+(15.,30.,45.90605839,60.)))
SEARCH_GRID = np.round(1/np.linspace(1/400,.1,960),9)
PERIODS = np.unique(np.r_[SEARCH_GRID,LANDMARKS,np.arange(10.,401.,10.),214.])
CORE = np.array([x for x in PERIODS if x not in LANDMARKS])
SPARSE = np.array(LANDMARKS)
GRID = {'landmarks':SPARSE,'dense':CORE}
NAMES = ('P_yr','q','plx','gaia_A','gaia_B','gaia_shared','F814W','F606W','hst_shared')


def encode(path,doc):
    return json.dumps(doc,indent=2,sort_keys=True,allow_nan=False)+'\n'


def record(path,doc):
    path.parent.mkdir(parents=True,exist_ok=True)
    text = encode(path,doc)
    if path.exists():
        if path.read_text()!=text:
            raise ValueError(f'Run specification changed for {path}. Choose a new directory.')
    else:
        path.write_text(text)


def store_npz(path,**arrays):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp = path.with_suffix(f'.{os.getpid()}.tmp')
    with tmp.open('wb') as stream:
        np.savez_compressed(stream,**arrays)
    tmp.replace(path)


def fingerprints(names):
    return {name:digest(HERE/name) for name in names}


def sample(variant):
    d = initialise(join(**MODELS[variant]))
    if variant=='joint':
        if (d['ng']!=155 or len(d['rows'])!=203 or len(d['raw'])!=1432
                or len(d['visits'])!=12 or 1+int(np.ceil(5*d['span']*(.1-1/400)))!=960):
            raise ValueError('Two-filter sample changed')
    return d


@lru_cache(None)
def exact_lib():
    f = ct.CDLL(str(HERE/'exact.so'))
    f.exact_spectrum.argtypes = [I,I,ARRAY,I,I,D,I,ARRAY,ARRAY,I,ARRAY,ARRAY,ARRAY,ARRAY,ct.POINTER(I)]
    f.exact_spectrum.restype = I
    return f


def spectrum(d,values,states,periods):
    y = np.ascontiguousarray(np.atleast_2d(values),dtype=float)
    x = np.ascontiguousarray(np.atleast_2d(states),dtype=float)
    p = np.ascontiguousarray(periods,dtype=float)
    n,m = len(y),len(p)
    if (x.shape!=(n,WIDTH) or y.shape!=(n,len(d['y'])) or p.shape!=(m,)
            or min(n,m)<1 or not np.isfinite(x).all() or not np.isfinite(y).all()
            or not ((p>=10.)&(p<=400.)).all()):
        raise ValueError('Invalid spectrum inputs')
    result = np.empty((n,m,2))
    diag = np.empty((n,3))
    fail = (I*2)()
    if exact_lib().exact_spectrum(*head(d),n,y,d['starts'],m,p,x,result,diag,fail):
        raise RuntimeError(f'Spectrum at draw {fail[0]}, period {p[fail[1]//2]}')
    if not np.isfinite(result).all() or result.min()<-1.e-7:
        raise ValueError('Invalid exact scores')
    return result,diag


def search(d,values,period,keep=KEEP):
    """Call the release solver with the user-selected period in its target slot."""
    y = np.ascontiguousarray(np.atleast_2d(values),dtype=float)
    n = len(y)
    if (y.shape!=(n,len(d['y'])) or not n or not np.isfinite(y).all()
            or not 10<=period<=400 or keep not in (0,4,KEEP,2*KEEP)):
        raise ValueError('Invalid survey inputs')
    states = np.zeros((n,4,WIDTH))
    peaks = np.full((n,2,keep,4),np.nan)
    audit = np.zeros((n,5))
    blank = np.empty(0)
    failed = I(-1)
    if lib().survey(*head(d),n,y,d['starts'],keep,period,states,peaks,audit,0,
                    blank,ct.byref(failed)):
        raise RuntimeError(f'Failed fit at period {period} day, draw {failed.value}')
    if (not np.isfinite(states).all() or not np.isfinite(peaks).all()
            or (states[:,:,VAR]<0.).any() or (audit[:,4]!=2*keep).any()
            or (states[:,1:3,LL]<states[:,0:1,LL]-1.e-7).any()):
        raise ValueError('Invalid survey result')
    if keep:
        np.testing.assert_allclose(2*(states[:,3,LL]-states[:,0,LL]),
                                   peaks[...,2].max(axis=(1,2)),rtol=0.,atol=1.e-7)
    return states,peaks,audit


def peak_list(peaks,keep=KEEP):
    n = len(peaks)
    h,k = np.divmod(peaks[:,:,:keep,2].reshape(n,-1).argmax(axis=1),keep)
    z = peaks[np.arange(n),h,k]
    return z[:,2],h,z[:,0],k+1


def targeted(s):
    return 2*(s[:,1:3,LL]-s[:,0:1,LL])


def refit_changes(s,h):
    null,alt = s[:,0],s[:,1+h]
    return np.array([abs(alt[:,0]-null[:,0])>1.e-7,
                     abs(alt[:,8]-null[:,8])>1.e-7,
                     np.max(abs(alt[:,13:17]-null[:,13:17]),axis=1)>1.e-7,
                     np.max(abs(alt[:,VAR]-null[:,VAR]),axis=1)>1.e-8]).T


def cp_upper(k,n,alpha=.05):
    from scipy.stats import beta
    return float(beta.isf(alpha,k+1,n-k)) if k<n else 1.


def threads():
    return int(os.environ.get('SLURM_CPUS_PER_TASK','1'))
