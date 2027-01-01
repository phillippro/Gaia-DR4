"""Read the recovered joint draws and construct reusable angular likelihoods."""
from pathlib import Path
from functools import lru_cache,cached_property
from dataclasses import dataclass
import ctypes as ct,hashlib,os,sys,subprocess
import numpy as np
import pandas as pd
from scipy.special import erf,ndtri
from scipy.optimize import brentq
from scipy.stats import rankdata

ROOT=Path(__file__).resolve().parents[1]
IN=ROOT/'inputs'
OUT=ROOT/'tables'
TMP=ROOT/'tmp'
for p in (OUT,TMP):p.mkdir(exist_ok=True,parents=True)
CFILE=Path(__file__).with_name('kernel.c')
VERSION=hashlib.sha256(CFILE.read_bytes()+Path(__file__).read_bytes()).hexdigest()[:14]
RAD=np.pi/180
JS=1.251865292
CAP=.94
WIDTHS=(.08,.25)
SMIN,SMAX=.2,60.
SPAN=np.log(SMAX/SMIN)
SOLAR=pd.read_csv(IN/'solar_elements.csv').set_index('planet').loc[['Jupiter','Saturn'],'e'].to_numpy()
LOGBASE=.025
SHAPE=(95,513,129)

def scale(a):return SMIN*np.exp(SPAN*np.asarray(a))

def fisher_cdf(angle,s):
    k=(RAD*np.asarray(s))**-2
    return np.expm1(-2*k*np.sin(.5*angle*RAD)**2)/np.expm1(-2*k)

def half_cdf(angle,s):
    return erf(angle/(np.sqrt(2.)*s))/erf(180./(np.sqrt(2.)*s))

def fisher(t,s):
    k=(RAD*np.asarray(s))**-2
    return np.sin(t)*k*np.exp(-2*k*np.sin(.5*t)**2)/(-np.expm1(-2*k))

def half(t,s):
    r=RAD*np.asarray(s)
    return np.sqrt(2./np.pi)*np.exp(-.5*(t/r)**2)/(r*erf(np.pi/(np.sqrt(2.)*r)))

def proposal(t,sym=False):
    def one(a):
        return (.225*.5*np.sin(a)+.252*fisher(a,1.4)+.423*fisher(a,16.)+.10*half(a,2.))
    return .5*(one(t)+one(np.pi-t)) if sym else one(t)

S5=brentq(lambda s:.25*fisher_cdf(JS,s)+.75*fisher_cdf(JS,12.)-.05,.1,8.)
F15=.25*fisher_cdf(15.,S5)+.75*fisher_cdf(15.,12.)
def cold_weight(s):return (F15-fisher_cdf(15.,12.))/(fisher_cdf(15.,s)-fisher_cdf(15.,12.))
S25=brentq(lambda s:cold_weight(s)*fisher_cdf(JS,s)+(1.-cold_weight(s))*fisher_cdf(JS,12.)-.025,.1,9.)
def reference(t,s=S5):
    b=cold_weight(s)
    return b*fisher(t,s)+(1.-b)*fisher(t,12.)

def predictors(e,name):
    if name=='maximum':return e.max(-1)
    if name=='rms':return np.sqrt(np.mean(e**2,axis=-1))
    if name=='inner':return e[...,0]
    if name=='outer':return e[...,1]
    if name=='minimum':return e.min(-1)
    if name=='mean':return e.mean(-1)
    if name=='high':return np.where(e.max(-1)>.40,.40,.10)
    raise ValueError(name)

def ecc_ratios(e,prior='shared'):
    """Ratios against independent uniform U(0,.94) priors on both orbits."""
    if prior=='uniform':return np.ones(e.shape[:-1]+(1,))
    if prior=='beta13':return np.prod(3*(1.-e/CAP)**2,axis=-1,keepdims=True)
    widths=WIDTHS
    if prior=='alternative':widths=(.05,.175)
    if prior=='broad':widths=(.12,.35)
    if prior not in ('shared','alternative','broad','independent'):raise ValueError(prior)
    b=np.array(widths)
    f=(CAP*np.sqrt(2./np.pi)/(b*erf(CAP/(np.sqrt(2.)*b))))*np.exp(-.5*(e[...,None]/b)**2)
    f=np.concatenate([f,np.ones_like(f[...,:1])],axis=-1)
    if prior=='independent':
        return np.stack([(f[...,0,i]*f[...,1,j]+f[...,0,j]*f[...,1,i])*.5
                              for i in range(3) for j in range(i,3)],axis=-1)
    return np.prod(f,axis=-2)

def coeff(w,prior):
    if prior in ('uniform','beta13'):return np.ones((len(w),1))
    if prior=='independent':
        return np.stack([(1. if i==j else 2.)*w[:,i]*w[:,j]
                         for i in range(3) for j in range(i,3)],axis=-1)
    return w

def prob_quant(x,w,p=(.025,.5,.975)):
    u=np.asarray(x).ravel()
    v=np.asarray(w,dtype=float).ravel()
    sel=v>0
    assert sel.any() and not (v<0).any() and np.isfinite(u[sel]).all()
    i=np.argsort(u[sel])
    y=v[sel][i]
    q=(np.cumsum(y)-.5*y)/y.sum()
    return np.interp(p,q,u[sel][i])

def rhat(x):
    """Split and folded rank diagnostic. The four ensembles are independent."""
    m=x.mean(axis=-1)
    n=m.shape[1]//2
    y=np.concatenate([m[:,:n],m[:,-n:]],axis=0)
    def rh(a):
        z=ndtri((rankdata(a)-.375)/(a.size+.25)).reshape(a.shape)
        w=z.var(axis=1,ddof=1).mean()
        b=z.mean(axis=1).var(ddof=1)
        if not w:return 1. if not b else np.inf
        return np.sqrt(1.-1./n+b/w)
    return max(rh(y),rh(abs(y-np.median(y))))

def roster(name='primary82'):
    a=pd.read_csv(IN/('checked.csv' if name.startswith('checked') else 'roster.csv'))
    v=a.loc[a['sample']==name].sort_values('host').reset_index(drop=True)
    assert len(v)>0 and v.host.is_unique
    return v

def read(r):
    with np.load(IN/'orbits'/r.orbit,allow_pickle=False) as z:
        assert tuple(z['key'])==(r.host,r.series,r.stage,r.run) and str(z['pair'])==r.pair
        assert tuple(int(z[k]) for k in ['n_rv','n_gaia','hip'])==(r.n_rv,r.n_gaia,r.hip)
        e=z['e']
        t,p=(z['t'],z['p']) if r.states==64 else (z['t16'],z['p16'])
        sym=r.run!='original'
        assert r.states in (16,64) and (not sym or r.states==64)
        assert e.shape[0]==4 and e.shape[-1]==2 and e.ndim==4
        assert e.shape[:-1]==t.shape[:-1] and t.shape==p.shape and t.shape[-1]**2==r.states//4
        assert ((0<=e)&(e<CAP)).all() and ((t>0)&(t<np.pi)).all()
        np.testing.assert_allclose(p.sum(-1),1.,atol=2.e-10,rtol=0)
        assert (p>=0).all()
        g=p/proposal(t,sym)
        assert np.isfinite(g).all()
        for k,field,s in [(1,'H5_reference',S5),(3,'H25_reference',S25)]:
            a=(reference(t,s)*g).sum(-1).mean(axis=(1,2))
            if r.states==16:
                np.testing.assert_allclose(a.mean(),getattr(r,field),rtol=5e-10,atol=1e-13)
            else:
                np.testing.assert_allclose(a,z['blocks'][k],rtol=5e-10,atol=1e-13)
    return e,t,g

def array(v):return np.ascontiguousarray(v,dtype=np.float64)

@lru_cache(None)
def lib():
    dest=TMP/('kernel_'+hashlib.sha256(CFILE.read_bytes()).hexdigest()[:16]+'.so')
    if not dest.exists():
        tmp=dest.with_suffix('.'+str(os.getpid())+'.so')
        subprocess.run([os.environ.get('CC','cc'),'-std=c99','-O3','-fPIC',
            '-dynamiclib' if sys.platform=='darwin' else '-shared',str(CFILE),'-lm','-o',str(tmp)],check=True)
        tmp.replace(dest)
    obj=ct.CDLL(str(dest))
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    obj.bin2.argtypes=[ct.c_int]*5+[arr]*5
    obj.bin2.restype=ct.c_int
    obj.evaluate.argtypes=[ct.c_int]*7+[arr]*7
    obj.evaluate.restype=ct.c_int
    return obj

@lru_cache(None)
def densities(ny,ns):
    t=LOGBASE*np.expm1(np.linspace(0.,np.log1p(180./LOGBASE),ny))*RAD
    s=scale(np.linspace(0.,1.,ns))
    return np.hstack([half(t[:,None],s),fisher(t[:,None],s)])

def tabulate(x,t,g,ef,shape):
    nx,ny,ns=shape
    a=array(x.reshape(-1)*((nx-1)/CAP))
    y=array(np.log1p(t/(RAD*LOGBASE))*((ny-1)/np.log1p(180./LOGBASE)))
    nb=ef.shape[-1]
    assert g.shape==t.shape and x.shape==t.shape[:-1]==ef.shape[:-1] and nx>=4 and ny>=4
    mat=np.zeros((nb,nx,ny))
    ret=lib().bin2(x.size,t.shape[-1],nb,nx,ny,a,y,array(ef),array(g/x.size),mat)
    assert ret==0
    # Most hosts occupy a small subset of the eccentricity grid.
    rows=mat.reshape(-1,ny)
    keep=np.any(rows!=0.,axis=1)
    vals=np.zeros((nb*nx,2*ns))
    vals[keep]=rows[keep]@densities(ny,ns)
    return vals.reshape(nb,nx,2,ns).transpose(2,3,1,0)

def restrict_g(e,t,g,event):
    if event=='all':return g
    if event=='inside':return g*(t<=15*RAD)
    if event=='aligned':return g*(t<=10*RAD)
    if event=='high':return g*(e.max(-1)>.4)[...,None]
    if event=='aligned_high':return g*(e.max(-1)>.4)[...,None]*(t<=10*RAD)
    if event=='solar_e':return g*(e.max(-1)<=SOLAR.max())[...,None]
    if event=='solar_both':return g*(e.max(-1)<=SOLAR.max())[...,None]*(t<=JS*RAD)
    if event=='low':return g*(e.max(-1)<=.1)[...,None]
    raise ValueError(event)

def build(r,predictor='maximum',prior='shared',event='all',shape=SHAPE,separate=False):
    base=IN/'orbits'/r.orbit
    label=(VERSION,predictor,prior,event,r.states,shape,separate)
    name=TMP/'kernels'/hashlib.sha256(repr(label).encode()).hexdigest()[:18]/base.name
    if name.exists() and name.stat().st_mtime_ns>=base.stat().st_mtime_ns:
        with np.load(name) as z:return z['values']
    e,t,g=read(r)
    x=predictors(e,predictor)
    ef=ecc_ratios(e,prior)
    g=restrict_g(e,t,g,event)
    if separate:
        v=np.stack([tabulate(u,w,a,f,shape) for u,w,a,f in zip(x,t,g,ef)])
    else:v=tabulate(x,t,g,ef,shape)
    name.parent.mkdir(parents=True,exist_ok=True)
    tmp=name.with_suffix('.'+str(os.getpid())+'.tmp.npz')
    np.savez_compressed(tmp,values=v)
    tmp.replace(name)
    return v

@dataclass
class Bank:
    table: np.ndarray
    rows: pd.DataFrame
    predictor: str='maximum'
    prior: str='shared'
    shape: tuple=SHAPE
    inside: object=None

    @classmethod
    def load(cls,sample='primary82',predictor='maximum',prior='shared',event='all',shape=SHAPE,
             replica=None,selection=False,rows=None):
        if rows is None:rows=roster(sample)
        def make(ev):
            def get(r):
                v=build(r,predictor,prior,ev,shape,replica is not None)
                return v[replica] if replica is not None else v
            return array(np.stack([get(r) for r in rows.itertuples()],axis=-1))
        if selection:assert event=='all'
        return cls(make(event),rows,predictor,prior,shape,make('inside') if selection else None)

    def select(self,rows):
        lookup={(v.orbit,v.states):i for i,v in enumerate(self.rows.itertuples())}
        idx=[lookup[r.orbit,r.states] for r in rows.itertuples()]
        return Bank(array(self.table[...,idx]),rows,self.predictor,self.prior,self.shape,
                    None if self.inside is None else array(self.inside[...,idx]))

    @cached_property
    def collapsed(self):
        # b=0 and no selection interaction, so sum the predictor basis once.
        return Bank(array(self.table.sum(axis=2,keepdims=True)),self.rows,self.predictor,self.prior,
                    (1,self.shape[1],self.shape[2]))

    def evaluate(self,law,u,w,anglecoeff,ratio=None):
        table=self.table[law]
        ns,nx,nb,nh=table.shape
        n=len(u)
        assert u.shape==(n,2 if law else nx)
        assert anglecoeff.shape==(n,nx,law+1)
        ew=coeff(w,self.prior)
        assert ew.shape==(n,nb) and (u>=0).all() and (u<=1).all()
        sel=ratio is not None
        if sel:
            assert self.inside is not None and ratio.shape==(nx,)
            inner=self.inside[law]
        else:
            inner=np.zeros(1);ratio=np.zeros(nx)
        out=np.empty((n,nh))
        ret=lib().evaluate(n,nh,nb,nx,ns,law,int(sel),table,inner,array(ew),
                             array(u),array(anglecoeff),array(ratio),out)
        assert ret==0 and np.isfinite(out).all()
        return out
