"""Model inter-epoch velocity systematics using normal scale mixtures.

Every likelihood uses a single Keck centroid reduction. No reduction is
multiplied by its derivatives. An optional third object is used strictly
as a conditional calibrator with an independent velocity zero point.
"""
from klike import *
from kseries import gls
from scipy.special import logsumexp
from functools import lru_cache
def basis(f):
    # Eliminate the arbitrary velocities of A and B first. Then project
    # the night-to-night shift and the B-specific shift in this metric.
    W,z=f.initialize(0.,common=0.)
    E=np.c_[f.m-.5,f.k*(f.m-.5)]
    R=W@E
    return W,z,R,(R.T@R)
def control(rule,noise):
    # Conditional variant assumes this M dwarf has only 0.4 km/s of
    # additional differential astrophysical variation. A broader variant
    # deliberately weakens that hypothesis.
    q=Star('compB',rule,noise)
    x,C,_=gls(q.y,q.cov,np.c_[np.ones(len(q.y)),q.m])
    return x[1],C[1,1]
def model(D,u,logw,ref=None):
    # D is the 2x2 precision of the two shifts induced by the spectra.
    # Posterior precision and mean of the shared shift given the control.
    y=0.
    if ref is None:
        t=np.zeros(len(u));tau=np.full(len(u),.35**-2)
    else:
        y,err,intrinsic=ref
        s=err+intrinsic**2+u*u
        t=y/s;tau=.35**-2+1./s
        v=s+.35**2
        logw=logw-.5*(np.log(v)+y*y/v)
    logw=logw-logsumexp(logw)
    prior=np.zeros((len(u),2,2));prior[:,0,0]=tau;prior[:,1,1]=u**-2
    K=D[None]+prior
    C=np.linalg.inv(K)
    a=logw+.5*(np.linalg.slogdet(prior)[1]-np.linalg.slogdet(K)[1]-t*t/tau+C[:,0,0]*t*t)
    return np.stack((a,C[:,0,0]*t,C[:,0,1]*t,.5*C[:,0,0],C[:,0,1],.5*C[:,1,1]))
@lru_cache(None)
def scales(n=40):
    # Unit measure normalized on each given interval. The Cauchy is
    # integrated over its own uniform quantile, avoiding a tail cut.
    x,w=np.polynomial.legendre.leggauss(n)
    v=(x+1.)*.5
    z=np.log(w*.5)
    out={'hlog':(.25*24.**v,z),'hcauchy':(np.tan(np.pi*.5*v),z)}
    from scipy.special import ndtri
    for name,r in [('hsmall',1.),('hhalf',1.5),('hlarge',3.)]:
        # Direct quadrature over 0..9 sigma. Splitting the integration
        # makes the small-noise end precise for the largest scale.
        u=np.r_[v,1.+8.*v]
        out[name]=(r*u,np.r_[z,z+np.log(8.)]-.5*u*u)
    return out
def integrate_k(f,P,N,rule='main',noise='std',n=40,verify=True):
    W,z,R,D=basis(f)
    cm=control(rule,noise)
    options=scales(n).copy()
    for name,ss in [('s05',.5),('s075',.75),('s1',1.),('s125',1.25),('s15',1.5),('s175',1.75),
                   ('s2',2.),('s225',2.25),('s25',2.5),('s3',3.),('s35',3.5),('s4',4.),('s5',5.),('drift',np.hypot(5.,1.5))]:
        options[name]=(np.array([ss]),np.zeros(1))
    M={key:model(D,*val)for key,val in options.items()}
    for ref,extra in [('analog',.4),('uncertain',2.)]:
        M[ref]=model(D,*options['hhalf'],(*cm,extra))
    # Positive and negative orbital nodes have equal prior weight.
    seq=[];checks=[]
    for pred in (P,N):
        q=(f.z-pred)@W.T
        a,b=(q@R).T
        l=z-.5*np.sum(q**2,axis=1)
        c=np.c_[np.ones(len(l)),a,b,a*a,a*b,b*b]
        result={}
        for name,co in M.items():
            if co.shape[1]==1:result[name]=l+c@co[:,0]
            else:
                z1=l.copy()
                for j in range(0,len(l),4096):
                    s=slice(j,j+4096)
                    z1[s]+=logsumexp(c[s]@co,axis=1)
                result[name]=z1
        if verify:
            for name in ('s05','s15','s25','drift'):
                check=f.density(pred[:48],options[name][0][0])
                checks.append(max(abs(check-result[name][:48])))
            # Direct conditional distribution given the calibrator for
            # one representative noise level, independently check shifts.
            for x in (1.,3.):
                v=cm[1]+.4**2+x*x
                mu=cm[0]*.35**2/(.35**2+v)
                var=1./(.35**-2+1./v)
                direct=f.density(pred[:20]+mu*(f.m-.5),x,common=np.sqrt(var))
                fast=l[:20]+c[:20]@model(D,np.array([x]),np.zeros(1),(*cm,.4))[:,0]
                checks.append(max(abs(fast-direct)))
        seq.append(result)
    out={k:np.logaddexp(seq[0][k],seq[1][k])-np.log(2.)for k in seq[0]}
    if not verify:return out
    assert max(checks)<1.e-7,max(checks)
    alt=integrate_k(f,P[:128],N[:128],rule,noise,2*n,False)
    quad=max(max(abs(v-out[k][:128]))for k,v in alt.items())
    assert quad<.002,quad
    return out,{key:seq[0][key]-seq[1][key]for key in ['s15','hhalf','analog','drift']},dict(c0=cm[0],se0=np.sqrt(cm[1]),hyper_error=max(checks),quadrature_scale=quad)
