"""Adaptive scrambled Sobol integration, including whole-host deletions.

The fitted proposal affects computational efficiency only. All retained
points are fresh. Each point is weighted by the native prior divided by
the full Gaussian mixture proposal, even when it came from a single
stratum. The original prior is always represented explicitly.
"""
from dataclasses import dataclass
from pathlib import Path
import hashlib,os,json,math
import numpy as np
from scipy.special import ndtri,logsumexp,softmax
from scipy.stats import qmc
from population_fit import MODELS,Spec
import orbits as o

BATCH=2048
FLOOR=1.e-260
QVER=hashlib.sha256(Path(__file__).read_bytes()+Path(__file__).with_name(
    'population_fit.py').read_bytes()+o.VERSION.encode()).hexdigest()[:16]

def standard(d,m,seed):
    rng=qmc.Sobol(d=d,scramble=True,seed=int(seed)%2**32)
    return ndtri(np.clip(rng.random_base2(m=m),2.**-48,1.-2.**-48))

def moments(z,v):
    w=softmax(v)
    center=w@z
    diff=z-center
    cov=(diff*w[:,None]).T@diff
    a,u=np.linalg.eigh(.5*(cov+cov.T))
    return center,(u*np.clip(a,.015,5.))@u.T

def proposal(m,seed,mu,cov):
    d=len(mu)
    L=np.linalg.cholesky(cov)
    # Independent Owen-style linear scrambles for fixed-size strata.
    factors=[(3,None),(1,1.12),(2,2.5),(3,.68)]
    group=[]
    for j,(k,s) in enumerate(factors):
        z=standard(d,m-k,seed+936997*j)
        if s is not None:z=mu+z@(L*np.sqrt(s)).T
        group.append(z)
    z=np.vstack(group)
    assert len(z)==2**m
    logdet=2*np.log(np.diag(L)).sum()
    q=np.sum(((z-mu)@np.linalg.inv(L).T)**2,axis=1)
    p=-.5*np.sum(z*z,axis=1)
    den=[(-k*np.log(2.)+(p if s is None else -.5*(logdet+d*np.log(s)+q/s))) for k,s in factors]
    logratio=p-logsumexp(np.stack(den),axis=0)
    assert logratio.max()<=np.log(8.)+1e-12
    return z,logratio

def evaluate(bank,spec,z,ratio):
    val=np.empty((len(z),len(bank.rows)))
    correction=np.empty(len(z))
    for j in range(0,len(z),BATCH):
        sub=slice(j,j+BATCH)
        params=spec.transform(z[sub])
        val[sub]=params.evaluate(bank)
        correction[sub]=params.correction()
    assert np.isfinite(val).all()
    with np.errstate(divide='ignore'):
        prior=np.log(correction)+ratio
    # Record points affected by the lower floor. Check their mass in both
    # the main and every deleted posterior, never their unweighted count alone.
    small=(val<=FLOOR)
    ll=np.log(np.maximum(val,FLOOR))
    lw=ll.sum(axis=1)+prior
    assert np.isfinite(lw.max())
    return lw,ll,small

def adapt(bank,spec,m,seed):
    z=standard(spec.dim,m,seed)
    v=evaluate(bank,spec,z,0.)[0]
    stages=[]
    for j in range(2):
        mu,S=moments(z,v)
        stages.append(1./np.sum(softmax(v)**2))
        if j==0:
            z,r=proposal(m,seed+34345219,mu,S)
            v=evaluate(bank,spec,z,r)[0]
    return mu,S,stages

def deletions(lw,ll,bad,vals):
    # Integrate the n+1 products on exactly the same quadrature rule.
    d=lw[:,None]-ll
    normal=logsumexp(d,axis=0)
    weights=np.exp(d-normal)
    hits=bad.sum(axis=1)
    m=(weights*(hits[:,None]-bad.astype(int)>0)).sum(axis=0)
    return dict(loo_Z=normal-np.log(len(lw)),loo_metrics=weights.T@vals,
           loo_ess=1./(weights**2).sum(0),loo_max=weights.max(0),loo_invalid=m)

def reduce(bank,spec,z,ratio):
    lw,ll,small=evaluate(bank,spec,z,ratio)
    params=spec.transform(z)
    F=params.cdf([.10,.40],15.)
    Y=params.cdf(spec.solar,o.JS)[:,0]
    delta=F[:,1]-F[:,0]
    v=softmax(lw)
    checks=np.column_stack([params.b>0,Y<.05,delta,params.b])
    return dict(z=z,lw=lw,ratio=ratio,full_Z=logsumexp(lw)-np.log(len(lw)),
           invalid=v@small.any(axis=1),ess=1./(v@v),maxweight=v.max(),
           **deletions(lw,ll,small,checks))

def atomic(f,**kw):
    f.parent.mkdir(parents=True,exist_ok=True)
    tmp=f.with_suffix('.'+str(os.getpid())+'.partial.npz')
    np.savez_compressed(tmp,**kw)
    tmp.replace(f)

@dataclass
class Fit:
    spec: Spec
    rows: object
    eps: list
    proposal_info: tuple
    name: str
    @property
    def params(self):return self.spec.transform(np.vstack([e['z'] for e in self.eps]))
    @property
    def weights(self):return softmax(np.concatenate([e['lw'] for e in self.eps]))
    @property
    def logs(self):return np.array([e['full_Z'] for e in self.eps])
    @property
    def logZ(self):return logsumexp(self.logs)-np.log(len(self.eps))
    @property
    def logdeleted(self):return np.stack([e['loo_Z'] for e in self.eps])
    @property
    def pointwise(self):return self.logZ-logsumexp(self.logdeleted,axis=0)+np.log(len(self.eps))
    @property
    def replicate_scores(self):return self.logs[:,None]-self.logdeleted
    @property
    def actual_loo(self):
        v=softmax(self.logdeleted,axis=0)
        return np.sum(v[...,None]*np.stack([e['loo_metrics'] for e in self.eps]),axis=0)
    def diagnostics(self):
        n=len(self.eps[0]['lw'])
        v=self.weights
        per=np.stack([e['loo_ess'] for e in self.eps])
        W=softmax(self.logdeleted,axis=0)
        min_ess=np.min(1./((W**2/per).sum(0)))
        lmax=np.max(W*np.stack([e['loo_max'] for e in self.eps]))
        bad=np.max((W*np.stack([e['loo_invalid'] for e in self.eps])).sum(0))
        return dict(model=MODELS[self.spec.law],case=self.name,trend=self.spec.slope,
             n=len(self.rows),samples=n*len(self.eps),scrambles=len(self.eps),
             pilot1_ess=self.proposal_info[2][0],pilot2_ess=self.proposal_info[2][1],
             ess=1./(v@v),max_weight=v.max(),loo_min_ess=min_ess,loo_max_weight=lmax,
             bad_mass=softmax(self.logs)@np.array([e['invalid'] for e in self.eps]),
             loo_bad_mass=bad,log_Z=self.logZ,log_Z_mcse=se(self.logs))

def se(a,axis=0):
    return np.std(a,axis=axis,ddof=1)/np.sqrt(np.shape(a)[axis])

def fit(bank,spec,name,seed,m=13,reps=4,pilot=12,cache=True,extra='',verbose=False):
    digest=hashlib.sha256(bank.table)
    if bank.inside is not None:digest.update(bank.inside)
    key=(QVER,name,spec,seed,m,pilot,bank.shape,extra,digest.hexdigest(),
         tuple(zip(bank.rows.orbit,bank.rows.states)))
    folder=o.TMP/'fits'/hashlib.sha256(repr(key).encode()).hexdigest()[:20]
    target=folder/'proposal.npz'
    if cache and target.exists():
        with np.load(target) as z:
            mu,cov,pilots=(z[g] for g in ('mu','cov','pilots'))
    else:
        mu,cov,pilots=adapt(bank,spec,pilot,seed)
        if cache:atomic(target,mu=mu,cov=cov,pilots=pilots,key=repr(key))
    eps=[]
    for r in range(reps):
        target=folder/('replica_'+str(r)+'.npz')
        if cache and target.exists():
            with np.load(target) as z:part=dict(z)
        else:
            z,q=proposal(m,seed+83074229+1282427*r,mu,cov)
            part=reduce(bank,spec,z,q)
            if cache:atomic(target,**part)
        eps.append(part)
        if verbose:print(name,MODELS[spec.law],spec.slope,r+1,reps,round(float(part['full_Z']),5),
                         int(part['ess']),round(float(part['loo_ess'].min())),flush=True)
    return Fit(spec,bank.rows,eps,(mu,cov,pilots),name)

def compare(full,null):
    assert full.spec.base()==null.spec and list(full.rows.orbit)==list(null.rows.orbit)
    d=full.pointwise-null.pointwise
    rep=full.replicate_scores-null.replicate_scores
    n=len(d)
    return dict(delta_elpd=d.sum(),elpd_se=np.sqrt(n)*np.std(d,ddof=1),elpd_mcse=se(rep.sum(axis=1)),
                log_BF=full.logZ-null.logZ,log_BF_mcse=se(full.logs-null.logs),
                win_hosts=int((d>0).sum()))
