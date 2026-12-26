"""Learn one partial offset coefficient exclusively from leave-star-out training."""
from pathlib import Path
import os, sys, hashlib
import numpy as np
import pandas as pd
import envelope as eg
UP=Path(os.environ.get('TAU_STUDY',eg.R.parent/'independent_validation')).resolve()
sys.path.insert(0,str(UP))
import study as st
from calibrate import eligible
def lock():
    assert st.digest(eg.R/'Offset_plan.md')==(eg.R/'Offset_plan.sha256').read_text().split()[0]
    st.lock()

def make(s,extra=None):
    ones=np.ones(len(s.g))
    return (s.held(extra),s.held(ones if extra is None else np.c_[extra,ones]))
def moments(s,F,m,b):
    # Return E[e0^2], E[e0*(e1-e0)], E[(e1-e0)^2] for each calibration.
    w=np.zeros((len(b),F[0].shape[1]))
    w[:,m]=1.
    w[:,2]=-b[:,:4]@s.H
    w[:,3:]=-b[:,4:]
    A,B=F[0],F[1]-F[0]
    def q(x,y):
        return ((w@(x.T@y/len(x)))*w).sum(1)
    M=np.column_stack([q(A,A),q(A,B),q(B,B)])
    e0,e1=(st.errors(E,s,b[0],m) for E in F)
    eg.check(M[0],[e0@e0/len(e0),e0@(e1-e0)/len(e0),(e1-e0)@(e1-e0)/len(e0)],1e-6)
    return M
def loss(M,x):
    return M[...,0]+x*(2*M[...,1]+x*M[...,2])
def normalize(M):
    S=loss(M,0)+loss(M,1)
    assert (S>0).all()
    return M/S[...,None]
def choose(U):
    assert (U[...,2]>0).all()
    return np.clip(-U[...,1]/U[...,2],0.,1.)

def preserve(s,baseline=None):
    """A second offset estimate which annihilates the 385.2-day columns.

    The folded matrix has the two responses, a constant, and external calibration
    features. The same estimator is applied to all of them before linear combination.
    """
    A=eg.wave(s.a,eg.DAYS)[0]
    W=np.c_[s.X,A]
    ones=np.ones(len(W))
    E=baseline if baseline is not None else s.held()
    Q=np.zeros_like(E)
    D=np.zeros((len(W),len(W)))
    for j,g in enumerate(np.unique(s.g)):
        keep=s.g!=g
        X=W[keep]
        assert np.linalg.matrix_rank(np.c_[X,ones[keep]])==W.shape[1]+1
        u=ones[keep]-X@np.linalg.lstsq(X,ones[keep],rcond=None)[0]
        assert u@u>1e-8
        row=u/(u@u)
        D[np.ix_(~keep,keep)]=row
        Z=np.column_stack([s.fold[j],ones,s.Z])
        Q[~keep]=row@Z[keep]
    eg.check(D@W,0.,1e-7)
    eg.check(D@ones,1.,1e-7)
    return (E,E-E[:,2,None]*Q),D
def train(p,m,F,indices):
    # Row 0 is the non-bootstrap solution. Hold all copies out together.
    # Accumulate both rules while the calibration coefficients are in memory.
    U={name:np.zeros((len(indices),3)) for name in F}
    base={name:[] for name in F}
    for j,i in enumerate(p.train):
        s=p.stars[i]
        n=np.sum(indices==i,axis=1)
        value={name:np.zeros_like(u) for name,u in U.items()}
        for mult in np.unique(n):
            if mult==0:continue
            ii=np.flatnonzero(n==mult)
            chunk=indices[ii]
            leave=chunk[chunk!=i].reshape(len(ii),len(p.train)-mult)
            assert not np.any(leave==i)
            b=np.vstack([st.fit(p,m,'visits',a,excluded=[i]) for a in np.array_split(leave,1+len(leave)//600)])
            if mult==1:
                assert ii[0]==0
                eg.check(b[0],st.fit(p,m,'visits',p.train[p.train!=i]))
            for name,frames in F.items():
                M=moments(s,frames[j],m,b)
                value[name][ii]=normalize(M)
                if mult==1:base[name].append(M[0])
        for name in F:U[name]+=n[:,None]*value[name]
        if (j+1)%10==0:print(st.METHODS[m],j+1,'training stars',flush=True)
    out={}
    for name in F:
        h=U[name]/len(p.train)
        orig=np.array(base[name])
        eg.check(h[0],normalize(orig).mean(0))
        lam=choose(h)
        assert np.all(loss(h,lam)<=np.minimum(loss(h,0.),loss(h,1.))+1e-10)
        out[name]=orig,lam,h
    return out

def main():
    lock()
    assert st.digest(eg.R/'Preservation_plan.md')==(eg.R/'Preservation_plan.sha256').read_text().split()[0]
    p=st.original()
    assert len(p.train)==58
    assert all(p.stars[j].sid not in (st.BETA,st.TAU) for j in p.train)
    plain=[make(p.stars[i]) for i in p.train]
    alt=[preserve(p.stars[i],plain[j][0])[0] for j,i in enumerate(p.train)]
    F={'offset':plain,'preserve':alt}
    idx=np.vstack([p.train,np.random.default_rng(st.TRAIN_SEED).choice(p.train,(st.BOOT,len(p.train)))])
    assert idx.shape==(10001,58)
    sets={name:([],[],[]) for name in F}
    for m,key in enumerate(st.METHODS):
        fits=train(p,m,F,idx)
        for mode,(A,x,U) in fits.items():
            log,draws,point=sets[mode]
            draws.append(pd.DataFrame(dict(method=key,draw=np.arange(len(x)),fraction=x,
                  loss_fixed=loss(U,0.),loss_free=loss(U,1.),loss_mixed=loss(U,x))))
            ids=[p.stars[i].sid for i in p.train]
            tab=pd.DataFrame(dict(method=key,source_id=ids,cv_fixed=np.sqrt(loss(A,0)),cv_mixed=np.sqrt(loss(A,x[0])),
                      cv_free=np.sqrt(loss(A,1)),M00=A[:,0],M01=A[:,1],M11=A[:,2]))
            for name,n in [('all',58),('no_orbit',48),('screened',31)]:
                sub=eligible(p,name)[p.train].astype(bool)
                assert sum(sub)==n,(name,sum(sub))
                tab['loss_'+name]=sub.astype(int)
                h=normalize(A[sub]).mean(0)
                a=choose(h)
                log.append(dict(method=key,loss_stars=name,n=n,fraction=a,loss_fixed=loss(h,0.),loss_mixed=loss(h,a),
                        loss_free=loss(h,1.)))
            point.append(tab)
            print(mode,key,'fraction, 95% resampling percentiles',x[0],np.quantile(x[1:],[.025,.975]),flush=True)
    for mode,(log,draws,point) in sets.items():
        eg.save(mode+'_training',pd.concat(point,ignore_index=True))
        eg.save(mode+'_draws',pd.concat(draws,ignore_index=True))
        eg.save(mode+'_rules',log)
        print(pd.DataFrame(log).round(5).to_string(index=False))
if __name__=='__main__':main()
