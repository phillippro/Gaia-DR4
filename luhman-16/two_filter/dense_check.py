"""Independent dense-matrix likelihood, Kepler model and SciPy cross-check."""
import argparse
from itertools import product
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
from model import (AMP, BENCH, DIR, Injection, LL, MODELS, TARGET, VAR, YEAR,
                   geometry, initialise, join, noise, survey)


class Dense:
    def __init__(self, d):
        by_type = {}
        for block in np.unique(d['block']):
            idx = np.flatnonzero(d['block']==block)
            tag = tuple(d['rows'][idx, 0].astype(int))
            by_type.setdefault(tag, []).append(idx)
        self.items = []
        for tag, indices in by_type.items():
            ix = np.array(indices)
            dim = len(tag)
            hst = tag[0]==2
            labels = np.array(list(product((0,1),repeat=2 if hst else dim)))
            bad = np.repeat(labels,2,axis=1) if hst else labels
            lp = np.log(np.where(labels,.05,.95)).sum(axis=1)
            err = d['rows'][ix,5]
            base = np.eye(dim)*(err[:,None,:]**2+(9. if hst else 900.)*bad)[...,None]
            diff = np.zeros((6,dim,dim))
            if hst:
                diff[3,:2,:2] = diff[4,2:,2:] = np.eye(2)
                diff[5] = np.kron(np.ones((2,2)),np.eye(2))*int(d['shared'])
                cross = d['rho']*err[:,0]*err[:,2]
                base[:,:,:2,2:] = base[:,:,2:,:2] = cross[:,None,None,None]*np.eye(2)
            else:
                diff[2] = 1.
                for k,component in enumerate(tag):
                    diff[component,k,k] = 1.
            self.items.append((ix,base,diff,lp,bad))

    def evaluate(self,r,v,details=False):
        ll, weighted, score = 0.,np.empty_like(r),np.zeros(6)
        if details:
            W = np.zeros((len(r),len(r)))
            good = np.empty_like(r)
        for ix,base,diff,lp,bad in self.items:
            cov = base+np.einsum('a,aij->ij',v,diff)
            inv = np.linalg.inv(cov)
            g = np.einsum('bkij,bj->bki',inv,r[ix])
            chi = np.einsum('bki,bi->bk',g,r[ix])
            terms = lp-.5*(chi+np.linalg.slogdet(2*np.pi*cov)[1])
            norm = logsumexp(terms,axis=1)
            pr = np.exp(terms-norm[:,None])
            weighted[ix] = np.einsum('bk,bki->bi',pr,g)
            gram = g[..., :,None]*g[...,None,:]-inv
            score += .5*np.einsum('bk,bkij,aij->a',pr,gram,diff)
            ll += norm.sum()
            if details:
                W[ix[:,:,None],ix[:,None,:]] = np.einsum('bk,bkij->bij',pr,inv)
                good[ix] = pr@(1-bad)
        if details:
            return ll,W,score,good
        return ll,weighted,score


def prediction(d,p):
    """Predict one or many binary states. Supports complex-step derivatives."""
    typ,_,t,u,v = d['rows'][:,:5].T
    period,e,tp,q = np.moveaxis(p[...,:4],-1,0)[...,None]
    M = (t-tp)*2*np.pi/period
    E = M.copy()
    for _ in range(14):
        E -= (E-e*np.sin(E)-M)/(1-e*np.cos(E))
    pos = np.stack((np.cos(E)-e, np.sqrt(1-e**2)*np.sin(E)),axis=-1)
    xy = pos@np.swapaxes(p[...,9:13].reshape(*p.shape[:-1],2,2),-1,-2)
    frac = np.where(typ==2,1.,np.where(typ==0,-q,1.)/(1+q))
    result = frac*(u*xy[...,0]+v*xy[...,1])+p[...,4:9]@d['rows'][:,6:].T
    j = np.arange(len(t)-d['ng'])%4
    result[...,d['ng']:] += p[...,13+j]
    if d['drift']:
        result[...,d['ng']:] += p[...,17+j]*(t[d['ng']:]+2.)
    return result


def jacobian(d,p):
    # Only four elements are nonlinear.
    basis = np.eye(len(p))
    J = prediction(d,p+1.e-18j*basis[:4]).imag/1.e-18
    z = basis[4:].copy()
    z[:,:4] = p[:4]
    return np.vstack((J,prediction(d,z))).T


def template(d,h,period):
    typ,_,t,u,v = d['rows'][:,:5].T
    w = np.exp(2j*np.pi*YEAR*t/period)
    w[typ==1-h] = 0.
    if not h:
        w[typ==2] *= -1.
    return np.column_stack(((u*w).real,(u*w).imag,(v*w).real,(v*w).imag))


def independent_fit(d,dense,y,host,period,wide):
    # QR coordinates are computed once for scaling only.
    X = template(d,host,period) if host>=0 else np.empty((len(y),0))
    size = d['np']
    binary = d['solution'][:size]
    p0 = np.r_[binary,np.zeros(X.shape[1])]
    J = np.column_stack((jacobian(d,binary),X))
    transform = np.linalg.inv(np.linalg.qr(J*np.sqrt(d['diag'][:,1,None]))[1])
    scale = np.array([.2,.2,.5,.06,.12,.03])
    initial = np.ones(6) if wide else np.array([.2,.1,.7,0.,.07,0.])
    x0 = np.r_[np.zeros(len(p0)),initial/scale]

    def fun(x):
        p = p0+transform@x[:-6]
        r = y-prediction(d,p[:size])-X@p[size:]
        ll,w,score = dense.evaluate(r,scale*x[-6:])
        j = np.column_stack((jacobian(d,p[:size]),X))
        return -ll,-np.r_[transform.T@(j.T@w),score*scale]

    bounds = [(None,None)]*len(p0)+[(0.,None)]*6
    if not d['shared']:
        bounds[-1] = (0.,0.)
    result = minimize(fun,x0,method='L-BFGS-B',jac=True,bounds=bounds,
                      options=dict(ftol=1.e-13,gtol=1.e-7,maxiter=1600,maxls=60))
    if not result.success:
        raise RuntimeError(result.message)
    p = p0+transform@result.x[:-6]
    if not (12.<p[0]<60. and .001<p[1]<.85 and -2.<p[2]<3. and .3<p[3]<3.):
        raise ValueError('Reference fit outside orbital bounds')
    return -result.fun,p,scale*result.x[-6:],result.nfev


def main():
    from reduce import tsv
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=DIR/'work/publish/reference.tsv')
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True,exist_ok=True)
    rows = []
    for variant in ('joint','combined','clean'):
        d = initialise(join(**MODELS[variant]))
        dense = Dense(d)
        examples = [('observed',d['y'])]
        for law in ('grouped','mixture'):
            y,s = noise(d,law,81,0,2)
            for h in (0,1):
                inj = Injection(d,geometry(81,0,2),s,h,TARGET)
                examples.append((law+'_'+'AB'[h],inj.add(y,BENCH)[h]))
        for tag,y in examples:
            r = survey(d,y)
            h,k = r['audit'][0,:2].astype(int)
            per = r['peaks'][0,h,k,0]
            for i,(host,period) in enumerate([(-1,TARGET),(0,TARGET),(1,TARGET),(h,per)]):
                st = r['states'][0,i]
                sol = [independent_fit(d,dense,y,host,period,w) for w in (False,True)]
                ll,p,v,_ = max(sol,key=lambda z:z[0])
                rows.append(dict(variant=variant,data=tag,model=('null','A','B','peak')[i],
                                 host='AB-'[host],period_d=period if host>=0 else '',
                                 compiled_ll=st[LL],scipy_ll=ll,delta_2loglike=2*(ll-st[LL]),
                                 delta_P_yr=p[0]-st[0],max_delta_var_mas2=np.max(abs(v-st[VAR])),
                                 scipy_evaluations=sum(x[-1] for x in sol)))
            print(variant,tag,'max absolute difference',
                  max(abs(x['delta_2loglike']) for x in rows[-4:]),flush=True)
    tsv(args.out,rows)


if __name__=='__main__':
    main()
