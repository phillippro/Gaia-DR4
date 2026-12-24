"""Marginalize independent Gaia jitter before changing the CCD error distribution.
Also evaluate additional, orbit-correlated Hipparcos noise using conditional draws.
"""
from dataset import assemble,OUTPUT
from predictions import read,stats,take,q,table
from predictive import compute
from stress import describe,show
from tails import likelihoods
from scipy.special import logsumexp
import argparse,json
import numpy as np

def residuals(case,d,m):
    cache=OUTPUT/f'{case}_noise_residuals.npz'
    if cache.is_file():
        with np.load(cache) as f:
            if (str(f['matrix'])==m.meta['matrix_sha256'] and np.array_equal(d['P_b'],f['P_b'])
                    and np.array_equal(d['parallax'],f['parallax'])):return f['r']
    rr=[]
    for i in range(0,len(d['star']),144):
        rr.append(compute(m.rows,m.meta,take(d,slice(i,i+144)))[1])
    res=np.vstack(rr)
    np.savez_compressed(cache,matrix=m.meta['matrix_sha256'],P_b=d['P_b'],parallax=d['parallax'],r=res)
    return res

def jitter_integral(r,e,g,j,order=64,limit=.7):
    """log marginal normal likelihood relative to u=0 at fixed transit jitter j.
    Includes both variance determinant factors and the normalized half-normal prior.
    """
    first=np.r_[0,np.flatnonzero(g[1:]!=g[:-1])+1]
    assert len(np.unique(g))==len(first)
    reduce=lambda a:np.add.reduceat(a,first,axis=-1)
    sq=r*r;J=j[:,None]**2
    def score(u):
        w=1/(e*e+u*u)
        D=1.+J*reduce(w)
        return .5*(np.log(w).sum()-(np.log(D)-J*reduce(r*w)**2/D).sum(1)-sq@w)
    x,w=np.polynomial.legendre.leggauss(order)
    nodes=.5*limit*(x+1.)
    lm=np.log(.5*limit*w*np.sqrt(2/np.pi)/.1)-.5*(nodes/.1)**2
    base=score(0.)
    values=np.array([score(t)+a for t,a in zip(nodes,lm)])
    return logsumexp(values,axis=0)-base

def hip_weights(r,e,g,j,x):
    """Rank-one covariance addition x^2 per spacecraft orbit, errors in mas."""
    z=0.
    for group in np.unique(g):
        idx=g==group
        w=1./(e[idx]**2+j[:,None]**2)
        den=1.+x*x*w.sum(1)
        z+=.5*(x*x*((r[:,idx]*w).sum(1))**2/den-np.log(den))
    return z

def run(case='extended',stride=1):
    info=stats(case)['sampling']
    m=assemble(info['source'],info['case'])
    assert m.meta['matrix_sha256']==info['matrix'] and m.meta['hip'] and m.shared and m.fit_ccd
    d=take(read(case),slice(None,None,stride))
    assert len(set(np.unique(d['chain'],return_counts=True)[1]))==1
    result={}
    out=OUTPUT/f'{case}_noise.json'
    n=len(d['P_b'])
    res=residuals(case,d,m)
    def record(label,lw):
        a=describe(d,lw);show(label,a)
        result[label]=a
        out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        np.savez_compressed(OUTPUT/f'{case}_weights_{label}.npz',logw=lw,chain=d['chain'],step=d['step'])
    gx=m.rows[:,1]==1;hx=m.rows[:,1]==2
    e,h=m.rows[hx,3],m.rows[hx,4];J=d['J_Hip'];R=res[:,hx]
    for x in [1.,2.]:
        w=hip_weights(R,e,h,J,x)
        for i in [11,100,1029]:
            # Check the grouped identity against dense covariance matrices.
            C=np.diag(e**2+J[i]**2)
            V=C+x*x*(h[:,None]==h)
            f=lambda a:np.linalg.slogdet(a)[1]+R[i]@np.linalg.solve(a,R[i])
            np.testing.assert_allclose(w[i],.5*(f(C)-f(V)),atol=1.e-8)
        record('hip_orbit_'+str(int(x)),w)
    r=res[:,gx];e,g=m.rows[gx,3],m.rows[gx,4]
    j=d['J_Gaia']*.001
    idx=np.r_[np.argsort(j)[-96:],np.arange(0,n,137)]
    for order in [64,96,128,192]:
        err=jitter_integral(r[idx],e,g,j[idx],order)-jitter_integral(r[idx],e,g,j[idx],order*2,limit=1.2)
        if abs(err).max()<1.e-5:break
    print('marginal jitter',order,max(abs(err)),flush=True)
    assert abs(err).max()<1.e-5
    result['quadrature']={'order':order,'max_log_error':max(abs(err))}
    result['n']=n
    chunks=[slice(i,i+180) for i in range(0,n,180)]
    correction=np.concatenate([jitter_integral(r[s],e,g,j[s],order) for s in chunks])
    record('formal_gaussian',-correction)
    for nu in [6,4,10]:
        k=32
        check=likelihoods(r[idx],e,g,j[idx],nu,k)-likelihoods(r[idx],e,g,j[idx],nu,2*k)
        assert max(abs(check))<1.e-5
        result['quadrature']['t'+str(nu)]=float(max(abs(check)))
        w=np.concatenate([likelihoods(r[s],e,g,j[s],nu,k) for s in chunks])-correction
        record('t'+str(nu),w)
    # RV tail test with the formal and instrumental scales in quadrature.
    # Keep the normal jitter priors and the fitted offsets when taking the ratio.
    from scipy.special import gammaln
    for nu in [6,10]:
        weight=np.zeros(n)
        for k,name in enumerate(m.meta['rv_keys']):
            ix=(m.rows[:,1]==0)&(m.rows[:,4]==k)
            zz=res[:,ix]**2/(m.rows[ix,3]**2+d['J_'+name][:,None]**2)
            const=gammaln(.5*(nu+1))-gammaln(.5*nu)-.5*np.log(.5*nu)
            weight+=np.sum(const+.5*zz-.5*(nu+1)*np.log1p(zz/nu),axis=1)
        record('rv_t'+str(nu),weight)
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--case',default='extended');cli.add_argument('--stride',type=int,default=1)
    run(**vars(cli.parse_args()))
