"""Replace normal CCD errors by exact Student-t densities via importance weighting.
Integrate the conditional per-transit shift. Always retain the posteriors for the
linear parameters during reweighting (no plug-in posterior means).
"""
import argparse, json
import numpy as np
from scipy.special import roots_hermitenorm,logsumexp,gammaln
from predictions import make,read,take,OUTPUT
from predictive import compute
from sensitivity import summarize

def likelihoods(r,err,g,jitter,nu=6,order=24):
    # r is n_draw x n_obs. The Gaussian shared shift is marginalized analytically
    # in the denominator, by Gauss-Hermite quadrature in the Student numerator.
    start=np.r_[0,np.flatnonzero(g[1:]!=g[:-1])+1]
    B=lambda ar:np.add.reduceat(ar,start,axis=-1)
    w=1./err**2
    D=1+jitter[:,None]**2*B(w)
    quad=B(r*r*w)-jitter[:,None]**2*B(r*w)**2/D
    lg=-.5*(quad+np.log(D))
    # Same scale and normalizing factors for the errors and powers of 2*pi.
    if nu:
        const=r.shape[1]*(gammaln(.5*(nu+1))-gammaln(.5*nu)-np.log(.5*nu)/2)
    else:const=0.
    z,a=roots_hermitenorm(order)
    vals=[]
    for shift,weight in zip(z,a/np.sqrt(2*np.pi)):
        t=(r-jitter[:,None]*shift)**2*w
        if nu:density=B(np.log1p(t/nu))*(-.5*(nu+1))
        else:density=B(t)*(-.5)
        vals.append(density+np.log(weight))
    return const+np.sum(logsumexp(np.array(vals),axis=0)-lg,axis=1)

def run(stride=2,case='main'):
    # No independent CCD variance for this model. Student tails allow the
    # empirical scatter to exceed formal errors even within a single transit.
    m=make(case);g=m.rows[:,1]==1
    assert m.meta['gaia']=='ccd' and not m.fit_ccd and m.shared
    data=take(read(case),slice(None,None,stride))
    assert len(np.unique(np.unique(data['chain'],return_counts=True)[1]))==1
    n=len(data['star'])
    path=OUTPUT/(case+'_tails.npz')
    r=[];order=32
    group=m.rows[g,4];err=m.rows[g,3]
    if path.is_file():
        with np.load(path) as f:
            assert np.array_equal(data['step'],f['step']) and np.array_equal(data['chain'],f['chain'])
            r=f['r']
    else:
        for start in range(0,n,192):
            d=take(data,slice(start,start+192))
            r.append(compute(m.rows,m.meta,d)[1][:,g])
        r=np.vstack(r)
        np.savez_compressed(path,r=r,step=data['step'],chain=data['chain'])
    J=data['J_Gaia']*.001
    # Include the 96 largest shared jitters in numerical accuracy checks.
    inspect=np.r_[np.argsort(J)[-96:],np.arange(0,n,133)]
    result={}
    for nu in [6,4,10]:
        error=likelihoods(r[inspect],err,group,J[inspect],nu,order)-likelihoods(r[inspect],err,group,J[inspect],nu,order*2)
        gaussian=likelihoods(r[inspect],err,group,J[inspect],None,order*2)
        print('df',nu,'max absolute log integration errors',np.max(abs(error)),np.max(abs(gaussian)),flush=True)
        logw=[]
        for start in range(0,n,192):
            s=slice(start,start+192)
            logw.extend(likelihoods(r[s],err,group,J[s],nu,order))
        logw=np.array(logw)
        q=summarize(data,logw)
        q['max_log_difference']=float(max(abs(error)))
        q['max_log_gauss_difference']=float(max(abs(gaussian)))
        q['split_retro']=[]
        for j in range(4):
            mask=data['chain']%4==j
            q['split_retro'].append(np.dot(np.exp(logw[mask]-logsumexp(logw[mask])),data['mutual'][mask]>90))
        result[nu]=q
        print(nu,q['check'],q['i_b'],q['retro'],q['split_retro'],flush=True)
        (OUTPUT/'student.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        np.savez_compressed(OUTPUT/f'student{nu}.npz',logw=logw,chain=data['chain'],step=data['step'])
if __name__=='__main__':run()
