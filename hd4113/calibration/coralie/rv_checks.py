"""Additional velocity error and activity models with exact Gaussian marginalization.

A fixed covariance shape may couple exposures within an era. Diagonalize the
shape including quoted errors once, then add sampled scalar white jitter.
All offsets are integrated out before taking ratios. These are perturbations
of one inventory and do not measure the evidence between data inventories.
"""
import json
import numpy as np
from scipy.special import logsumexp
from dataset import assemble, records, OUTPUT
from predictions import read, q
from stress import describe, show


def marginal(r, j, cov, check=False):
    """Log score for a uniform offset prior. Constants cancel for matched rows."""
    eigen, basis = np.linalg.eigh(cov)
    assert eigen.min() > 0.
    offset = basis.sum(axis=0)
    ans = []
    for start in range(0,len(j),420):
        s=slice(start,start+420)
        err = r[s] @ basis
        v = eigen + j[s,None]**2
        w = 1./v
        scale = w @ (offset**2)
        fit = (w*err) @ offset / scale
        rss = np.sum(w*(err-fit[:,None]*offset)**2,axis=1)
        ans.append(-.5*(np.log(scale)+np.log(v).sum(1)+rss))
    out = np.concatenate(ans)
    if check:
        for i in [0,len(j)//2,len(j)-1]:
            c=cov+np.eye(len(cov))*j[i]**2
            design=np.column_stack([np.ones(len(c)),r[i]])
            a=design.T @ np.linalg.solve(c,design)
            expected=-.5*(np.linalg.slogdet(c)[1]+np.log(a[0,0])+a[1,1]-a[0,1]**2/a[0,0])
            np.testing.assert_allclose(expected,out[i],rtol=0.,atol=1.e-8)
    return out


def orbit_check(d, logw):
    t=d['Tp_b']+20*d['P_b']
    idx=np.argsort(t)
    w=np.exp(logw-logsumexp(logw))
    return np.interp([.025,.16,.50,.84,.975],np.cumsum(w[idx])-.5*w[idx],t[idx]).tolist()


def run():
    case='extended'
    d=read(case)
    m=assemble(case)
    with np.load(OUTPUT/f'{case}_noise_residuals.npz') as f:
        assert str(f['matrix'])==m.meta['matrix_sha256']
        np.testing.assert_array_equal(d['P_b'],f['P_b'])
        np.testing.assert_array_equal(d['parallax'],f['parallax'])
        res=f['r'][:,m.rows[:,1]==0]
    rows=m.rows[m.rows[:,1]==0]
    terms={}
    changes={}
    out=OUTPUT/f'{case}_rv_checks.json'
    def add(label,value):
        terms[label]=terms.get(label,0.)+value
    for group,(instrument,key) in enumerate(zip(m.meta['n_rv'],m.meta['rv_keys'])):
        mask=rows[:,4]==group
        r=res[:,mask]
        t,e=rows[mask,0],rows[mask,3]
        formal=np.diag(e**2)
        jitter=d['J_'+key]
        base=marginal(r,jitter,formal,True)
        dt=abs(t[:,None]-t)
        if key.startswith('C'):
            archive=sorted((a for a in records() if a['era']==instrument and a['ok']),
                            key=lambda row:row['values'][0])
            np.testing.assert_array_equal([x['values'][0] for x in archive],t)
            covariates=['bis_kms','contrast','fwhm_kms','berv_kms']
            x=np.array([[float(a[k]) for k in covariates] for a in archive])
            x=(x-x.mean(0))/x.std(0)
            # Unit standard deviation within each instrumental era. The
            # Gaussian slope priors are defined in m/s per standard deviation.
            for label,A in [('berv',x[:,3:]),('line_shape',x[:,:3]),('shape_berv',x),
                            ('contrast',x[:,1:2])]:
                strength=5.
                w=marginal(r,jitter,formal+strength**2*A@A.T,True)-base
                add(label,w)
                if label=='contrast' and key=='C14':add('C14_contrast',w)
            if key=='C98':
                b=t>=2451545.
                add('omit_1999',marginal(r[:,b],jitter,formal[np.ix_(b,b)],True)-base)
                b=t>t.min()+.5
                add('omit_first',marginal(r[:,b],jitter,formal[np.ix_(b,b)],True)-base)
        for s,tau in [(1.,5.), (2.,5.), (1.,30.)]:
            label='exp_%g_%g'%(s,tau)
            add(label,marginal(r,jitter,formal+s*s*np.exp(-dt/tau),True)-base)
        # In this experiment total variance is unchanged. Half the fitted
        # excess variance is common to exposures from the same night.
        A=(t[:,None].astype(int)==t[None,:].astype(int)).astype(float)
        if len(np.unique(t.astype(int)))<len(t):
            # Whiten by the quoted errors, which vary between exposures.
            # The remaining matrix is I + j^2 D^-1/2 B D^-1/2.
            B=.5*(np.eye(len(A))+A)
            L=np.linalg.cholesky(B)
            v,U=np.linalg.eigh(np.linalg.solve(L,np.linalg.solve(L,formal).T).T)
            C=np.linalg.solve(L.T,U)
            X=C.sum(0)
            scores=[]
            for start in range(0,len(jitter),420):
                sl=slice(start,start+420)
                z=r[sl]@C
                var=v+jitter[sl,None]**2
                w=1./var
                W=w@(X*X)
                rr=z-(((z*w)@X)/W)[:,None]*X
                scores.append(-.5*(np.log(W)+2*np.log(np.diag(L)).sum() + np.log(var).sum(1)+(rr*rr*w).sum(1)))
            alt=np.concatenate(scores)
            for i in [11,1050]:
                mat=formal+B*jitter[i]**2
                rhs=np.column_stack([np.ones(len(B)),r[i]])
                a=rhs.T@np.linalg.solve(mat,rhs)
                dense=-.5*(np.linalg.slogdet(mat)[1]+np.log(a[0,0])+a[1,1]-a[0,1]**2/a[0,0])
                np.testing.assert_allclose(dense,alt[i],rtol=0,atol=1.e-8)
            add('shared_half_nightly',alt-base)
        print(instrument,len(t),'checked',flush=True)
    for name,lw in terms.items():
        a=describe(d,lw)
        a['T2027_BJD_TDB']=orbit_check(d,lw)
        a['shift_hr']=24*(a['T2027_BJD_TDB'][2]-np.median(d['Tp_b']+20*d['P_b']))
        changes[name]=a
        show(name,a)
    out.write_text(json.dumps(dict(case=case,results=changes),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    run()
