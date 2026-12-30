"""Compare withheld velocities of CD-35 2722 B with two frozen posterior predictions.

Use once per extraction that provides all supplied contrasts. The Doppler
observations used for the prior fits overlap. Do not combine the two scores.
All velocities and independent errors must use m/s. Give each new instrumental
calibration a group label. All groups have arbitrary intercepts. The differential
score integrates over the posterior of the host model, orbit and residual process.
"""
from score_future import D,design,read,dates
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from scipy.linalg import helmert
import argparse,csv,sys
def covariance(f,B):
    z=f['lower'+str(B)]
    i,j=np.tril_indices(6)
    L=np.zeros((len(z),6,6),dtype=float)
    L[:,i,j]=z
    if not (L.diagonal(axis1=1,axis2=2)>0.).all():raise ValueError('Invalid predicted noise')
    return L@L.transpose(0,2,1)
def bundles(v,B,reps=(0,1,2,3)):
    parts=[]
    for rep in reps:
        with np.load(D/('continuation_future_%s_%d.npz'%(v,rep))) as f:
            fields=('orbit','mean','cov','jitter','P','K','law','model')
            a={k:np.asarray(f[k+str(B)],float) for k in fields if k!='cov'}
            a['cov']=covariance(f,B)
            a.update(z=float(f['z'+str(B)]))
        parts.append(a)
    z=np.array([p['z'] for p in parts])
    out={k:np.concatenate([p[k] for p in parts]) for k in fields}
    out['lw']=np.concatenate([np.full(len(p['P']),p['z']-logsumexp(z)-np.log(len(p['P']))) for p in parts])
    out['Z']=logsumexp(z)-np.log(len(z))
    return out
def contrasts(ix,group):
    U=np.eye(6)[ix];rows=[]
    for name in np.unique(group):
        a=U[group==name]
        if len(a)>1:rows.append(helmert(len(a))@a)
    return np.vstack(rows)
def observed(pack,H,variance,process=True):
    g=pack['mean'] if process else pack['orbit']
    S=pack['cov'] if process else np.eye(6)[None]*pack['jitter'][:,None,None]**2
    Q=H@(S+np.diag(variance))@H.T
    mu=g@H.T
    return mu,Q,pack['lw']
def form(model):
    mu,Q,lw=model
    c=np.linalg.cholesky(Q)
    A=np.linalg.inv(c);K=A.transpose(0,2,1)@A
    norm=-np.log(np.diagonal(c,axis1=1,axis2=2)).sum(1)-.5*len(mu[0])*np.log(2.*np.pi)
    return K,norm+lw,mu
def score(y,model):
    # Subtract before taking the quadratic to avoid cancellation.
    Q,n0,mu=form(model)
    v=np.atleast_2d(y)
    res=[]
    for start in range(0,len(v),80):
        d=v[start:start+80,None,:]-mu[None,:,:]
        val=n0-.5*np.einsum('gni,nij,gnj->gn',d,Q,d,optimize=False)
        a=logsumexp(val,axis=1);w=np.exp(val-a[:,None])
        res.append(np.c_[a,(w*w).sum(1)**-1,w.max(1)])
    return np.vstack(res)
def evaluate(rows,extractions=('pub','seg90')):
    idx,y,s,g=design(rows)
    H=contrasts(idx,g)
    var=np.zeros(6);var[idx]=s*s
    data=np.zeros(6);data[idx]=y
    d=H@data;results=[]
    for v in extractions:
        reps=[];stats=[]
        for r in range(4):
            reps.append([score(d,observed(bundles(v,a,(r,)),H,var))[0,0] for a in (0,1)])
        a=np.diff(reps,axis=1).ravel()
        for B in (0,1):
            p=bundles(v,B)
            ans=score(d,observed(p,H,var))[0]
            stats.append((*ans,p['Z']))
        x,z=stats
        low=min(x[1],z[1])<100 or max(x[2],z[2])>.05 or np.ptp(a)>.8
        results.append(dict(training=v,visits=len(idx),coordinates=len(d),log_pred_noB=x[0],log_pred_B=z[0],
          ln_update=z[0]-x[0],repeat_min=a.min(),repeat_max=a.max(),effective_noB=x[1],effective_B=z[1],
          largest_noB=x[2],largest_B=z[2],low_support=int(low),ln_train=z[3]-x[3]))
    return results
def checks():
    rng=np.random.default_rng(622161)
    obs=[dict(day=d,rv_m_s=rng.normal()*170.,sigma_m_s=44.+i,group=str(i//3)) for i,d in enumerate(dates())]
    a=evaluate(obs)
    b=evaluate([dict(r,rv_m_s=r['rv_m_s']+int(r['group'])*1178.-100.) for r in reversed(obs)])
    for p,q in zip(a,b):
        assert np.max([abs(p[k]-q[k]) for k in ('ln_update','log_pred_noB','log_pred_B','repeat_min','repeat_max')])<1.e-8
    ix,v,s,g=design(obs);H=contrasts(ix,g)
    np.testing.assert_allclose(H@H.T,np.eye(4),atol=1.e-8)
    from scipy.stats import multivariate_normal
    sample=observed(bundles('pub',1,(0,)),H,s*s)
    m,C,w=[r[:29] for r in sample]
    x=score(H@v,(m,C,w))[0,0]
    q=logsumexp([a+multivariate_normal.logpdf(H@v,mean=b,cov=c) for a,b,c in zip(w,m,C)])
    assert abs(x-q)<1.e-8
    print('PASS visit order, calibration offsets, rank and independent density calculation',abs(x-q))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('csv',type=Path,nargs='?')
    p.add_argument('--check',action='store_true')
    p.add_argument('--datasets',nargs='+',default=['pub','seg90'],choices=['pub','seg90','segBT','raw','rawseg90','rawsegBT','union90','unionBT','rawunion90','rawunionBT','rawsegSpline','rawunionSpline'])
    a=p.parse_args()
    if a.check:checks()
    else:
        if a.csv is None:p.error('Provide a CSV file or --check')
        ans=evaluate(read(a.csv),a.datasets)
        w=csv.DictWriter(sys.stdout,list(ans[0]))
        w.writeheader();w.writerows(ans)
        if any(r['low_support'] for r in ans):
            print('Few draws or repeat disagreement. Refit both models to all epochs before using these numbers.',file=sys.stderr)

