"""Posterior-predictive RV program comparison. No simulated RV enters the fit.
Use disjoint chain batches to simulate and infer, projecting out an unknown intercept.
"""
import argparse,csv,json
from itertools import combinations
import numpy as np
from scipy.special import logsumexp
from scipy.linalg import helmert
from predictions import read,stats,orbit,OUTPUT,q,Time
from plan import periastron,visit_names

def forecasts(X,Z,S2,t,chain,n,seed,red=0.,free=True):
    """Score forecast scenarios by exact Gaussian densities in the orthogonal contrasts."""
    H=helmert(len(t)) if free else np.eye(len(t))
    C=red**2*np.exp(-abs(t[:,None]-t)/5.)
    eig,U=np.linalg.eigh(H@C@H.T)
    assert eig[0]>-1.e-10
    X=(X-np.mean(X,0))@H.T@U
    variance=S2[:,None]+np.maximum(eig,0.)
    rng=np.random.default_rng(seed)
    parts=[]
    for b in range(4):
        # Withhold the entire group of six chains, sharing only proposal training.
        test=chain//6==b
        draw=rng.choice(np.flatnonzero(test),n//4,replace=False)
        Y=X[draw]+np.sqrt(variance[draw])*rng.normal(size=(len(draw),H.shape[0]))
        P=X[~test];V=variance[~test]
        W=1./V
        norm=(np.log(V)+P*P/V).sum(1)
        target=Z[~test]
        dz=target-target.mean(axis=0)
        idx=np.argsort(target[:,0])
        for lo in range(0,len(draw),32):
            obs=Y[lo:lo+32]
            truth=Z[draw[lo:lo+32]]
            logw=-.5*(norm+(obs*obs)@W.T-2.*obs@(P*W).T)
            w=np.exp(logw-logsumexp(logw,axis=1,keepdims=True))
            mean=w@dz
            post=np.sqrt(np.maximum(0.,w@(dz*dz)-mean**2))
            err=truth-(mean+target.mean(0))
            ess=1./np.sum(w*w,axis=1)
            cdf=np.cumsum(w[:,idx],axis=1)
            low=target[idx[(cdf<.16).sum(1)],0];hi=target[idx[(cdf<.84).sum(1)],0]
            good=(truth[:,0]>=low)&(truth[:,0]<=hi)
            parts.append(np.c_[ess,good,hi-low,post,err])
    vals=np.vstack(parts);k=Z.shape[1]
    rms=lambda v:np.sqrt(np.mean(v*v,axis=0))
    return dict(n=len(vals),free_origin=free,red_mps=red,prior_sd=Z.std(0).tolist(),
          root_mean_posterior_variance=rms(vals[:,3:3+k]).tolist(),rms_realized_error=rms(vals[:,3+k:]).tolist(),
          predictive_sd_timing=q(vals[:,3]),width68_timing=q(vals[:,2]),timing_coverage68=vals[:,1].mean(),
          effective_weights=q(vals[:,0]),fraction_below_100=float(np.mean(vals[:,0]<100)))
def plan_robust(X,y,t,noise,offset):
    """Pre-specified bracket and two-day spacing, minimize worst single loss."""
    C=np.cov(X.T)+np.eye(len(t))*noise+4*np.exp(-abs(t[:,None]-t)/5)
    L=np.cov(np.c_[X,y].T)
    a=L[:-1,-1];v=L[-1,-1]
    def evaluate(ix):
        H=helmert(len(ix));g=H@a[ix]
        return np.sqrt(v-g@np.linalg.solve(H@C[np.ix_(ix,ix)]@H.T,g))
    options=[]
    for indexes in combinations(np.where(abs(offset)<=7)[0],4):
        days=offset[list(indexes)]
        if np.diff(days).min()<2 or days.min()>-3 or days.max()<3 or min(abs(days))>2:continue
        full=evaluate(list(indexes))
        loss=[evaluate(list(k)) for k in combinations(indexes,3)]
        options.append((max(loss),full,days.tolist()))
    worst,error,days=min(options)
    return dict(offsets=days,nchoices=len(options),worst_rms=worst,full_rms=error)
def run(case='extended',n=800):
    assert n%4==0
    d=read(case);A=OUTPUT/(case+'_plan.json')
    plan=json.loads(A.read_text())
    dates=[r for r in csv.DictReader((OUTPUT/'visibility.csv').open()) if r['site']=='LCO']
    delta=np.arange(-13,14)
    assert [r['UT_date'] for r in dates]==visit_names(delta)
    t=np.array([float(r['BJD_TDB']) for r in dates])
    X=orbit(d,'b',t)[1]+orbit(d,'C',t)[1]+d['offset_PFS_post'][:,None]
    S2=d['J_PFS2']**2+plan['rms_formal']**2
    Z=np.column_stack([periastron(d),d['P_b'],d['e_b'],d['m_b'],d['m_C'],d['i_C'],d['mutual']])
    train=d['chain']//6<2
    robust=plan_robust(X[train],Z[train,0],t,S2[train].mean(),delta)
    names=['T2027_d','P_b_d','e_b','m_b_Mj','m_C_Mj','i_C_deg','mutual_deg']
    results=dict(case=case,columns=names,selection=robust,campaigns={})
    schemes={k:plan['campaigns'][k]['offsets'] for k in ['requested4','four','symmetric4','six','eight','extended6']}
    schemes['singleloss4']=robust['offsets']
    seen={}
    for name,days in schemes.items():
        cut=np.isin(delta,days)
        result={'offsets':days,'dates':visit_names(days)}
        if tuple(days) in seen:
            results['campaigns'][name]=seen[tuple(days)]
            continue
        for label,red in [('normal',0.),('correlated',2.)]:
            a=forecasts(X[:,cut],Z,S2,t[cut],d['chain'],n,41130490,red)
            result[label]=a
            print(name,days,label,'rms',round(a['root_mean_posterior_variance'][0],3),'recovered',
              round(a['rms_realized_error'][0],3),'coverage',round(a['timing_coverage68'],3),
              'ESS',int(a['effective_weights'][2]),flush=True)
        seen[tuple(days)]=result
        results['campaigns'][name]=result
        (OUTPUT/f'{case}_design_checks.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--case',default='extended');cli.add_argument('--n',type=int,default=800)
    run(**vars(cli.parse_args()))
