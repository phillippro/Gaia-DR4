"""Compare prespecified model families by holding out whole training stars."""
from models import *

@dataclass(frozen=True)
class Spec:
    nH:int=3
    cohort:str='all'
    joint:int=0
    nZ:int=0
    precision:bool=False

ALLZ=len(ZKEYS)
SPECS={
    'raw':Spec(nH=0),
    'old':Spec(),
    'G_only':Spec(nH=2),
    'quadratic':Spec(nH=4),
    'exclude_orbits':Spec(cohort='no_orbit'),
    'screened':Spec(cohort='screened'),
    'strict':Spec(cohort='strict'),
    'orbits':Spec(joint=1),
    'orbits_clean':Spec(joint=1,cohort='usable'),
    'orbits_precision':Spec(joint=1,precision=True),
    'field_row':Spec(joint=1,nZ=7),
    'visits':Spec(nZ=ALLZ),
    'screened_visits':Spec(cohort='screened',nZ=ALLZ),
    'orbit_visits':Spec(joint=1,nZ=ALLZ),
    'orbit_visits_precision':Spec(joint=1,precision=True,nZ=ALLZ),
}
def eligible(p,cohort):
    sel=p.s
    choices={'all':np.ones(len(sel),bool),
             'no_orbit':~sel.orbit.eq(True),'screened':sel.screened.eq(True),
             'strict':sel.strict.eq(True),'usable':sel.screened.eq(True)|sel.template.eq(True)}
    return np.asarray(choices[cohort]) & np.isin(np.arange(len(sel)),p.all)

def huber(x,y,w0):
    """IRLS, separate robust scale per fit, 1.345 MAD tuning as in baseline."""
    live=w0>0.
    n=live.sum(1)
    assert n.min()>=x.shape[-1]+1
    ii=np.arange(len(n))
    def med(z):
        if live.all():
            return np.median(z,axis=1)
        a=np.sort(np.where(live,z,np.inf),axis=1)
        return .5*(a[ii,n//2]+a[ii,(n-1)//2])
    def step(w):
        xt=x.transpose(0,2,1)*w[:,None,:]
        return np.linalg.solve(xt@x,xt@y[...,None])[...,0]
    b=step(w0)
    for j in range(120):
        r=y-(x@b[...,None])[...,0]
        mad=med(abs(r-med(r)[:,None]))
        cap=1.345*np.maximum(1.4826*mad,1.e-6)
        bnew=step(w0*np.minimum(1.,cap[:,None]/np.maximum(abs(r),1.e-12)))
        if np.max(abs(bnew-b))<1.e-7:
            return bnew
        b=bnew
    return b

def fit(p,method,name,idx,excluded=()):
    # Each row of idx is a complete resampled training set.
    spec=SPECS[name]
    ids=np.atleast_2d(idx)
    assert not np.isin(ids,excluded).any() and np.isin(ids,p.all).all()
    beta=np.zeros((len(ids),NTERM))
    if spec.nH==0:
        return beta[0] if np.ndim(idx)==1 else beta
    valid=eligible(p,spec.cohort)[ids]
    jj=spec.joint
    sig2=p.C[:,jj,method,method]
    if spec.nZ:
        # Within each star project off X, optional orbit, and its AL constant.
        # Each star contributes a covariance. Cap inverse-variance weights to
        # avoid predicting all bright stars from a single quiet calibrator.
        w=valid/np.maximum(sig2[ids],300.**2)
        w/=w.sum(axis=1,keepdims=True)
        count=np.zeros((len(ids),len(p.s)))
        np.add.at(count,(np.arange(len(ids))[:,None],ids),w)
        nz=spec.nZ
        cov=p.C[:,jj,2:2+nz,2:2+nz]
        B=(count@cov.reshape(len(p.s),-1)).reshape(-1,nz,nz)+.05*np.eye(nz)
        u=count@p.C[:,jj,2:2+nz,method]
        beta[:,4:4+nz]=np.linalg.solve(B,u[...,None])[...,0]
    off=p.al[:,jj,method][None,:]-beta[:,4:]@p.al[:,jj,2:].T
    if spec.precision:
        # Allow 40 uas residual scatter in addition to visit noise.
        w0=valid/(40.**2+sig2[ids]/p.d2[ids,jj])
    else:
        w0=valid*p.info[ids,jj]
    beta[:,:spec.nH]=huber(p.H[ids,:spec.nH],np.take_along_axis(off,ids,axis=1),w0)
    return beta[0] if np.ndim(idx)==1 else beta

def foldbeta(p,method,name,ids):
    allids=np.stack([ids[ids!=one] for one in ids])
    assert not np.any(allids==ids[:,None])
    return fit(p,method,name,allids)

def train_scores(p):
    records=[]
    single=[]
    ids=p.train
    for m,method in enumerate(METHODS):
        for name,spec in SPECS.items():
            b=foldbeta(p,m,name,ids)
            # Each row has a distinct model trained without the corresponding star.
            for j,prot in enumerate(('five','catalogue')):
                q=p.score(b,ids,m,j).diagonal()
                if name=='raw' and not j:
                    raw=q.copy()
                for k,i in enumerate(ids):
                    single.append(dict(source_id=p.s.source_id[i],method=method,name=name,
                       fit=prot,rms=q[k],constant=b[k,:4]@p.H[i],apply_mean=p.stars[i].corr(b[k]).mean()))
    stars=pd.DataFrame(single)
    for (method,prot),grp in stars.groupby(['method','fit'],sort=False):
        frame=grp.pivot(index='source_id',columns='name',values='rms')
        for name,spec in SPECS.items():
            q=frame[name].to_numpy()
            base=frame.old.to_numpy()
            logr=np.log(q/base)
            records.append(dict(method=method,fit=prot,name=name,stars=len(frame),
                 pool_n=eligible(p,spec.cohort)[ids].sum() if name!='raw' else 0,
                 mean_log=logr.mean(),se_log=logr.std(ddof=1)/np.sqrt(len(logr)),
                 geom_gain_pct=100.*(1-np.exp(logr.mean())),median_rms=np.median(q),
                 gain_old=np.median(base-q),better_old=sum(q<base),
                 gain_raw=np.median(frame.raw-q)))
    return pd.DataFrame(records),stars

def run_select():
    p=Pool().stats()
    train,single=train_scores(p)
    main=train[(train.method=='median')&(train.fit=='five')].sort_values('mean_log')
    best=main[main.name!='old'].iloc[0]
    decision=dict(best=best['name'],log_ratio=best.mean_log,se=best.se_log,
                  training_gate=bool(best.mean_log < -best.se_log),
                  train_ids=sorted(p.s.source_id[p.train]),test_ids=sorted(p.s.source_id[p.test]),
                  protocol_sha256=digest(HERE/'Protocol.md'),
                  specification={k:vars(s) for k,s in SPECS.items()})
    dump('selection',decision)
    save('ranking',train)
    save('training_cv',single)
    save('controls',p.ctrl)
    save('templates',p.orb)
    print(main[['name','pool_n','mean_log','se_log','geom_gain_pct','median_rms','gain_old','better_old']].round(5).to_string(index=False),flush=True)
    print('Challenger',decision['best'],'training gate',decision['training_gate'],flush=True)

if __name__=='__main__':
    run_select()

