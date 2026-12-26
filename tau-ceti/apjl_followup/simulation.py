"""Injection/recovery and null trials. See Simulation_plan.md before interpreting."""
from paths import *
from kepler import sky
from time import monotonic
import sys
PER=np.array([160.,Y,385.2,642.])
GRID=np.unique(np.r_[1/np.linspace(.001,.01,181),PER])
MODELS=['raw','old','visits']
METHODS=['median','weighted']
N=256
A=5000
SEED=2026122605
def geometry(d):
    X=d[['east','north','mu_e','mu_n','pf']].values
    q=np.linalg.qr(X)[0]
    u=np.linalg.qr(np.c_[X,np.ones(len(X))])[0]
    t=d.year_offset.values*Y
    ang=(2*np.pi/GRID[:,None])*t
    B=np.stack([v*X[:,j] for v in [np.cos(ang),np.sin(ang)] for j in [0,1]],axis=2)
    D=B-q@(q.T@B)
    Q,T=np.linalg.qr(D)
    assert abs(T.diagonal(axis1=1,axis2=2)).min()>1e-8
    Z=Q.transpose(0,2,1).reshape(-1,len(X)).copy()
    return X,q,u,t,B,Z

def simulate(d,training=False,check=False,N=N,seed=SEED):
    n=len(d)
    X,q,u,t,B,Z=geometry(d)
    span=np.ptp(t)
    sid=d.source_id.iloc[0]
    assert str(sid).isdigit() and n>9
    rng=np.random.default_rng([seed,int(sid)])
    _,g=np.unique(d.group,return_inverse=True)
    signs=rng.choice([-1.,1.],size=(g.max()+1,N))[g]
    inc=np.arccos(rng.uniform(-1,1,N))
    o,w=rng.uniform(0,2*np.pi,(2,N))
    v=sky(inc,o,w).T
    singles=np.ones((n,1))
    const=singles-q@(q.T@singles)
    lev=np.sqrt(1-(u*u).sum(1))[:,None]
    assert lev.min()>.1
    def project(y):return y-q@(q.T@y)
    def fit(y):
        norm=np.sum(y*y,axis=0)
        v=Z@y
        zz=v.reshape(len(GRID),4,-1)
        H=np.einsum('ijk,ijk->ik',zz,zz)
        j=np.argmax(H,axis=0)
        r2=H[j,np.arange(y.shape[1])]/norm
        assert ((r2>=0)&(r2<1)).all()
        s=-.5*(n-9)*np.log1p(-r2)
        if check:
            for a in [0,len(s)-1]:
                D=np.c_[X,B[j[a]]]
                E=y[:,a]-D@np.linalg.lstsq(D,y[:,a],rcond=None)[0]
                direct=-.5*(n-9)*np.log(E@E/norm[a])
                assert abs(direct-s[a])<1.e-7
        return s,GRID[j]
    signal={p:project(B[GRID==p][0]@v) for p in PER} if not training else {}
    rows={}
    for method in METHODS:
        y=d[[method]].values
        raw=project(y)
        offset=const*((const.T@raw)/(const.T@const))
        r=(y-u@(u.T@y))/lev
        noise=project(r*signs)
        corr=[np.zeros((n,1)),*[project(d[[method+'_'+m]].values) for m in MODELS[1:]]]
        nulls=[('constant',noise+offset)]
        if not training:
            nulls.extend([('zero',noise),('old',noise+corr[1]),('visits',noise+corr[2]),('observed',raw)])
        for k,c in zip(MODELS,corr):
            for name,y0 in nulls:
                a=y0-c
                s,p=fit(a)
                rows[(method,k,name,0.,0.)]=(s,p,span)
                if not training and name in ('constant','observed'):
                    for day,S in signal.items():
                        for alpha in (300.,600.):
                            score,peak=fit(a+alpha*S)
                            rows[(method,k,name,day,alpha)]=(score,peak,span)
    return rows

def freeze(sets):
    vals={(r,k):[] for r in METHODS for k in MODELS}
    for j,d in enumerate(sets):
        results=simulate(d,training=True,check=(j==0))
        for (r,k,n,day,a),(score,pk,t) in results.items():vals[r,k].extend(score)
    rows=[]
    for k,t in vals.items():
        assert len(t)==58*N
        rows.append(dict(method=k[0],model=k[1],threshold=np.quantile(t,.95),ntrials=len(t),
                        p99=np.quantile(t,.99),p50=np.quantile(t,.5)))
    return save('thresholds',rows,17)
def evaluate(d,limits,check=False):
    tag=d.iloc[0]
    rows=[]
    for (r,k,name,day,a),(s,p,t) in simulate(d,False,check).items():
        recovered=np.abs(1/p-1/day)<=.5/t if day else np.zeros(len(s),bool)
        near=abs(p-Y)<=30
        for rule in ['separate','common']:
            cut=limits[r,k if rule=='separate' else 'raw']
            high=s>=cut
            rows.append(dict(source_id=tag.source_id,batch=tag.batch,colour=tag.side,tier=tag.tier,method=r,model=k,
                 background=name,period=day,alpha=a,rule=rule,tests=len(high),detected=high.mean(),
                 recovered=(high&recovered).mean() if day else np.nan,wrong=(high&~recovered).mean() if day else np.nan,
                 near=near.mean(),detected_near=(near&high).mean(),score50=np.median(s),peak50=np.median(p)))
    return rows
def bootstrap(tab,target='power_intervals'):
    x=tab[tab.batch.isin(['adjacent','outer'])].copy()
    ids=x.drop_duplicates('source_id').sort_values(['batch','source_id'])
    assert ids.batch.value_counts().to_dict()==dict(adjacent=33,outer=66)
    rng=np.random.default_rng(SEED+120)
    W=np.column_stack([rng.multinomial(n,np.repeat(1/n,n),size=A) for n in [33,66]])/99.
    keys=['method','background','period','alpha','rule']
    rows=[]
    for key,d in x.groupby(keys):
        for v in (['detected','recovered','wrong'] if key[2] else ['detected','near','detected_near']):
            wide=d.pivot(index='source_id',columns='model',values=v).loc[ids.source_id,MODELS].to_numpy()
            assert wide.shape==(99,3) and np.isfinite(wide).all()
            metrics=MODELS+['visits-raw','visits-old','old-raw']
            a=np.column_stack([wide,wide[:,2]-wide[:,0],wide[:,2]-wide[:,1],wide[:,1]-wide[:,0]])
            draws=W@a
            for k,label in enumerate(metrics):
                lo,hi=np.quantile(draws[:,k],[.025,.975])
                rows.append(dict(zip(keys,key),event=v,model=label,mean=a[:,k].mean(),lo=lo,hi=hi,
                    adjacent=a[:33,k].mean(),outer=a[33:,k].mean(),npos=(a[:,k]>0).sum(),nneg=(a[:,k]<0).sum()))
    result=save(target,rows)
    selected=result[(result.event=='recovered')&(result.method=='median')&(result.background=='constant')&
       (result.rule.isin(['separate','conditional']))&(result.alpha==600)&(result.period==385.2)]
    print(selected[['model','mean','lo','hi']].round(4).to_string(index=False))
def main():
    begin=monotonic()
    assert sha(R/'Simulation_plan.md')==(R/'Simulation_plan.sha256').read_text().split()[0]
    d=out('simulation_inputs')
    samples=[a for _,a in d.groupby('source_id')]
    train=[t for t in samples if t.batch.iloc[0]=='train']
    test=[t for t in samples if t.batch.iloc[0]!='train']
    assert len(train)==58 and len(test)==124
    if '--bootstrap' in sys.argv:
        bootstrap(out('simulation_stars'))
        return
    if '--check' in sys.argv:
        s=simulate(test[0],check=True)
        print(len(s),'direct tests passed',len(GRID),'periods',round(monotonic()-begin,2),'seconds')
        return
    levels=freeze(train)
    print('thresholds',levels.round(3).to_string(index=False))
    limits=levels.set_index(['method','model']).threshold.to_dict()
    rows=[]
    for j,t in enumerate(test):
        rows.extend(evaluate(t,limits,check=j==0))
        if j%10==0:print('Test',j+1,'/',len(test),'elapsed',round(monotonic()-begin,1),flush=True)
    tab=save('simulation_stars',rows)
    keys=['method','background','period','alpha','rule','model']
    stats=['detected','recovered','wrong','near','detected_near']
    rows=[]
    for batch,s in [('99',tab[tab.batch!='original']),*tab.groupby('batch')]:
        t=s.groupby(keys)[stats].mean().reset_index()
        t['sample']=batch
        t['stars']=s.source_id.nunique()
        rows.append(t)
    save('simulation_rates',pd.concat(rows,ignore_index=True))
    bootstrap(tab)
    print('Seconds',round(monotonic()-begin,2))
if __name__=='__main__':main()
