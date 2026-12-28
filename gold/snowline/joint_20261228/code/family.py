"""Multiplicity calibration by shared noise draws over the whole family of disk histories and mass cuts."""
from forecast import *
from inference import MAIN,main_models
from uncertainty import aggregate
from disks import MODELS
N=8192

def score_columns(x):
    d=x.data; s=d.selection
    hosts=np.zeros(x.n,int);hosts[d.owner]=d.event.host
    marks=[];exp=[];observed=[];diag=[]
    for feat,band in MAIN:
        if d.name=='Gaia' and band=='jupiter':
            marks.append(np.zeros(x.n));exp.append(np.zeros(len(s)));observed.append(0.)
            continue
        x.template(feat,band)
        null=x.fit(0.)
        v=x.calc(null.b,0.,True)
        z=np.linalg.solve(v['information'],v['cross'])
        marks.append(v['efficient_mark'])
        exp.append(-v['selection']*(x.delta[x.ne:]-x.X[x.ne:]@z))
        observed.append(v['slope'])
    out=np.zeros((N,len(MAIN)));extra=out.copy()
    def strata(tag,exposure,labels):
        gen=rng('multiplicity',tag)
        result=np.zeros_like(out)
        for h in np.unique(labels):
            a=exposure[labels==h]
            for i in range(0,N,1024):
                result[i:i+1024]+=(gen.multinomial(len(a),np.full(len(a),1/len(a)),1024)-1)@a
        return result
    if d.name=='Gaia':
        gen=rng('event',3311)
        for i in range(0,N,1024):
            out[i:i+1024]+=(gen.poisson(1.,(1024,len(hosts)))-1)@np.array(marks).T
        rows=[r for r in read(D/'schedules.csv') if r['overlap']=='False']
        extra=strata('gaia',aggregate(s.host,exp,arr(rows,'star').astype(int)),arr(rows,'stratum'))
    else:
        ii=np.flatnonzero(d.flags['targets'])
        a=aggregate(hosts,marks,ii)+aggregate(s.host,exp,ii)
        out=strata('rv',a,np.array([r['primary'] for r in rbase()[0]])[ii])
        trial=rbase()[3]
        block=(trial['trial'][d.flags['selected']].astype(int)-NNULL)//(NPRIMARY//4)
        sub=aggregate(s.host*4+block,exp,(ii[:,None]*4+np.arange(4)).ravel())
        sub=sub.reshape(len(ii),4,-1)
        dev=sub-sub.mean(1,keepdims=True)
        cov=np.einsum('ijk,ijl->kl',dev,dev)*4/3
        extra=rng('rv_design').multivariate_normal(np.zeros(len(exp)),cov,N)
    return np.array(observed),out,extra

def tally(kind,x,raw):
    rows=[]
    sd=raw.std(0)
    assert min(sd)>0
    z=x/sd
    test=raw/sd
    histories=[i for i,(f,b) in enumerate(MAIN) if f in MODELS and b=='planet']
    assert len(histories)==len(MODELS)
    for j,(f,b) in enumerate(MAIN):
        def tail(items):
            return (1+np.sum(np.max(test[:,items],axis=1)>=z[j]))/(N+1)
        rows.append(dict(method=kind,feature=f,band=b,slope=x[j],sd=sd[j],z=z[j],pointwise=tail([j]),
                         eight_disks=tail(histories) if j in histories else '',all_models=tail(range(len(MAIN))),
                         models=len(MAIN),replicates=N))
    print(kind,'strongest',max(rows,key=lambda y:y['z']),flush=True)
    return rows

def family():
    li=main_models()
    x,y,w=map(sum,zip(*(score_columns(t) for t in li)))
    out=tally('centered_hosts',x,y)+tally('centered_hosts_and_windows',x,y+w)
    table=[Compressed(t) for t in li]
    mat=[]
    for feat,band in MAIN:
        h,mu,_,obs,I=design(table,feat,band)
        mat.append(h)
    X=np.column_stack(mat)
    test=(rng('poisson_all').poisson(mu,(N,len(mu)))-mu)@X
    out+=tally('poisson_bins',(obs-mu)@X,test)
    save(R/'model_family.csv',out)
    np.testing.assert_allclose(x,[sum(float(r['slope0']) for r in read(R/'amplitudes.csv')
                    if r['feature']==f and r['band']==b and r['sample']==('RV' if b=='jupiter' else 'Gaia+RV'))
                                    for f,b in MAIN],atol=2.e-5)
if __name__=='__main__':family()
