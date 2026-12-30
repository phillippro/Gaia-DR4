"""Retest the original stellar-planet alternatives using Gaia scans, with refitted outer orbits."""
from periods import *

def constrained(m,x,h,per,indices):
    lo=BASE_LO+[-1.,-10.,-30.,-30.]
    hi=BASE_HI+[1.,10.,30.,30.]
    free=np.ones(len(x),bool)
    free[indices]=False
    def expand(y):
        q=x.copy()
        q[free]=y
        return q
    v=least_squares(lambda y:m.resid(expand(y),h,per),x[free],
                    jac=lambda y:m.jac(expand(y),h,per)[:,free],
                    x_scale='jac',bounds=(np.array(lo)[free],np.array(hi)[free]),
                    max_nfev=500,ftol=3e-9,xtol=2e-11)
    v.x=expand(v.x)
    return v

def fit_at(m,t,old,ref):
    h='A'
    trials=seeds(m,ref,h,t,3)+[np.r_[ref.x,old[17:]],old]
    free=min([m.fit(q,h,t) for q in trials],key=lambda r:r.cost)
    close=np.r_[ref.x,old[17:]]
    fix=constrained(m,close,h,t,[17,18,19,20])
    starts=[free.x.copy(),close.copy()]
    angle=free.x.copy()
    angle[18]=pi-angle[18]
    starts.append(angle)
    for p in starts:p[17]=np.copysign(abs(old[17]),p[17])
    amin=min([constrained(m,q,h,t,[17]) for q in starts],key=lambda r:r.cost)
    return free,amin,fix

def run():
    rows=[]
    prev=[(P0,np.array(BEFORE['A']))]
    with (DATA/'before_scan.csv').open() as f:
        for r in csv.DictReader(f):
            if r['host']=='A' and r['case']=='main' and 480<float(r['period_d'])<900:
                prev.append((float(r['period_d']),np.array(json.loads(r['params']))[:-1]))
    for case in ['gaia','grouped50','independent87']:
        m=Joint(**CASES[case])
        ref=m.fit(params(case)['none'])
        for t,p in prev:
            if case!='gaia' and t!=P0:continue
            out=fit_at(m,t,p,ref)
            for v,policy,nfixed in zip(out,['free','prior_size','prior_orbit'],[0,1,4]):
                r=m.summary(v,'A',case,t)
                r.update(held=policy,earlier_axis=abs(p[17]),delta_to_free=2*(v.cost-out[0].cost),n_fit=21-nfixed)
                print(case,round(t,3),policy,round(r['A_axis_mas'],5),round(r['score'],3),round(r['delta_to_free'],2),v.success,flush=True)
                rows.append(r)
                write('previous_alternatives.csv',rows)
    # Increasing profile uncertainty from observational scatter is handled by alternate fits.
    # Profile the A amplitude at fixed period. Use both directions for continuation.
    p=params('gaia')['A']
    m=Joint()
    xs=np.unique(np.r_[np.arange(.005,.151,.005),abs(p[17]),abs(BEFORE['A'][17])])
    group={}
    for arr in [xs[::-1],xs]:
        q=p.copy()
        for val in arr:
            q[17]=np.sign(q[17])*val
            v=constrained(m,q,'A',P0,[17])
            if v.success:q=v.x.copy()
            if val not in group or group[val].cost>v.cost:group[val]=v
    refcost=min(r.cost for r in group.values())
    write('profile.csv',[dict(axis_mas=val,score=2*group[val].cost,delta=2*(group[val].cost-refcost),converged=group[val].success) for val in xs])
if __name__=='__main__':run()
