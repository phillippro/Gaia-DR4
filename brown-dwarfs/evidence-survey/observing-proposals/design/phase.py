"""Secondary ephemeris diagnostic. One maximum over the entire predeclared bank."""
from cd import *
def diagnostic(rows,plan):
    rng=np.random.default_rng(20261301)
    t=np.array([float(r['bjd_tdb'])for r in rows])
    T=P+np.arange(-4.,4.01,.5)
    A=np.stack([g(t,p) for p in T]).T
    A-=A.mean(axis=0)
    L=np.linalg.norm(A,axis=0)
    U=A/L
    def scores(n):return rng.normal(size=(n,len(t)))@U
    maxnull=scores(240000).max(axis=1)
    crit=np.quantile(maxnull,.99,method='higher')
    valid=scores(80000)
    assert abs(np.mean(valid.max(axis=1)>crit)-.01)<.002
    out=[]
    for j in range(0,len(T),4):
        for k in [0.,120.,222.,K]:
            weight=k/100.
            scores_test=valid+(weight*A[:,j])@U
            bank=(scores_test.max(axis=1)>crit).mean()
            fixed=(scores_test[:,8]>norm.ppf(.99)).mean()
            out.append(dict(plan=plan,K_ms=fmt(k),period_offset=fmt(T[j]-P,1),N_cal=240000,N_eval=80000,
                      anchor_BJD=fmt(a0,6),crit=fmt(crit,4),sigma_ms=100,bank_power=fmt(bank,5),fixed_power=fmt(fixed,5)))
    return out
if __name__=='__main__':
    d=read(O/'cd_visits.csv')
    save(O/'cd_phase.csv',[r for p in ['late','early','full']for r in diagnostic([v for v in d if v['plan']==p],p)])
