"""Calibration choice and star/block resampling for the 17 central solutions.

Keep the catalogue templates fixed throughout. Such uncertainty describes the
data-reduction contrast. It cannot describe population false-alarm rates.
"""
from astrometry import *
from scipy.stats import binomtest
from time import monotonic
N=5000
SEED=2026122634

def coefficient_draws(t,m,rng):
    p=pool()
    assert np.isin(t,p.train).all() and t.size>=15
    idx=rng.choice(t,(N,len(t)))
    central=st.fit(p,m,'visits',t)
    v=np.vstack([central]+[st.fit(p,m,'visits',q) for q in np.array_split(idx,10)])
    for j in [1,1001,4001]:
        np.testing.assert_allclose(v[j],st.fit(p,m,'visits',idx[j-1]),atol=1.e-5)
    return v

def one(s,m,v,B,J):
    E=s.held()
    pred=held(s,m,s.y[:,m],s.X)-held(s,m,s.y[:,m]-v,s.X)
    # Initial AF reduction is refitted only on the retained groups.
    err=st.errors(E,s,B,m)
    ref=held(s,m,s.y[:,m]-s.corr(B[0]),s.X)
    np.testing.assert_allclose(err[0],ref,atol=.0003)
    np.testing.assert_allclose(err[0]-pred,held(s,m,s.y[:,m]-s.corr(B[0])-v,s.X),atol=3e-4)
    grp=(s.g[:,None]==np.unique(s.g)[None,:]).astype(float)
    def rms(e):return np.sqrt(np.mean(e**2,axis=1))
    def resample(e):
        M=grp.sum(0)[J].sum(1)
        a=np.take_along_axis(e[1:]**2@grp,J,axis=1).sum(1)
        return np.sqrt(a/M)
    gain=rms(err)-rms(err-pred)
    draws=resample(err)-resample(err-pred)
    u=st.residual(s.X,v)
    z=st.residual(s.X,s.corr(B).T).T
    c=(z@u)/np.sqrt((z*z).sum(1)*(u@u))
    scale=((s.y[:,m]-s.corr(B))@u)/(u@u)
    row=dict(gain=gain[0],positive_gain=np.mean(draws>0),cosine=c[0],scale=scale[0],positive_cos=np.mean(c[1:]>0))
    for key,x in [('gain',draws),('train',gain[1:]),('cos',c[1:]),('scale',scale[1:])]:
        row[key+'_lo'],row[key+'_hi']=np.quantile(x,[.025,.975])
    return row,draws,c[1:]
def main():
    plan=out('orientation')
    c=plan[plan.middle&plan.eligible]
    assert len(c)==17
    ids=set(c.source_id)
    q=out('oa_elements')
    p=pool()
    tr=read(GEO/'nss_training.tsv')
    assert list(p.s.source_id.iloc[p.train])==list(tr.source_id)
    census=set(out('epoch_statistics').source_id)
    assert set(tr.source_id)&census==set(tr.source_id)&ids
    # All rules remove the entire evaluation sample simultaneously.
    clean=~tr.source_id.isin(census)
    rules={'separate':clean,'no_prior':clean&tr.DR4_or_prior.eq(0),
           'screened':clean&tr.DR4_or_prior.eq(0)&tr.tier.isin(['screened_RV','screened_other'])}
    known=save('training_rules',tr.assign(**rules))
    x=[]
    rng=np.random.default_rng(SEED)
    for r in q[q.source_id.isin(ids)].itertuples():
        s=load_star(r.source_id,int(r.HIP),refresh=True)
        ng=len(np.unique(s.g))
        x.append((s,design(s,r)@constants(r),rng.integers(ng,size=(N,ng))))
    results=[];report=[]
    for rule,sel in rules.items():
        t=p.train[sel]
        assert not set(p.s.source_id.iloc[t])&census
        for m,key in enumerate(st.METHODS):
            B=coefficient_draws(t,m,np.random.default_rng(SEED+1))
            outcomes=[]
            for s,v,J in x:
                row,draw,cos=one(s,m,v,B,J)
                meta=dict(rule=rule,ntrain=len(t),method=key,N=N)
                results.append(dict(**meta,source_id=s.sid,HIP=s.hip,**row))
                outcomes.append((draw,cos))
            gain,cs=np.stack(outcomes,axis=2)
            idx=np.random.default_rng(SEED+2).integers(len(x),size=(N,len(x)))
            mu=np.median(np.take_along_axis(gain,idx,axis=1),axis=1)
            arr=np.array([[r[k] for k in ['gain','cosine']] for r in results[-len(x):]])
            report.append(dict(**meta,n=len(x),gain_positive=(arr[:,0]>0).sum(),med_gain=np.median(arr[:,0]),
                     med_cos=np.median(arr[:,1]),positive_cos=(arr[:,1]>0).sum(),
                     median_lo=np.quantile(mu,.025),median_hi=np.quantile(mu,.975),
                     all_negative=np.mean((gain<0).all(1)),aligned=np.mean((cs>0).all(1)),
                     n_negative_low=np.quantile((gain<0).sum(1),.025),n_negative_high=np.quantile((gain<0).sum(1),.975)))
            print(rule,key,len(t),np.round([report[-1][k] for k in ['med_gain','median_lo','median_hi','aligned','n_negative_low']],3))
    save('calibrator_sensitivity',results)
    save('calibrator_summary',report)
if __name__=='__main__':main()

