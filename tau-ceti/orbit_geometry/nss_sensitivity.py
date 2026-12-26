"""Descriptive uncertainty of the response to fixed near-year templates.

These fits, particularly the templates, are selected on the same observations.
The resamples cannot give false-alarm probabilities or a discovery statistic.
"""
from nss_filter import draws
from offset_training import *
from companion_checks import raw,sky_coeff
from positive import held

def one(s,m,B,v,J):
    r=st.errors(s.held(),s,B,m)
    t=eg.cross_operator(s.X,s.g)@v
    y=s.y[:,m]-s.corr(B[0])
    eg.check(r[0]-t,held(s,m,y-v,s.X))
    h=st.residual(s.X,v)
    scale=(s.y[:,m]-s.corr(B))@h/(h@h)
    groups=np.unique(s.g)
    ind=(groups[:,None]==s.g[None,:]).T.astype(float)
    n=ind.sum(axis=0)[J].sum(1)
    def resample(e):
        q=np.take_along_axis(e[1:]**2@ind,J,axis=1)
        return np.sqrt(q.sum(1)/n)
    gain=np.sqrt(np.mean(r**2,axis=1))-np.sqrt(np.mean((r-t)**2,axis=1))
    g=resample(r)-resample(r-t)
    a,b=st.interval(gain[1:])
    c,d=st.interval(g)
    x,z=st.interval(scale[1:])
    return dict(ntrain_draws=len(B)-1,groups=len(groups),scale=scale[0],scale_train_lo=x,scale_train_hi=z,
          gain=gain[0],train_lo=a,train_hi=b,joint_lo=c,joint_hi=d,joint_positive=(g>0).sum())

def main():
    lock()
    p=st.original()
    tau=st.tau_star()
    t=590.*eg.wave(tau.a,eg.DAYS)[0]@eg.projected(48.,60.,311.)
    tests=[(tau,t,eg.DAYS)]
    rawdata=raw('nss_two_body_orbit_supp')
    nominal=eg.read('nss_orbits')
    for sid in nominal.source_id.unique():
        j,=np.flatnonzero(p.s.source_id.values==sid)
        s=p.stars[j]
        r,=rawdata[rawdata.source_id==sid].itertuples()
        a=st.kepler(s.a,r.period,r.eccentricity,r.t_periastron+st.EPOCH)
        tests.append((s,a@sky_coeff(r)*r.semi_major_axis*1.e3,r.period))
    assert len(tests)==4
    draw=np.vstack([p.train,np.random.default_rng(st.TRAIN_SEED).choice(p.train,(st.BOOT,len(p.train)))])
    flag=eg.read('nss_training')
    assert list(flag.source_id)==list(p.s.iloc[p.train].source_id)
    rng=np.random.default_rng(23122607)
    grp={s.sid:rng.integers(0,len(np.unique(s.g)),size=(st.BOOT,len(np.unique(s.g)))) for s,v,P in tests}
    rows=[]
    for m,key in enumerate(st.METHODS):
        cache={():st.coefs(m,'visits')}
        for s,v,P in tests:
            omit=tuple(i for i in p.train if p.stars[i].sid==s.sid)
            for rule,removed in [('reference',omit),('near_year',tuple(p.train[flag.near_year.eq(1)])),
                                  ('DR4_or_prior',tuple(p.train[flag.DR4_or_prior.eq(1)]))]:
                if removed not in cache:cache[removed]=draws(p,m,draw,removed)[0]
                assert set(omit).issubset(set(removed))
                results=one(s,m,cache[removed],v,grp[s.sid])
                if rule=='reference' and s is not tau:
                    r=nominal[(nominal.method==key)&(nominal.model=='visits')&(nominal.source_id==s.sid)].iloc[0]
                    eg.check([results['scale'],results['gain']],[r.scale,r.fixed_gain])
                if rule=='reference' and s is tau:
                    r=eg.read('calibrations').query("method==@key and model=='visits' and nuisance=='base'").iloc[0]
                    eg.check(results['gain'],r.no_orbit-r.reported)
                rows.append(dict(hip_id=s.hip,source_id=s.sid,method=key,period_d=P,rule=rule,ntrain=58-len(removed),**results))
            print('Refitted',key,s.hip,flush=True)
    eg.save('nss_sensitivity',rows)
    f=pd.DataFrame(rows)
    print(f[['hip_id','method','rule','scale','scale_train_lo','scale_train_hi','gain','joint_lo','joint_hi','joint_positive']].round(3).to_string(index=False))
if __name__=='__main__':main()
