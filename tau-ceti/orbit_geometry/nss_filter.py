"""Paired removal checks using the same-release DR4 non-single-star products."""
from offset_controls import *
from positive import held

def draws(p,m,idx,omit):
    use=~np.isin(idx,omit)
    n=use.sum(1)
    B=np.zeros((len(idx),st.NTERM))
    for q in np.unique(n):
        ii=np.flatnonzero(n==q)
        ii2=idx[ii][use[ii]].reshape(len(ii),q)
        assert not np.isin(ii2,omit).any()
        B[ii]=np.vstack([st.fit(p,m,'visits',a,excluded=omit) for a in np.array_split(ii2,1+len(ii)//500)])
    # Check several different resampled multiplicities independently.
    for i in [0,1,1000,8504]:
        eg.check(B[i],st.fit(p,m,'visits',np.array([j for j in idx[i] if j not in omit])))
    return B,n

def prediction(s,F,B,m):
    r=st.errors(F,s,B,m)
    return np.sqrt(np.mean(r*r,axis=1))

def main():
    lock()
    assert st.digest(eg.R/'DR4_check.md')==(eg.R/'DR4_check.sha256').read_text().split()[0]
    p=st.original()
    flags=st.table('dr4_flags')
    h=flags[flags.source_id.isin(p.s.source_id.iloc[p.train])]
    old=p.train[p.s.orbit.iloc[p.train].eq(True).values]
    nss=np.array([i for i in p.train if p.stars[i].sid in set(h.source_id)])
    yr=np.array([i for i in p.train if p.stars[i].sid in set(h[h.period.between(330.,400.)].source_id)])
    assert set(p.s.hip_id.iloc[yr])=={68895,83000} and len(nss)==9 and len(old)==10
    rules={'near_year':yr,'DR4':nss,'DR4_or_prior':np.union1d(nss,old)}
    ids=pd.DataFrame([dict(source_id=p.stars[i].sid,hip_id=p.stars[i].hip,
                      tier=p.stars[i].st.tier,prior=int(i in old),**{k:int(i in v) for k,v in rules.items()}) for i in p.train])
    eg.save('nss_training',ids)
    if any(not (UP/b/'cache'/(sid+'.csv')).exists()
           for b in ('observation','outer') for sid in st.table('roster',UP/b).query("status=='included'").source_id):
        packets.validate(expand=True)
    stars={s.sid:s for s in st.cohort()+outer_stars()}
    assert len(stars)==99 and not set(ids.source_id).intersection(stars)
    F={sid:s.held() for sid,s in stars.items()}
    tau=st.tau_star()
    A=eg.wave(tau.a,eg.DAYS)[0]
    tab=st.table('comparison_stars')
    idx=np.vstack([p.train,np.random.default_rng(st.TRAIN_SEED).choice(p.train,(st.BOOT,len(p.train)))])
    rows=[];scores=[];target=[];coefs=[]
    for m,key in enumerate(st.METHODS):
        df=tab[tab.method==key].set_index('source_id').loc[list(stars)].reset_index()
        J=star_draws(df)
        assert J.shape==(10000,99)
        def evalset(B):
            return np.stack([prediction(s,F[sid],B,m) for sid,s in stars.items()],axis=1)
        refs={name:evalset(st.coefs(m,name)) for name in ('visits','old')}
        for name,x in refs.items():eg.check(x[0],df['cv_'+name])
        for label,bad in rules.items():
            B,n=draws(p,m,idx,bad)
            x=evalset(B)
            for j,t in enumerate(st.HKEYS+st.ZKEYS):
                q=st.interval(B[1:,j])
                coefs.append(dict(method=key,rule=label,n_train=n[0],term=t,value=B[0,j],lo=q[0],hi=q[1]))
            for name,oldscore in refs.items():
                gain=oldscore-x
                z=np.take_along_axis(gain[1:],J,axis=1)
                lo,hi=st.interval(np.median(z,axis=1))
                scores.append(dict(method=key,rule=label,n_train=n[0],reference=name,
                      n_test=len(stars),improved=np.sum(gain[0]>0),median=np.median(gain[0]),joint_low=lo,joint_high=hi,
                      draws=len(z),min_training_count=n.min(),max_training_count=n.max()))
            q=df[['source_id','hip_id','batch','tier','side']].assign(method=key,rule=label,n_train=n[0],rms=x[0],
                        gain_full=refs['visits'][0]-x[0],gain_old=refs['old'][0]-x[0])
            rows.append(q)
            cv=prediction(tau,tau.held(),B,m)
            orb=prediction(tau,tau.held(A),B,m)
            for E,d in [(cv,tau.X),(orb,np.c_[tau.X,A])]:
                eg.check(E[0],eg.rms(held(tau,m,tau.y[:,m]-tau.corr(B[0]),d)))
            lo,hi=st.interval(cv[1:]-orb[1:])
            target.append(dict(method=key,rule=label,n_train=n[0],no_orbit=cv[0],orbit=orb[0],
                       gain=cv[0]-orb[0],training_low=lo,training_high=hi))
            print(key,label,n[0],scores[-2]['median'],scores[-2]['joint_low'],scores[-2]['joint_high'],
                  'Tau',cv[0],orb[0],flush=True)
    eg.save('nss_tests',scores);eg.save('nss_tau',target)
    eg.save('nss_stars',pd.concat(rows,ignore_index=True));eg.save('nss_coefficients',coefs)
if __name__=='__main__':main()
