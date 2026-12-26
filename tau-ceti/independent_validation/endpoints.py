"""Map a refitted Gaia window to Hipparcos-2 using perspective and tangent transport."""
from study import *
from target_checks import one_csv,motion,harmonics,DAYS

def run():
    h=motion.hip2(one_csv('hip2_esa.csv'))
    g=motion.gaia(one_csv('dr4.csv'))
    dt=g.epoch-h.epoch
    assert dt==26.25
    old=table('epoch_estimates',ROOT/'training/inputs')
    s=tau_star()
    raw=Epochs(ROOT/'mirror/esa_tau.csv',plx=g.v[2],rv=motion.RV)
    assert list(raw.ids)==list(s.a.transit_id)
    rows=[]
    cv=[]
    def source(b):
        return g.shift(np.r_[b[:2],b[4]-g.v[2],b[2:4]-g.v[3:]])
    def rem(b,hp=h):
        return motion.residual(hp.v,source(b).v,dt,motion.RV)[:4]
    cg=motion.residual(h.v,g.v,dt,motion.RV)
    print('Published endpoints',cg[:4].round(5),flush=True)
    # The published catalogue and the epoch refits are different estimators.
    dump('catalogue',dict(H_E=cg[0],H_N=cg[1],G_E=cg[2],G_N=cg[3],dt=dt,plx=g.v[2],rv=motion.RV))
    folds=[(g0,s.g!=g0) for g0 in range(0,s.st.groups+1)]
    reductions=[raw.reduce(keep) for _,keep in folds]
    for m,method in enumerate(METHODS):
        for fitname,X in [('base',raw.h),('K35',np.c_[raw.h,harmonics(s)]),
                          ('annual',np.c_[raw.h,wave(s.a,DAYS)[0]])]:
            for name in NAMES:
                coeff=coefs(m,name)
                bias=s.corr(coeff)/1.e3
                def estimate(k):
                    j,keep=folds[k]
                    b,_,_,v=reductions[k]
                    y=v[method]-bias[0]
                    return b+np.linalg.lstsq(X[keep],y[keep],rcond=None)[0][:5]
                b=estimate(0)
                v=rem(b)
                by=np.stack([estimate(k) for k in range(1,len(folds))])
                jack=np.stack([rem(z) for z in by])
                u=jack-jack.mean(axis=0)
                V=u.T@u*((len(u)-1)/len(u))
                # Calibration prediction uncertainty is a separate contribution.
                z=-(bias[1:]-bias[0])@np.linalg.pinv(X)[:5].T
                J=np.column_stack([rem(b+d)-rem(b-d) for d in np.eye(5)])/2.
                for k in [0,31,151]:
                    close(rem(b+z[k]),v+J@z[k],2.e-7)
                Vcal=J@np.cov(z,rowvar=False)@J.T
                A=np.column_stack([rem(b,h.shift(d))-rem(b,h.shift(-d)) for d in np.eye(5)])/2.
                Vhip=A@h.cov@A.T
                K=V+Vcal+Vhip
                for why,W in [('group',V),('calibration',Vcal),('hip_formal',Vhip),('sum',K)]:
                    cv.append(dict(method=method,model=name,fit=fitname,source=why,
                        **{f'c{i}{j}':W[i,j] for i in range(4) for j in range(4)}))
                k0=dict(method=method,model=name,fit=fitname,ra_offset=b[0],dec_offset=b[1],pmra=b[2],pmdec=b[3],
                        plx=b[4],hip_E=v[0],hip_N=v[1],east=v[2],north=v[3],norm=np.linalg.norm(v[2:]),
                        jack_E=np.sqrt(V[2,2]),jack_N=np.sqrt(V[3,3]),cal_E=np.sqrt(Vcal[2,2]),cal_N=np.sqrt(Vcal[3,3]),
                        se_E=np.sqrt(K[2,2]),se_N=np.sqrt(K[3,3]),rho=K[2,3]/np.sqrt(K[2,2]*K[3,3]),
                        omit_min=np.min(np.linalg.norm(jack[:,2:],axis=1)),omit_max=np.max(np.linalg.norm(jack[:,2:],axis=1)))
                if name in ['raw','old'] and fitname=='base':
                    u0=old[(old.method==method)&(old.offset==dict(raw='none',old='external')[name])].iloc[0]
                    close([*b,v[2],v[3],k0['jack_E'],k0['jack_N']],
                           u0[['position_e','position_n','pmra','pmdec','plx','east','north','jk_e','jk_n']].values.astype(float),1.5e-6)
                rows.append(k0)
    store_table('endpoint_refits',rows)
    store_table('endpoint_cov',cv)
    print(pd.DataFrame(rows).query("fit=='base' and model in ['raw','old','visits']")[['method','model','east','north','norm','se_E','se_N']].round(5).to_string(index=False))
if __name__=='__main__':run()
