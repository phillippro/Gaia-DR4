"""Exploratory period competition in ξ Ser and an audit of a screened giant."""
from study import *
from positive import held
from companion_checks import raw
from rv_limits import AU

def run():
    stars={s.hip:s for s in cohort()}
    cat=raw('nss_two_body_orbit_supp')
    rv=raw('nss_two_body_orbit')
    histories=table('sb_orbits',I)
    rows=[]
    astro=[]
    for hip in [86263,51172]:
        s=stars[hip]
        r=cat[cat.source_id==s.sid].iloc[0]
        a=kepler(s.a,r.period,r.eccentricity,EPOCH+r.t_periastron)
        b=wave(s.a,r.period)[0]
        t=wave(s.a,385.2)[0]
        R={'DR4_shape_free_orientation':a,'DR4_circular':b,'annual':t}
        obs=s.a.copy()
        obs['hip_id']=hip
        if hip==86263:
            known=float(histories.loc[histories.match_hip==hip,'Per'].iloc[0])
            q=rv[rv.source_id==s.sid].iloc[0]
            v=wave(s.a,known)[0]
            u=wave(s.a,q.period)[0]
            R.update({'spectroscopic':v,'DR4_spectroscopic':u,'both':np.c_[v,a]})
            overlap=np.linalg.svd(project(residual(s.X,v)).T@project(residual(s.X,a)),compute_uv=False)
            info=dict(hip_id=hip,external=known,dr4_v=q.period,dr4_al=r.period,
                      overlap=overlap.tolist(),dr4_velocity_kms=q.semi_amplitude_primary,
                      projected_primary_uas=q.semi_amplitude_primary*1000*q.period*86400*np.sqrt(1-q.eccentricity**2)
                        /(2*np.pi*AU)*s.st.parallax*1.e3)
            dump('xi_ser_alias',info)
        for m,method in enumerate(METHODS):
            for model in ['raw','old','visits']:
                y=s.y[:,m]-s.corr(coefs(m,model)[0])
                z=held(s,m,y,s.X)
                for name,A in R.items():
                    e=held(s,m,y,np.c_[s.X,A])
                    w=residual(s.X,y)-residual(np.c_[s.X,A],y)
                    K=np.linalg.cond(np.c_[s.X,A])
                    rows.append(dict(hip_id=hip,method=method,model=model,orbit=name,n=s.st.n,baseline=rms(z),
                         rms=rms(e),gain=rms(z)-rms(e),component_rms=rms(w),condition=K,
                         groups_better=sum(np.sum(e[s.g==g]**2)<np.sum(z[s.g==g]**2) for g in np.unique(s.g)),
                         groups=s.st.groups))
                    if model=='visits':
                        obs[method+'_observed']=residual(s.X,y)
                        obs[method+'_'+name]=w
        astro.append(obs)
    store_table('orbit_competition',rows)
    store_table('orbit_examples',pd.concat(astro,ignore_index=True))
    print(pd.DataFrame(rows).query("model=='visits' and method=='median'")[['hip_id','orbit','baseline','rms','gain','groups_better','groups']].round(2).to_string(index=False))
if __name__=='__main__':run()
