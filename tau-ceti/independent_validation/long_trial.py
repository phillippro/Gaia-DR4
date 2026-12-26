"""A fixed earlier long-period orbit tested on the revised visits. No new orbit search."""
from study import *
from target_checks import one_csv,motion
from scipy.stats import chi2
from copy import copy
D=I/'prior'

def old_rv():
    a=table('rv_periods',D)
    amp=np.hypot(a.cos.values,a.sin.values)
    cov=a[['cov00','cov01','cov01','cov11']].values.reshape(-1,2,2)
    e=np.linalg.eigvalsh(cov)
    assert e.min()>0
    close(amp,a.K)
    close(a.upper95.values,amp+np.sqrt(chi2.ppf(.95,2)*e[:,1]))
    b=a[['cos','sin']].values
    close(a.gain.values,np.sum(b*np.linalg.solve(cov,b[...,None])[...,0],axis=1),.0001)
    t=a[a.period.eq(385.2)].copy()
    assert len(t)==6
    t['max_band_upper']=[x.upper95.max() for _,x in a[a.period.between(379.4,391.)].groupby(
             ['variant','noise','short','trend'],sort=False)]
    store_table('archived_rv',t)
    return t

def projection(r,year):
    phase=r.phase_rad+2*np.pi*(year-2017.5)/r.years
    c=np.cos(r.node_from_east_rad);s=np.sin(r.node_from_east_rad)
    return r.star_mas*np.stack([c*np.cos(phase)-s*r.cos_i*np.sin(phase),
                    s*np.cos(phase)+c*r.cos_i*np.sin(phase)],axis=-1)

def previous(r):
    traj=table('long_track',D)
    close(projection(r,traj.year.values),traj[['east','north']].values)
    close(r.K_mps*np.cos(r.phase_rad+2.*np.pi*(traj.year.values-2017.5)/r.years),traj.rv_mps.values)
    joint=table('joint',D).query("case=='field'").iloc[0]
    close([r.null_search_p,r.years,r.gain],[(1+joint.grid_count)/(1+joint.n),joint.best_grid_period,joint.grid_gain])
    m=table('long_design',D)
    b={}
    for mission in ('hip','gaia'):
        w=m.query("mission==@mission")
        t=projection(r,w.year.values)
        al=(t*w[['east','north']].values).sum(1)
        X=w[['x0','x1','x2','x3','x4']].values
        b[mission]=np.linalg.lstsq(X*w.sqrt_w.values[:,None],al*w.sqrt_w.values,rcond=None)[0]
    old=table('proper_motion',D)
    close(np.loadtxt(D/'long_map.tsv')@np.r_[b['hip'],b['gaia']],old.model.values)
    close(old.model,table('long_motion',D).model)
    return old,b['hip']

def run():
    old_rv()
    r=table('nominal',D).iloc[0]
    old,bhip=previous(r)
    h=motion.hip2(one_csv('hip2_esa.csv'))
    g=motion.gaia(one_csv('dr4.csv'))
    s=tau_star()
    raw=Epochs(ROOT/'mirror/esa_tau.csv',plx=g.v[2],rv=motion.RV)
    z=copy(raw)
    z.y=raw.y-(projection(r,2017.5+raw.t)*raw.x[:,:,:2]).sum(-1)
    # Use the identical perspective map as for the Gaia endpoint diagnostic.
    def rem(b,hp):
        source=g.shift(np.r_[b[:2],b[4]-g.v[2],b[2:4]-g.v[3:]])
        return motion.residual(hp.v,source.v,g.epoch-h.epoch,motion.RV)[:4]
    hist=table('endpoint_refits')
    out=[];record=[]
    for mi,method in enumerate(METHODS):
        bias=s.corr(coefs(mi,'visits')[0])/1000
        data=[]
        for obs,hp in [(raw,h),(z,h.shift(-bhip))]:
            err=np.empty(len(s.g))
            for k in range(1+s.st.groups):
                use=s.g!=k
                b,_,_,y=obs.reduce(use)
                v=y[method]-bias
                p=np.linalg.lstsq(obs.h[use],v[use],rcond=None)[0]
                e=(v-obs.h@p)*1000.
                if k==0:
                    delta=rem(b+p,hp)
                    res=e
                else:err[~use]=e[~use]
            data.append((res,err,delta))
        (r0,e0,m0),(r1,e1,m1)=data
        ref=hist.query("method==@method and model=='visits' and fit=='base'").iloc[0]
        close(m0,ref[['hip_E','hip_N','east','north']].to_numpy(float))
        # A separate visit-centre linear prediction clarifies what the CCD aggregation changes.
        orbit=1000.*np.sum(projection(r,2017.5+raw.time)*raw.h[:,:2],axis=1)
        pred=residual(raw.h,orbit)
        groups=np.eye(s.st.groups)[s.g-1]
        idx=np.random.default_rng(23122577).integers(s.st.groups,size=(BOOT,s.st.groups))
        def dist(x):
            return np.sqrt((x*x@groups)[idx].sum(1)/groups.sum(0)[idx].sum(1))
        lo,hi=interval(dist(e0)-dist(e1))
        row=dict(method=method,period_yr=r.years,alpha_mas=r.star_mas,nominal_K=r.K_mps,
               formal_cv0=rms(e0),formal_cv1=rms(e1),gain=rms(e0)-rms(e1),lo=lo,hi=hi,
               fit_rms0=rms(r0),fit_rms1=rms(r1),observed_shift=rms(r0-r1),
               linear_prediction=rms(pred),approximation_error=rms(pred-r0+r1),
               norm0=np.linalg.norm(m0[2:]),norm1=np.linalg.norm(m1[2:]))
        for kind,mv in [('original',m0),('residual',m1),('difference',m0-m1)]:
            row.update({kind+'_'+k:value for k,value in zip(['hip_e','hip_n','gaia_e','gaia_n'],mv)})
        out.append(row)
        record.append(pd.DataFrame(dict(method=method,transit_id=s.a.transit_id,year=2017.5+raw.time,group=s.g,
           null_resid=r0,trial_resid=r1,projected=pred,full=orbit,held_null=e0,held_trial=e1)))
    v=table('hip_visits')
    wh=1./v.sigma_uas.values
    X=np.array([v.CPSI,v.SPSI,v.PARF,v.EPOCH*v.CPSI,v.EPOCH*v.SPSI]).T
    # HIP2 scan angles use their archived rounding. Use the unit scan vectors for the orbit.
    u=table('long_design',D).query("mission=='hip'")
    close(u.year.values,v.year.values)
    hiporb=1000.*(projection(r,u.year.values)*u[['east','north']].values).sum(1)
    pred=residual(X*wh[:,None],hiporb*wh)/wh
    y=v.observed_uas.values
    dchi2=np.sum(wh**2*(y**2-(y-pred)**2))
    store_table('long_trial',out)
    store_table('long_gaia',pd.concat(record,ignore_index=True))
    store_table('long_hip',v[['year','IORB','observed_uas','sigma_uas']].assign(full=hiporb,projected=pred))
    dump('long_hip',dict(rms_h=rms(pred),gain_chi2=dchi2,
      rms0=rms(y),rms1=rms(y-pred),preexisting_search_fraction=r.null_search_p))
    print(pd.DataFrame(out).T.round(6).to_string())
    print('HIP2 fixed orbit',rms(pred),dchi2)
if __name__=='__main__':run()

