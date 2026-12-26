"""Later τ Ceti ESPRESSO spectra. No frequency selected on this instrument."""
from paths import *
from spectra import extract_dace
from reductions import robust_t
from season import regression,SEASONS,RVS_MAX,matrix,clean,series,labels
from velocities import rms
from kepler import unit_rv
from aspect import basis
from scipy.stats import t as tdist
import astrometry as ast
GUARDS=[('guard',1.e3),('uncut',np.inf),('narrow',200.),('HR11',1.e3)]
U=basis(*ast.bright().loc[PILOTS['Tau Ceti'][-1],['ra','dec']])[0]
FREQ=[339.5,349.,361.5,363.,RVS_MAX,Y,385.2]
def build():
    a=extract_dace(10700)
    ok=a.instrument_name.isin(['ESPRESSO18','ESPRESSO19'])&a.ccf_mask.eq('G9')&a.drs_qc&a.is_latest_drs
    d=a[ok&a.source_product_file_ext.isin(['POSTDRS_A','POSTDRS_TELL_CORR_A'])&
             np.isfinite(a.rv+a.rjd+a.rv_err)&a.rv_err.gt(0)].copy()
    assert set(d.target_catname)=={'* tau Cet'}
    d['prod']=np.where(d.source_product_file_ext.eq('POSTDRS_A'),'standard','telluric')
    d['t']=d.rjd+2400000.
    d['night']=np.floor(d.t).astype(int)
    d['era']=d.instrument_name
    d=d.sort_values(['prod','era','t','rv_id'])
    assert not d.duplicated(['prod','era','t']).any()
    h=d[d['prod']=='standard']
    assert len(h)==3267
    k=['era','t','night','ins_mode']
    assert set(map(tuple,h[k].values))==set(map(tuple,d[d['prod']=='telluric'][k].values))
    d['depart']=d.rv-d.groupby(['prod','era']).rv.transform('median')
    rows=[];info=[]
    for name,guard in GUARDS:
        m=d[abs(d.depart)<guard].copy()
        if name=='HR11':m=m[m.ins_mode=='SINGLEHR11']
        for (prod,era),q in d.groupby(['prod','era']):
            p=m[(m['prod']==prod)&(m.era==era)]
            info.append(dict(sample=name,product=prod,era=era,all_g9=len(q),accepted=len(p),
                        lost=len(q)-len(p),nights=p.night.nunique(),modes=p.ins_mode.nunique(),
                        start=p.t.min(),end=p.t.max(),absmax=abs(p.depart).max()))
        for (prod,era,night),p in m.groupby(['prod','era','night']):
            rr=p.rv.to_numpy()
            rows.append(dict(sample=name,product=prod,era=era,night=night,n=len(p),t=p.t.median(),rv=np.median(rr),
                        sigma=np.median(p.rv_err)/np.sqrt(len(p)),std=np.std(rr),span=np.ptp(rr),
                        season=int(np.floor((p.t.median()-SEASONS)/Y)),modes=','.join(sorted(p.ins_mode.unique()))))
    save('espresso_counts',info)
    save('espresso_exposures',d[['rv_id','t','prod','era','ins_mode','night','rv','rv_err','depart']],17)
    tab=pd.DataFrame(rows).sort_values(['sample','product','era','t'])
    for name,s in tab.groupby('sample'):
        a=s[s['product']=='standard'];b=s[s['product']=='telluric']
        assert set(zip(a.era,a.night))==set(zip(b.era,b.night))
    save('espresso_nights',tab,17)
    return tab
def slopes(X,y,u,groups):
    k=np.unique(groups)
    b=[]
    for j in k:
        a=groups!=j
        F=X[a]
        F=F[:,np.any(F!=0.,axis=0)]
        if np.linalg.matrix_rank(F)!=F.shape[1]:continue
        v=clean(F,u[a]);q=clean(F,y[a])
        if v@v>1.e-8:b.append(v@q/(v@v))
    return (min(b),max(b)) if b else (np.nan,np.nan)
def diagnostics(q,r,mode,details=False):
    X=matrix(q,mode,U)
    if np.linalg.matrix_rank(X)!=X.shape[1]:raise ValueError('Rank loss')
    t=q.t.values
    y=q.rv.values
    u=unit_rv(t,r)
    v,x=clean(X,np.column_stack([y,u])).T
    b=x@v/(x@x)
    err=v-b*x
    df=len(q)-X.shape[1]-1
    se=np.sqrt(err@err/df/(x@x))
    groups=np.unique(q.season)
    score=np.array([np.sum(err[q.season.values==k]*x[q.season.values==k])/(x@x) for k in groups])
    n=len(groups)
    gerr=np.linalg.norm(score)*np.sqrt(n*(len(q)-1)/((n-1)*df)) if n>1 else np.nan
    V=clean(X,regression(t,r.P))
    bc=np.linalg.lstsq(V,v,rcond=None)[0]
    e=v-V@bc
    cov=np.linalg.inv(V.T@V)*(e@e)/(df-1.)
    se2=np.sqrt(np.linalg.eigvalsh(cov)[1])
    loo=slopes(X,y,u,np.arange(len(q)))
    sj=slopes(X,y,u,q.season.values)
    robust,jit=robust_t(q,r) if mode=='offset' else (np.nan,np.nan)
    info=dict(nights=len(q),seasons=n,span=np.ptp(t),rank=X.shape[1],K=r.K,b=b,se=se,
      group_se=gerr,t4=robust,t4_jitter=jit,rms0=rms(v),predict_plus=rms(v-r.K*x),predict_minus=rms(v+r.K*x),
      projected=rms(x*r.K),scaled=rms(err),free_K=np.linalg.norm(bc),se2=se2,cond=np.linalg.cond(V),
      night_low=loo[0],night_high=loo[1],season_low=sj[0],season_high=sj[1])
    return info
def transfer_sources(r):
    values={}
    for name,q in series():
        if name in ['HARPS03','HARPS15']:continue
        X=matrix(q,'offset',U)
        sig=q.scale.values if name=='joint_RV' else np.ones(len(q))
        for p in FREQ:
            T=np.c_[X,regression(q.t.values,p)]
            fit=np.linalg.lstsq(T/sig[:,None],q.rv.values/sig,rcond=None)[0][-2:]
            values[name,p]=fit
    z=out('tau_peaks').query("method=='median' and model=='visits' and variant=='base' and window=='year'").iloc[0]
    assert abs(z.P-RVS_MAX)<1.e-6
    values['physical',RVS_MAX]=z.K*np.array([np.cos(np.radians(z.omega)),np.sin(np.radians(z.omega))])
    values['K26',r.P]=r.K*np.array([np.cos(np.radians(r.omega)),np.sin(np.radians(r.omega))])
    return values
def transfer(q,mode,source):
    X=matrix(q,mode,U)
    y=q.rv.values
    v=clean(X,y)
    t=q.t.values
    base=rms(v)
    res=[];points=[]
    for (label,p),b in source.items():
        T=regression(t,p)
        u=clean(X,T@b)
        z=clean(X,T)
        opt=np.linalg.lstsq(z,v,rcond=None)[0]
        free=rms(v-z@opt)
        rec=dict(source=label,P=p,K=np.linalg.norm(b),c=b[0],s=b[1],
                 phase=np.degrees(np.arctan2(b[1],b[0]))%360,projected=rms(u),
                 target_K=np.linalg.norm(opt),target_phase=np.degrees(np.arctan2(opt[1],opt[0]))%360,free=free,
                 baseline=base,predicted=rms(v-u),opposite=rms(v+u),gain=base-rms(v-u),scale=v@u/(u@u))
        gains=[]
        for season in np.unique(q.season):
            keep=q.season.values!=season
            Z=X[keep]
            Z=Z[:,np.any(Z!=0.,axis=0)]
            if np.linalg.matrix_rank(Z)!=Z.shape[1]:continue
            vv,uu=clean(Z,np.c_[v[keep],u[keep]]).T
            gains.append(rms(vv)-rms(vv-uu))
        rec['min_gain']=min(gains);rec['max_gain']=max(gains)
        res.append(rec)
        if label in ['K26','physical']:
            points.append(pd.DataFrame(dict(source=label,t=t,season=q.season.values,era=q.era.values,
                         v=v,nominal=u,fit=z@opt)))
    return res,points
def main():
    r=labels()['Tau Ceti']
    tab=build()
    diag=[];checks=[];points=[]
    source=transfer_sources(r)
    last=max(out('velocities').query('HD==10700').t)
    for (tag,prod),d in tab.groupby(['sample','product']):
        for era,z in [('combined',d)]+list(d.groupby('era')):
            z=z.sort_values('t').reset_index(drop=True)
            if era=='ESPRESSO19':assert z.t.min()>last
            for mode in ['offset','trend','berv']:
                key=dict(sample=tag,product=prod,era=era,model=mode)
                diag.append(dict(**key,**diagnostics(z,r,mode)))
                if tag!='guard':continue
                fits,obs=transfer(z,mode,source)
                checks.extend([dict(**key,**c) for c in fits])
                if mode=='offset' and era!='combined':
                    points.extend([g.assign(product=prod) for g in obs])
    result=save('espresso_fixed',diag,16);c=save('espresso_transfer',checks,16)
    save('espresso_points',pd.concat(points,ignore_index=True),16)
    print(result.query("product=='standard' and model=='offset'")[['sample','era','nights','rms0','b','se','group_se','t4','free_K','se2','season_low','season_high']].round(3).to_string(index=False))
    print(c.query("product=='standard' and model=='offset' and era=='ESPRESSO19' and (source=='physical' or source=='K26' or (source=='joint_RV' and P!=385.2))")[['source','P','K','target_K','baseline','predicted','opposite','gain','min_gain','max_gain']].round(4).to_string(index=False))
if __name__=='__main__':main()

