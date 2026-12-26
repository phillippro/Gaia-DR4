"""Exploratory follow-up for RV hosts in the two magnitude tests.

Keep the entire list. The second ephemeris for ups And was chosen after seeing
the initial gain for d. Neither calibration nor detection rules change here.
"""
from study import *
from brightness_test import params,TAGS
from rv_limits import AU
from cap_archive import reduce as cap_reduce
from brightness_archive import reduce as first_reduce

# McArthur et al. 2010 ApJ 715 1203, Table 13. JD = T + 2,400,000.
# We only fix P,e,Tperi. Refit all four sky constants, never the HST orientation.
ALT={'ups And c':(240.9402,.245,2449922.532,53.480),
     'ups And d':(1281.507,.316,2450059.382,67.740)}
def pars(u,name):
    if name=='McArthur10':return ALT[u.pl_name]
    return u.pl_orbper,u.pl_orbeccen,u.pl_orbtper,u.pl_rvamp
def basis(s,p,e,t,k):
    return kepler(s.a,p,e,t) if np.isfinite(e+t) else wave(s.a,p)[0]
def single(batch,hip):
    row=table(batch+'_roster')
    r=row[(row.hip_id==hip)&(row.status=='included')].iloc[0]
    fn=ROOT/batch/'cache'/(r.source_id+'.csv')
    if not fn.exists():(cap_reduce if batch=='captest' else first_reduce)()
    return epoch_star(r.source_id,r.side,r.phot_g_mean_mag,r.bp_rp,r.parallax,
                  r.radial_velocity if np.isfinite(r.radial_velocity) else 0.,hip,fn)
def calculate(s,orbits,u,source,nuisance,out):
    p,e,t,k=pars(u,source)
    a=basis(s,p,e,t,k)
    X=s.X
    if nuisance:
        v=next(o for o in orbits if o.pl_name==nuisance)
        X=np.c_[X,basis(s,*pars(v,source))]
    group=np.unique(s.g)
    assert np.array_equal(group,np.arange(1,len(group)+1))
    A=residual(X,a)
    E=s.held(X[:,5:]) if nuisance else s.held()
    F=s.held(np.c_[X[:,5:],a])
    rng=np.random.default_rng(23122600+int(s.hip))
    idx=rng.integers(len(group),size=(BOOT,len(group)))
    ind=np.eye(len(group))[s.g-1]
    count=ind.sum(0)[idx].sum(1)
    def boot(err):
        return np.sqrt(np.take_along_axis((err[1:]**2)@ind,idx,axis=1).sum(1)/count)
    # Geometric minimum reflex axis for the catalogued RV solution, no angular fit.
    scale=k*p*86400*np.sqrt(1.-e*e)*1e3*s.st.parallax/(2*np.pi*AU)
    for m,method in enumerate(METHODS):
        for key in TAGS:
            b=params(s,m,key)
            y=s.y[:,m]-s.corr(b[0])
            ry=residual(X,y)
            cf=np.linalg.lstsq(A,ry,rcond=None)[0]
            u1,u2=np.linalg.svd(cf.reshape(2,2),compute_uv=False)
            x0=errors(E,s,b,m)
            x1=errors(F,s,b,m)
            r0,r1=rms(x0[0]),rms(x1[0])
            lo,hi=interval(boot(x0)-boot(x1))
            group_gain=(x0[0]**2-x1[0]**2)@ind
            out.append(dict(source_id=s.sid,hip_id=s.hip,label=u.pl_name,source=source,
                baseline=nuisance or 'five',method=method,model=key,period_d=p,e=e,tperi=t,K_mps=k,
                shape='Kepler' if np.isfinite(e+t) else 'circular',plx_mas=s.st.parallax,asini_uas=scale,
                n=s.st.n,groups=len(group),better=int((group_gain>0).sum()),cv0=r0,cv1=r1,gain=r0-r1,
                lo=lo,hi=hi,fitted_axis_uas=u1,fitted_minor_uas=u2,
                rms_signal=rms(A@cf),condition=np.linalg.cond(np.c_[X,a])))
def main():
    out=[]
    for batch in ('brightness','captest'):
        rv=table('rv_archive',ROOT/batch)
        check=table(batch+'_rv_periods')
        for hip in check.hip_id.unique():
            s=single(batch,hip)
            orbits=list(rv[(rv.hip_id==hip)&rv.pl_orbper.notna()].itertuples())
            for u in orbits:
                calculate(s,orbits,u,'archive','',out)
                if u.pl_name in ALT:
                    other=next(k for k in ALT if k!=u.pl_name)
                    calculate(s,orbits,u,'archive',other,out)
                    calculate(s,orbits,u,'McArthur10','',out)
                    calculate(s,orbits,u,'McArthur10',other,out)
        z=pd.DataFrame(out).query("source=='archive' and baseline=='five'")
        ref=check.merge(z,on=['source_id','label','model','method'],validate='one_to_one',suffixes=('_ref',''))
        assert len(ref)==len(check)
        close(ref[['base','cv4','radius']],ref[['cv0','cv1','fitted_axis_uas']])
    z=pd.DataFrame(out)
    store_table('rv_hosts',z)
    print(z.query("method=='median' and model=='capped'")[['label','source','baseline','asini_uas','cv0','cv1','gain','lo','hi','better','groups']].round(2).to_string(index=False))
if __name__=='__main__':main()
