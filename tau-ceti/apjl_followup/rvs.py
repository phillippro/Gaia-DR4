"""Gaia DR4 contemporaneous spectroscopy, a separate observable on the same mission."""
from paths import *
from kepler import unit_rv,velmat
from scipy.optimize import minimize_scalar
from scipy.stats import t as tdist
from urllib.parse import urlparse,parse_qs
from types import SimpleNamespace
import json,sys
BAD_STATUS=[1,4,5,6,9,11,13,15] # DR4 data model Table for outlier_status, not a bit mask

def source_ids(url):
    return parse_qs(urlparse(url).query)['ID'][0].split(',')
def filter_rows(d):
    assert not d.duplicated(['source_id','transit_id']).any()
    assert d.solution_id.notna().all() and d.rv_validity_flag.dtype==bool
    ok=d.rv_validity_flag & d.rv_assumed_sb2.eq(False) & d.rv_invalid_reason.eq(0)
    ok &= np.isfinite(d.obs_time_rv+d.radial_velocity+d.radial_velocity_error)&(d.radial_velocity_error>0)
    d=d.copy()
    d['single']=ok
    d['keep']=ok & ~d.outlier_status.isin(BAD_STATUS)
    return d

def raw_data(partial=False):
    req=json.loads((OUT/'rvs_requests.json').read_text())
    flags=out('epoch_availability').set_index('source_id')
    packets=[];missing={};queried={}
    for fname,url in req.items():
        fn=RAW/fname
        if partial and (not fn.exists() or not fn.read_bytes().endswith(b'\n')):continue
        assert fn.read_bytes().endswith(b'\n')
        exp=source_ids(url)
        t=read(fn)
        assert set(t.source_id)<=set(exp) and t.transit_id.notna().all()
        packets.append(t)
        for sid in exp:queried[sid]=fname
        for sid in sorted(set(exp)-set(t.source_id)):
            extra='rvone_'+sid+'.raw'
            missing[extra]=url.replace(url.split('ID=')[1].split('&')[0],sid)
            if (RAW/extra).exists() and (RAW/extra).stat().st_size>0:
                v=read(RAW/extra)
                assert set(v.source_id)<={sid}
                packets.append(v)
                queried[sid]=extra
    if partial:
        (TMP/'pending_rvs.json').write_text(json.dumps(missing,indent=2)+'\n')
    else:
        assert len(queried)==flags.has_epoch_rv.sum()==195
        (OUT/'rvs_retry.json').write_text(json.dumps(missing,indent=2)+'\n')
        assert all((RAW/k).exists() for k in missing),list(missing)
    d=filter_rows(pd.concat(packets,ignore_index=True))
    d=d.sort_values(['source_id','obs_time_rv']).reset_index(drop=True)
    records=[]
    for sid,q in flags.iterrows():
        z=d[d.source_id==sid]
        assert not len(z) or q.has_epoch_rv
        status='no_flag' if not q.has_epoch_rv else ('empty' if not len(z) else 'no_usable' if not z.keep.any() else 'usable')
        records.append(dict(source_id=sid,batch=queried.get(sid,''),status=status,expected=q.rv_nb_transits,
            primary=q.primary,candidate=q.candidate,returned=len(z),n_valid=z.rv_validity_flag.sum(),
            n_sb2=(z.rv_validity_flag&z.rv_assumed_sb2).sum(),single=z.single.sum(),n=z.keep.sum()))
    if not partial:
        save('rvs_available',records)
        save('rvs_rows',d[['solution_id','source_id','transit_id','obs_time_rv','rv_validity_flag','rv_invalid_reason','rv_assumed_sb2',
             'outlier_status','radial_velocity','radial_velocity_error','rv_systematic_corr','single','keep']],17)
        named=filter_rows(read(RAW/'velocity6.raw'))
        for sid,x in named.groupby('source_id'):
            y=d[d.source_id==sid]
            for c in ['obs_time_rv','radial_velocity','radial_velocity_error','keep']:
                pd.testing.assert_series_equal(x.set_index('transit_id')[c].sort_index(),y.set_index('transit_id')[c].sort_index())
    return d

def data(d,sid,choice='keep'):
    q=d[(d.source_id==sid)&d[choice]].copy().sort_values('obs_time_rv')
    # Barycentric correction and calibration already included in catalogue RV.
    q=q.assign(t=q.obs_time_rv+2455197.5,rv=q.radial_velocity*1.e3,sigma=q.radial_velocity_error*1.e3,era='RVS')
    return q

def solve(x,y,s,free=True):
    """Gaussian fit profiling a nonnegative additive jitter, including the determinant."""
    def fit(j,return_all=False):
        sig=np.hypot(s,j)
        A=x/sig[:,None]
        b=np.linalg.lstsq(A,y/sig,rcond=None)[0]
        res=y-x@b
        value=np.sum((res/sig)**2+2*np.log(sig))
        if not return_all:return value
        return value,b,res,sig
    j=0.
    if free:
        z=minimize_scalar(fit,bounds=(0.,max(1.,np.ptp(y))),method='bounded',options=dict(xatol=1.e-6))
        if z.fun<fit(0)-1.e-8:j=float(z.x)
    return (j,)+fit(j,True)
def assess(r,d,free=True):
    n=len(d)
    t=d.t.to_numpy()
    s=d.sigma.to_numpy()
    y=d.rv.to_numpy()
    x=unit_rv(t,r)
    g=np.r_[0,np.cumsum(np.diff(t)>7.)]
    ones=np.ones((n,1))
    A=np.c_[ones,x]
    j,cost,b,res,err=solve(A,y,s,free)
    ng=int(g.max()+1)
    info=dict(label=r.label,source_id=r.source_id,n=len(y),groups=ng,span=np.ptp(t),period=r.P,K=r.K,
              b=b[-1],jitter=j,rv_scatter=np.std(y),median_error=np.median(s),rms=np.std(res),chi2=np.sum((res/err)**2))
    w=1./err**2
    inv=np.linalg.inv(A.T@(w[:,None]*A))
    se=np.sqrt(inv[1,1])
    influence=inv[-1]@A.T*(w*res)
    cs=(np.linalg.norm(np.bincount(g,weights=influence))*np.sqrt(ng*(n-1)/((ng-1)*(n-2)))) if ng>1 else np.nan
    info.update(se=se,se_group=cs,df=n-2,
        upper_t=abs(b[-1])+tdist.ppf(.975,ng-1)*cs if ng>1 else np.nan)
    for name,v in [('null',0.),('plus',r.K),('minus',-r.K)]:
        jit,f,coef,rs,_=solve(ones,y-x*v,s,free)
        info['j_'+name]=jit
        info['dev_'+name]=f-cost
    info['dev_fixed']=min(info['dev_plus'],info['dev_minus'])
    V=velmat(t,r.P,r.e,r.t0)
    fit2=np.c_[ones,V]
    if n>=10 and ng>=5 and np.linalg.cond(fit2)<1.e3:
        jit,f,coef,rs,ss=solve(fit2,y,s,free)
        cov=np.linalg.inv(fit2.T@(fit2/ss[:,None]**2))[1:,1:]
        info.update(amplitude_2=np.linalg.norm(coef[1:]),err_max_2=np.sqrt(np.linalg.eigvalsh(cov)[1]),
           omega_2=np.degrees(np.arctan2(coef[2],coef[1]))%360.,j_2=jit,improve_2=cost-f)
    vs=y-np.average(y,weights=w)
    xs=x-np.average(x,weights=w)
    rows=pd.DataFrame(dict(label=r.label,source_id=r.source_id,transit_id=d.transit_id,t=t,v=vs,x=xs,err=err,sigma=s,
                group=g,fixed=xs*r.K,scaled=xs*b[1],res=res))
    return info,rows

def main(quick=False):
    full=filter_rows(read(RAW/'velocity6.raw')) if quick else raw_data()
    cases=out('orbits')
    samples=[('case',cases)]
    if not quick:samples.append(('family',out('oa_elements')))
    results=[];points=[]
    for sample,records in samples:
        for r in records.itertuples():
            for noise,version in [('profile','keep'),('formal','keep'),('profile','single')]:
                z=data(full,r.source_id,version)
                if len(z)<4 or np.ptp(z.t.values)<1:continue
                info,rows=assess(r,z,noise=='profile')
                results.append(dict(sample=sample,noise=noise,selection=version,**info))
                if version=='keep' and noise=='profile':
                    points.append(rows.assign(sample=sample))
                    if sample=='case':print(r.label,len(z),np.round([r.K,info['b'],info['se'],info['se_group'],info['jitter'],info['dev_fixed'],info['dev_null'],info.get('amplitude_2',0.)],1))
    if not quick:
        save('rvs_fits',results)
        save('rvs_residuals',pd.concat(points,ignore_index=True),17)
        print(out('rvs_available').groupby('status')[['returned','n']].agg(['size','sum']))
if __name__=='__main__':main('--quick' in sys.argv)

