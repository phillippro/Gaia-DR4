"""What can an eight-visit replication answer? No averaging over fitted posteriors."""
from cd import *
def k2(t):
    orbit=[r for r in read(I/'clock.csv') if r['n']=='2']
    def pred(r):
        per,amp,ph,ec,arg=[float(r[k])for k in ['P','K','M0','e','w']]
        return amp*g(t,per,ph+(a0-t0)*2*np.pi*(1/per-1/P)-M0,ec,arg)
    return pred(orbit[0])+pred(orbit[1])
def scenarios(slots,name,sim=32768):
    rng=np.random.default_rng(20261230)
    t=np.column_stack([rng.choice([float(p['bjd_tdb'])for p in v],sim) for _,v in slots])
    assert (np.diff(t,axis=1)>0).all()
    t[0]=np.array([float(r['bjd_tdb'])for r,_ in slots])
    y=g(t)
    x=y-y.mean(axis=1)[:,None]
    ll=np.linalg.norm(x,axis=1)
    tests=[('reference',y),('P-2d',g(t,P-2)),('P+2d',g(t,P+2)),
           ('P-4d',g(t,P-4)),('P+4d',g(t,P+4)),('two_orbits',k2(t)/K)]
    rows=[]
    for case,alternative in tests:
        lev=(x*alternative).sum(axis=1)/ll
        assert np.isfinite(lev).all()
        for sigma in [100.,150.]:
            for a in [120.,222.,K]:
                if case=='two_orbits' and a!=K:continue
                power=norm.cdf(lev*a/sigma-norm.ppf(.99))
                v=dict(plan=name,true_shape=case,sigma_ms=int(sigma),K_ms=fmt(a),test='one_fixed',n=sim-1,
                       nominal=fmt(power[0],5),mean=fmt(power[1:].mean(),5),
                       p05=fmt(np.quantile(power[1:],.05),5),p95=fmt(np.quantile(power[1:],.95),5))
                rows.append(v)
                if sigma==100 and a==222:print(name,case,v['nominal'],v['mean'],v['p05'])
    return rows
def calibration(slots,name,n=120000):
    t=np.array([float(r['bjd_tdb'])for r,_ in slots])
    y=g(t)
    x=y-y.mean()
    u=x/np.linalg.norm(x)
    rng=np.random.default_rng(2251)
    out=[]
    for days,rho in [(1.,0.),(30.,.3),(60.,.5)]:
        C=np.eye(len(t))*(1-rho)+rho*np.exp(-np.abs(t[:,None]-t[None,:])/days)
        # If using the fixed contrast, calibrate its variance for correlated noise.
        # This keeps the reference amplitude estimator unchanged.
        scale=np.sqrt(u@C@u)
        noise=rng.normal(size=(n,len(t)))@np.linalg.cholesky(C).T@u
        for a in [0.,120.,222.,K]:
            s=np.dot(u,y)*a/100.
            z=norm.ppf(.99)
            raw=np.mean(noise+s>z)
            corrected=np.mean((noise+s)/scale>z)
            pred=norm.cdf(s/scale-z)
            assert abs(pred-corrected)<.007
            out.append(dict(plan=name,timescale_d=days,rho=rho,sigma_ms=100,K_ms=fmt(a),
                   scale=fmt(scale,4),n=n,naive_rejection=fmt(raw,5),calibrated=fmt(corrected,5),analytic=fmt(pred,5)))
    return out
def compare(slots,name):
    # For the specified wave, independent H & K amplitudes each have a floating
    # zero point. The common velocity cancels from the H-K contrast.
    t=np.array([float(r['bjd_tdb'])for r,_ in slots])
    x=g(t);ll=np.linalg.norm(x-x.mean())
    out=[]
    for h,k,rho in [(100,100,0),(100,150,0),(100,100,.4),(100,100,-.3)]:
        sd=np.sqrt(h*h+k*k-2*rho*h*k)/ll
        for delta in [0.,100.,120.,222.,K]:
            cut=norm.ppf(.995)
            rejection=norm.cdf(-cut-delta/sd)+norm.sf(cut-delta/sd)
            out.append(dict(plan=name,noise_H=h,noise_K=k,rho=rho,delta=fmt(delta),se_delta=fmt(sd),
                           halfwidth95=fmt(norm.ppf(.975)*sd),power_1pct_two_sided=fmt(rejection,5)))
    return out
if __name__=='__main__':
    ws=[r for r in read(O/'windows.csv')if r['target']=='CD']
    for f,tag in [(scenarios,'stress'),(calibration,'mock'),(compare,'chromatic')]:
        rows=[]
        for name,slots in plans(ws):rows.extend(f(slots,name))
        save(O/('cd_'+tag+'.csv'),rows)
