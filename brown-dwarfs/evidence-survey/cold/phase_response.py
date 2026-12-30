"""Inject the measured ZTF sinusoid and repeat the TESS time reduction.

At each fitted source, the projection of the spatial model onto itself
is one. Inject into its time stream before detrending and clipping.
For profile mismatch use the measured transfer matrices with the
already estimated auxiliary channels fixed. Model a constant fractional
signal. Do not assume different filters have identical colour responses.
"""
from ffi_series import *
from copy import copy
from itertools import product
from collections import defaultdict
# Brightness scales in e/s. A single scale is used across all sectors
# so noise in the estimated DC flux does not enter the signal model.
SITES={0:(160.,'ATB'),5:(900.,'AHB'),10:(24.,'BHA')}
EXTRA={4:0,9:5,14:10}
def jobs():
    return list(product([0,4,5,9,10,14],['full','image','basic','grid','broad','split']))
def band(k):
    return SITES[EXTRA.get(k,k)]
def pull(k):
    a=rd(U/f'phaseMain/fit_{k}.csv')[0]
    assert a['study']=='ztf' and a['training'] in ('field','noTESS')
    return a
def transfer(key,s,case,src,site):
    tab=rd(U/f'light/transfer_{key}_{s}.csv')
    cols={'H':'AC','M':'AB','T':'ABC'}.get(site,site)
    rows=[v for v in tab if v['case']==case and v['input']==src]
    z={r['response']:sum(float(r[c])for c in cols)for r in rows}
    assert len(z)==7
    if case=='full':
        assert abs(z['fitted']-float(src in cols))<1.e-6
    return z
def fit(a,p,phase):
    w=np.sqrt(a.w);Q=np.linalg.qr(w[:,None]*a.X,mode='reduced')[0]
    wave=TWO*((a.t-2500.)/p-phase)
    y=a.y*w;v=np.sinc(a.dt/p)*w*np.cos(wave);y-=Q@(Q.T@y)
    x=v-Q@(Q.T@v)
    orth=w*np.sinc(a.dt/p)*np.sin(wave);orth-=Q@(Q.T@orth)
    H=np.column_stack([x,orth])
    ctrl=np.linalg.lstsq(a.X*w[:,None],a.y*w,rcond=None)[0]
    assert max(abs(y-(a.y-a.X@ctrl)*w))<1.e-6
    z=dict(t=a.t,n=len(w),r=y,x=x,h=H,weight=x@x,xy=x@y,lev=(Q*Q).sum(1),kept=x@x/(v@v))
    return SimpleNamespace(**z)
def trial(block,key,lab,case,site,p,phase,ratio):
    src=lab['star'][3];trans=[];out=[];segs=[]
    for v in block:
        z=fit(v,p,phase)
        y=transfer(key,v.s,case,src,site)
        z.s=v.s;z.spatial=y
        # Detector timing at the two sources differs by less than 0.15 s.
        # Use the true source's barycentric epoch on every extracted channel.
        sign=np.cos(TWO*((v.t-2500.)/p-phase))*np.sinc(v.dt/p)
        e=np.expm1(ratio*sign);e0=ratio*sign
        j=v.s
        nominal=lab['flux']*ratio
        m=lab['flux']*e
        for response,transmission in y.items():
            d=copy(v.d);d.y=v.d.y+m*transmission
            now=process(d,'main',False)
            candidate=fit(now,p,phase)
            signal=(candidate.xy/candidate.weight-z.xy/z.weight)/nominal
            # Validate exact response for a unit increase, with held
            # weights and baseline, using an independent normal solve.
            T=np.c_[v.X,sign];B=T*np.sqrt(v.w)[:,None]
            w=np.linalg.lstsq(B,np.sqrt(v.w)[:,None]*np.c_[v.d.y,d.y,v.d.y+transmission*sign],rcond=None)[0][-1]
            err=abs((w[2]-w[0])-transmission)
            assert err<1.e-6
            trans.append(dict(**lab,sector=j,response=response,ideal=transmission,refit=signal,
                           check=err,nonlinear=(w[1]-w[0])/nominal-transmission,
                           estimate=candidate.xy/candidate.weight,weight=candidate.weight,
                           weight0=z.weight,raw=z.xy/z.weight,support=z.kept,original=v.d.ref,
                           clip0=v.info['nclip'],clip1=now.info['nclip']))
        segs.append(z)
    return segs,trans
def assess(lab,g,d,N,sd,part):
    cat=lambda k:np.concatenate([getattr(v,k)for v in g])
    t=cat('t');lev=cat('lev');x=cat('x');y=cat('r');h=cat('h')
    a=x@x;dot=x@y;mean=dot/a
    free=np.linalg.lstsq(h,y,rcond=None)[0];A=np.linalg.solve(h.T@h,h.T)
    assert max(abs(A@y-free))<1.e-6
    # Use a sign distribution of the conditional errors after fitting
    # the two predicted-frequency coefficients. The larger of this and
    # the no-signal noise distribution is retained for the bound.
    v=np.floor((t+73.185)/d).astype(int)
    days,index=np.unique(v,return_inverse=True)
    r=y-h@free
    leverage=lev+(h*A.T).sum(1)
    z=np.column_stack([x/a*y/np.sqrt(np.maximum(1.-lev,.1)),r*x/a/np.sqrt(np.maximum(1.-leverage,.1)),
          A.T*(r/np.sqrt(np.maximum(1.-leverage,.1)))[:,None]])
    T=np.column_stack([np.bincount(index,weights=u)for u in z.T])
    s=np.random.default_rng(sd).integers(0,2,(len(days),N),dtype=np.int8)*2-1
    p,q,u,w=T.T@s
    rho=np.hypot(u,w)
    vv=np.quantile(p,.95);ww=np.quantile(q,.95)
    thr=max(vv,ww);freebound=np.linalg.norm(free)+np.quantile(rho,.95)
    expected=lab['expected']
    err=np.linalg.norm(T[:,1])
    return dict(**lab,part=part,days=d,n=len(t),blocks=len(days),draws=N,seed=sd,phase_amp=mean,
        before=np.linalg.norm(T[:,0]),after=err,cond=np.linalg.cond(h.T@h),
        q95=thr,upper=max(0.,mean)+thr,upper_relative=(max(mean,0.)+thr)/expected,
        null=(1.+np.sum(abs(p)>=abs(mean)))/(N+1.),free_amp=np.linalg.norm(free),
        upper_free=freebound,free_relative=freebound/expected,quad=free[1],projection=dot,
        formal=a**(-.5),score=dot*dot/a)
def run(tag,id0,N):
    k,case=jobs()[id0]
    a=pull(k);ref,sites=band(k)
    key=a['star'][:3];src=a['star'][3]
    p=float(a['period']);mag=float(a['amplitude']);phase=float(a['phase']);ratio=mag*np.log(10.)/2.5
    rows=[];checks=[];averages=[]
    t0=reader(key,case,src)
    for site in sites:
        real=reader(key,case,site)
        for r,z in zip(t0,real):
            assert np.all(r.offset==z.offset)and max(abs(z.t-r.t))*86400.<.15
            z.t=r.t.copy()
        g=[process(v,'main',False)for v in real]
        lab=dict(job=id0,index=k,star=a['star'],case=case,training=a['training'],channel=site,period=p,
              phase=phase,mag=mag,flux=ref,ratio=ratio,expected=ref*ratio)
        z,t=trial(g,key,lab,case,site,p,phase,ratio);checks+=t
        for name in sorted({x['response']for x in t}):
            keep=[x for x in t if x['response']==name]
            col=lambda k:np.array([q[k]for q in keep])
            weight0=col('weight0');weight=col('weight')
            original=np.average(col('raw'),weights=weight0)
            after=np.average(col('estimate'),weights=weight)
            h=(after-original)/(ref*ratio)
            averages.append(dict(**lab,response=name,before=original,after=after,ideal=np.average(col('ideal'),weights=weight0),
                 refit=h,small=min(col('refit')),large=max(col('refit')),min_signal=min(col('support')),sectors=len(keep)))
        for part,b in [('all',z)]+[(str(v.s),[v])for v in z]:
            for dt in (.45,2.):
                sd=seed(str([lab,part,dt]))
                rows.append(assess(lab,b,dt,N,sd,part))
    path=U/tag;path.mkdir(exist_ok=True)
    for name,d in [('sectors',rows),('models',averages),('inject',checks)]:
        save(path/f'{name}_{id0}.csv',d)
    print(id0,case,a['star'],len(checks),len(rows),rows[0]['phase_amp'],rows[0]['upper'])
if __name__=='__main__':run(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)),int(sys.argv[2]))
