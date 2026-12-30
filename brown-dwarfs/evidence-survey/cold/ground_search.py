"""ZTF timing checks at the preselected Gaia and TESS periods.

Each filter is an alternative wavelength series with its own amplitude.
Project field and object baselines and observational trends. Preserve
same-night and multi-night clusters in the maximum-score calibration.
"""
from ffi_harmonic import *
from ffi_archive_period import testlist
from collections import Counter
FIELD=('field','matched','slope','central','refmag')
def sample(tag,mode):
    with np.load(B/'ground.npz')as d:
        a={name[5:]:d[name]for name in d.files if name.startswith(tag+'_')}
    if not a:return []
    if mode in ('moon','difference','both','template')+FIELD:
        with np.load(B/'lunar.npz')as f:
            a['utc'],a['phase'],a['light'],a['near']=f[tag].T
    if mode in FIELD:
        with np.load(B/'references.npz')as d:z=d[tag]
        assert len(z)==len(a['m'])
        sel=z[:,0]>=2
        a={k:v[sel]for k,v in a.items()}
        ng,zero,error,med,clock,eff=z[sel].T
        assert max(clock)<.90 and min(ng)>=2
        a['field']=zero
        if mode in ('field','central'):
            a['m']-=zero if mode=='field'else med
            a['e']=np.hypot(a['e'],error)
        elif mode=='refmag':
            a['m']=zero;a['e']=error
    if mode in ('difference','both'):
        assert tag[-1]!='C'
        with np.load(B/'ground.npz')as d:
            ref=tag[:3]+'C_'
            b={name[len(ref):]:d[name]for name in d.files if name.startswith(ref)}
        _,i,j=np.intersect1d(a['expid'],b['expid'],return_indices=True)
        ix=i.argsort()
        i=i[ix];j=j[ix]
        assert np.all(a['band'][i]==b['band'][j]) and max(abs(a['t'][i]-b['t'][j]))*86400.<.25
        a={k:v[i]for k,v in a.items()}
        a['m']-=b['m'][j];a['e']=np.hypot(a['e'],b['e'][j])
        _,a['oid']=np.unique(np.c_[a['oid'],b['oid'][j]],axis=0,return_inverse=True)
        a['oid']=a['oid'].ravel()
    out=[]
    for band in ('zg','zr','zi'):
        ok=a['band']==band
        # Distinct detector quadrants are allowed independent means.
        count=Counter(a['oid'][ok])
        ok&=np.array([count[x]>=15 for x in a['oid']])
        if sum(ok)<50:continue
        v=lambda k:a[k][ok]
        t=v('t');e=v('e')
        X=[1.*(v('oid')==b)for b in sorted(set(v('oid')))]
        x=(t-np.mean(t))/np.ptp(t)*2.
        y=-v('m')
        if mode!='zero':
            X+=[x,x*x]
            for j in ('airmass','magzp','clrcoeff'):
                z=v(j);c=mad(z)
                X.append(np.clip(z-np.median(z),-5.*c,5.*c))
        if mode=='slope':X.append(v('field'))
        if mode in ('moon','both')+FIELD:
            phase=v('phase')
            level=v('light');u0=v('near')
            # Project two lunar harmonics, scattered-light proxies and
            # solar and sidereal hour angles. No fitted target periods.
            X.extend([func(k*phase)for k in (1.,2.)for func in (np.cos,np.sin)])
            X.extend([level*u0,level*u0*u0,level*(v('airmass')-1.)])
            X.extend([func(TWO*x*v('utc'))for x in (1.,1.00273790935)for func in (np.cos,np.sin)])
        if mode=='quality':
            for j in ('magzprms','limitmag','chi','sharp'):
                z=v(j);c=mad(z)
                X.append(np.clip(z-np.median(z),-5.*c,5.*c))
        F=np.column_stack(X)
        assert np.isfinite(F).all()
        Q,R,_=qr(F/np.maximum(1.e-8,np.linalg.norm(F,axis=0)),pivoting=True,mode='economic')
        Q=Q[:,abs(R.diagonal())>1.e-6]
        mat,raw,s=robust(Q,y,e)
        # Include an empirical scatter floor independently by band.
        floor=np.sqrt(max(.005**2,s**2-np.median(e)**2))
        w=1./np.clip(np.hypot(e,floor),.65*s,3.6*s)**2
        u=np.clip(raw,-5.*s,5.*s)
        dt=v('exposure')/86400.
        h=SimpleNamespace(key=tag[:3],site=tag[3],s=band,t=t,dt=dt,X=Q,w=w,y=u,raw=y,raw_err=e,oid=v('oid'),obs=F,
            info=dict(key=tag[:3],site=tag[3],band=band,mode=mode,n=len(t),oids=len(X),rank=Q.shape[1],
             groups=len(set(v('oid'))),years=np.ptp(t)/365.25,first=t.min(),last=t.max(),
             median=np.median(-y),scatter=s,reported=np.median(e),floor=floor,clipped=sum(abs(raw)>5*s)))
        out.append(h)
    return out
def stack(k,g,mode):
    # The joint test has common phase and common magnitude amplitude.
    # Its single-filter tests and free-amplitude sum are also reported.
    cat=lambda j:np.concatenate([getattr(a,j)for a in g])
    t=cat('t');w=cat('w');norm=w.mean()
    lab=dict(key=k[:3],case='ZTF',site=k[3],method=mode,selection='all'if len(g)>1 else g[0].s,fast=0)
    return SimpleNamespace(lab=lab,t=t,dt=cat('dt'),w=w/norm,sd=norm**(-.5),y=cat('y'),blocks=g,
            gid=np.repeat(np.arange(len(g)),[len(a.t)for a in g]),freq=1./np.ptp(t))
class Ground(Period):
    def __init__(self,h):
        # Allow band groups that overlap in time while preserving their
        # different baselines. The FFT grid is keyed to the real epoch.
        super().__init__(h,fmin=.05,fmax=8.,res=7)
    def nulls(self,scheme,n):
        # Signs are shared across filters for observations in the same
        # time block. Restore the original group order after sorting.
        idx=self.t.argsort()
        sd=seed(str([self.lab,'ground',scheme]))
        v=block_sign(self.t[idx],n,np.random.default_rng(sd),scheme)[np.argsort(idx)]
        out=[];P={}
        for k,p in TESTS.items():
            x=1./p
            ii=np.flatnonzero(abs(self.f-x)<=1.5/np.ptp(self.t))
            Z=self.explicit(x,1)[3]
            P[k]=(ii,Z,np.linalg.inv(Z.T@Z),self.explicit(x,1)[0])
        for i,y in enumerate(v.T):
            r=self.project(y*self.r)
            a,_,_=self.evaluate(r);ix=np.argmax(a)
            d=dict(**self.lab,scheme=scheme,seed=sd,draw=i,obs=self.norm,power=a[ix],period=1./self.f[ix])
            for k,(j,Z,G,p0) in P.items():
                b=Z.T@r
                d[k]=b@G@b;d[k+'_obs']=p0;d[k+'_win']=max(a[j]);d[k+'_local']=max(self.pow[j])
            out.append(d)
        return out
def controls():
    testlist()
    TESTS.update(short33=.26681877991595415,c33=4.754542984253567,a33h=1.0315872532382042,
      a23s=4.695557811999959,a23q=.32562802939196445,a30=5.849808303547134,b30=6.76815,c30=6.76331)
    # Gaia RVS uses TCB days, observer times here use the TDB rate.
    for k in ('rv1','rv2','rv3','rv4','gaia23'):TESTS[k]*=1.-1.550519768e-8
def main():
    tag,stars,modes,n=sys.argv[1:5];num=int(n)
    k,mode=list(product(stars.split(','),modes.split(',')))[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    controls()
    if mode in ('moon','difference','both','template')+FIELD:
        TESTS.update(monthAlias=1.0350508303051875,ztf33B=.545861608711826,
                     ztf33A=1.03027755,ztf30A=.34653693616030057,ztf23B=.1716216)
    start=time.perf_counter()
    blocks=sample(k,mode)
    assert len(blocks)>=1,k
    out=U/tag;out.mkdir(exist_ok=True)
    best=[];sec=[];cal=[]
    for j,g in enumerate([blocks]+([[a]for a in blocks]if len(blocks)>1 else [])):
        h=stack(k,g,mode);p=Ground(h)
        a,b=p.report();best+=a;sec+=b
        print(k,mode,len(h.t),h.lab['selection'],a[0]['period'],a[0]['power'],a[0]['amplitude'],flush=True)
        if not j and num:
            for scheme in ('1.0','7.0'):
                for r in p.nulls(scheme,num):
                    cal.append(r)
    save(out/f'power_{k}_{mode}.csv',best)
    save(out/f'coherence_{k}_{mode}.csv',sec)
    save(out/f'filters_{k}_{mode}.csv',[a.info for a in blocks])
    if cal:
        # Keep summed exceedances plus maxima and individual seeds.
        summary=[]
        for s in ('1.0','7.0'):
            z=[a for a in cal if a['scheme']==s]
            tests=[('global','power','obs')]
            for name in TESTS:tests.extend([(name,name,name+'_obs'),(name+'_local',name+'_win',name+'_local')])
            for lab,x,y in tests:
                a=np.array([u[x]for u in z]);obs=z[0][y]
                summary.append(dict(key=k[:3],site=k[3],mode=mode,scheme=s,trial=lab,seed=z[0]['seed'],n=num,power=obs,
                   med=np.median(a),q95=np.percentile(a,95.),q99=np.percentile(a,99.),ge=sum(a>=obs),p=(1+sum(a>=obs))/(num+1)))
        save(out/f'cal_{k}_{mode}.csv',summary)
    print('elapsed',time.perf_counter()-start,flush=True)
if __name__=='__main__':main()
