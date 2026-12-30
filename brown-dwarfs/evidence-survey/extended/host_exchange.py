"""Transfer exactly the same apparent orbit, reversing the pericentre.

Also intersect with an optional mass ceiling for both short-period bodies.
The ceiling is a sensitivity choice, not a boundary inferred from the data.
For close pairs the common log interval can change after a transfer, so
retain the ratio of its two conditional densities in the direct bridge.
"""
from analysis import *
import same_amplitude as eq
base=sr.ROOT
def select(case):
    new=case.split('-')[0] in {r['key'] for r in LIST}
    ll.D=ex.D=I if new else ll.P/'input'
    if new and 'hip' in case.split('-'):
        from anchors import Anchored
        assert 'smallA' not in case
        ll.lib=lambda:fn('anchors.so')
        sr.ROOT=base.parent/'anchored'
        return Anchored
    ll.lib=(lambda:fn('pairs14.so')) if new else fn
    sr.ROOT=base if new else base.parent/'duals'
    return Fit if new else ex.Extended
def ratio(m,j,ceiling):
    a,b=m[:,4],m[:,5]
    r=np.cbrt(b/a)
    lo=.001*np.maximum(1.,r)
    hi=.10*np.minimum(1.,r)
    if ceiling:hi=np.minimum(hi,np.minimum(ceiling/a,ceiling*r/b))
    assert np.all((hi>lo)&np.isfinite(hi))
    w=np.ones(len(m))
    for k in (0,1):
        if not j&(1<<k):continue
        q=m[:,50+k]*(r if k else 1.)
        w*=np.log(100.)/np.log(hi/lo)*((q>=lo)&(q<=hi))
        if ceiling:assert np.all(m[w>0,6+k]<=ceiling+1.e-8)
    return w
def load(case,rep):
    source=select(case)
    data={}
    for j in range(4):
        h=source(case,j)
        assert h.Aband==h.period==(10.,300.) and h.u[29]==.1
        with np.load(sr.root(case,j,rep)) as f:
            data[j]=h,{k:f[k] for k in ('seed','U','ll','logz','meta','w','p')}
            assert int(f['seed'])==sr.seed(case,j,rep)
    return data
def inspect(j,d,ceiling):
    h,f=d
    v=ratio(f['meta'],j,ceiling)
    if not ceiling:np.testing.assert_allclose(eq.volume(f['p'],f['meta'],j),v,rtol=1.e-9,atol=1.e-9)
    wt=f['w']*v;rat=wt.sum()
    if rat<=0.:raise ValueError((h.which,j,ceiling,'no support'))
    wt/=rat;old=float(f['logz'])
    row=dict(model=j,ratio=rat,ess=1./(wt@wt),peak=wt.max(),lnZ=old+math.log(rat),base=old)
    for k in (0,1):
        if not j&(1<<k):continue
        for name,arr in [('mass',f['meta'][:,6+k]),('P',f['p'][:,14+7*k]),
                         ('alpha',f['p'][:,17+7*k]*(1. if h.close else f['meta'][:,36]))]:
            for q,z in zip(['05','16','50','84','95'],sr.quantile(arr,wt)):
                row[name+'AB'[k]+q]=z
    return row,(h,f,wt,v)
def transfer(mem,c,r,N,limit):
    seed=sr.seed(c,1,r,160224+int(limit))
    rng=np.random.default_rng(seed)
    rec=dict(seed=seed,N=N)
    ratios=[]
    for j,token in [(1,'A'),(2,'B')]:
        a,d,w,v=mem[j]
        b=mem[3-j][0]
        idx=rng.choice(len(w),N,p=w)
        q=d['U'][idx]
        y,jac=eq.maprows(a,b,q);inv,back=eq.maprows(b,a,y)
        np.testing.assert_allclose(q,inv,rtol=0.,atol=2.e-13)
        assert abs(jac+back)<1.e-12 and np.all((y>=0.)&(y<=1.))
        L=np.empty(N);M=np.empty((N,len(b.o)));err=0.;rv=0.;test=0.
        slot=14 if j==1 else 21
        for i,t in enumerate(y):
            L[i]=b(t);M[i]=b.o
            if i>=96:continue
            ell,p,z=a.get(q[i])
            assert abs(ell-d['ll'][idx[i]])<2.e-5
            vec=check.matrix(p[slot:slot+7])+check.matrix(b.u[35-slot:42-slot])
            err=max(err,np.max(abs(vec)))
            assert err<1.e-8 and abs(p[slot]-b.u[35-slot])<1.e-10
            if L[i]<-1.e70:continue
            test=max(test,abs(b.direct(b.u)[0]-L[i]))
            if not b.close:
                # Every image contribution before the absolute fit is
                # unchanged. The parallax and other fitted parameters
                # may acquire different conditional means.
                X=check.design(a,p);Y=check.design(b,b.u)
                if a.ni:
                    sl=slice(a.ng,a.ng+a.ni)
                    test=max(test,np.max(abs(X[0][sl]-Y[0][sl])),np.max(abs(X[1][sl]-Y[1][sl])))
        good=L>-1.e70
        dd=np.full(N,-1.e90)
        corr=ratio(M[good],3-j,limit)
        ok=np.nonzero(good)[0][corr>0.]
        dd[ok]=L[ok]-d['ll'][idx[ok]]+jac+np.log(corr[corr>0.]/v[idx[ok]])
        assert test<1.e-7
        z=M[ok,9]-d['meta'][idx[ok],9]
        rec['clone_error_'+token]=err;rec['check_'+token]=test;rec['common_'+token]=len(ok)/N
        if len(z):
            rec['rv_'+token]=np.median(z)
            rec['sky_'+token]=np.median(L[ok]-d['ll'][idx[ok]]+jac-z)
        ratios.append(dd if j==1 else -dd)
    v,u=ratios
    lnBF,eta=sr.bar(v,u)
    a=sr.bar(v[:N//2],u[:N//2])[0];b=sr.bar(v[N//2:],u[N//2:])[0]
    rec.update(ln_BA=lnBF,overlap=eta,half=abs(a-b))
    return rec
def run(case,n,limits,tag):
    out=HERE/'exchange'
    out.mkdir(exist_ok=True)
    select(case);paths=[];models=[]
    for r in range(12):
        if not sr.root(case,3,r).exists():break
        data=load(case,r)
        for limit in limits:
            rec=dict(key=case.split('-')[0],case=case,rep=r,cap=limit)
            mem={}
            for j in range(4):
                row,mem[j]=inspect(j,data[j],limit)
                models.append(dict(**rec,**row))
            z=transfer(mem,case,r,n,limit)
            paths.append(dict(**rec,**z));print(case,r,limit,z['ln_BA'],z['overlap'],flush=True)
    assert len(paths)>=2*len(limits)
    write(out/('path_'+tag+'_'+case+'.csv'),paths)
    write(out/('model_'+tag+'_'+case+'.csv'),models)
if __name__=='__main__':
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    run(sys.argv[1].split(',')[i],int(sys.argv[2]),[int(v) for v in sys.argv[3].split(',')],sys.argv[4])
