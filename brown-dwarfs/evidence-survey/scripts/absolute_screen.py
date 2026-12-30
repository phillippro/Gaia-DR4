"""Host-independent B positions from independent absolute A and relative B−A.
Power of an excess-motion test, averaged over the existing orbit solutions.
No true frequency, satellite or planet trajectory is supplied to the statistic.
"""
import os,sys
os.environ['BD_LINKS']='more'
from draws import *
from scipy.linalg import null_space
from scipy.stats import chi2,ncx2
from scipy.optimize import brentq
from functools import lru_cache
from itertools import product
from types import SimpleNamespace
import math
DEST=D/'tables'/'sum'
CAL=list(csv.DictReader(open(D/'inputs'/'sum_dates.csv')))
KEYS=list(dict.fromkeys(q['hd'] for q in CAL))
# sigmaA, sigmaR in microarcseconds for the complete absolute estimate
# (including any averaging) and a two-coordinate relative position.
PREC=((10,10),(20,20),(30,30),(50,50),(100,30),(100,100))
MASS=(.1,.2,.4,.7,1.,1.5,2.,3.,5.)
PER=(30.,100.,171.4,277.59,365.25,500.,800.)
def store0(k,rows):
    DEST.mkdir(exist_ok=True,parents=True)
    p=DEST/(k+'.csv')
    with p.with_suffix('.tmp').open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    p.with_suffix('.tmp').replace(p)
def files(k,a):
    j=(1 if not a else 4) if k=='4113' else a
    folder=('main','slice') if k in IDS else ({
        '4113':('planet4113',),'13724':('mapfit_all_main',),
        '33632':('added',),'19467':('added',),'174429':('added',)}.get(k,('shortarc',)))
    runs=list(list_results(k,j,folder))
    assert len(runs)==(2 if k in IDS else 3),(k,a,folder,len(runs))
    return runs
def read_draws(k,n):
    m=Model(k)
    data={};meta=[]
    for a in range(2):
        for rep,(path,info) in enumerate(files(k,a)):
            seed=70000257+int(k)*3+rep*3917+a*29919
            rng=np.random.default_rng(seed)
            with np.load(path,allow_pickle=False) as f:
                lw=f['lw']
                w=probability(lw)
                ix=resamp(w,n,rng)
                x=f['x'][ix];v=f['meta'][ix]
            h=info['host']
            assert h=='A'*(a+int(k=='4113')),(k,a,h)
            assert np.allclose(x[:,m.nw-4 if m.known else m.nw-3],v[:,4])
            assert np.allclose(x[:,m.nw-1],v[:,7])
            # Independent Cartesian propagation vs C++ engine at old data.
            # Compare every retained B image, stellar velocity and Gaia scan.
            check(m,x[:4],h)
            data[rep,a]=dict(m=m,x=x,h=h,v=v)
            meta.append(dict(hd=k,rep=rep,planet=a,source=str(path.relative_to(D)),h=h,
                       seed=seed,n=n,orbit_ess=ess(w),sampled=len(set(ix)),mass=np.median(v[:,5]),
                       plx=np.median(v[:,7]),axis=np.median(v[:,0]),ecc=np.median(v[:,1])))
    return data,meta
def projection(rows,kind,season=False):
    t=np.array([float(q['bmjd']) for q in rows])
    dt=(t-t.mean())/YR
    basis=[dt**0,dt,dt**2]
    if season:
        block=np.array([int(q['season']) for q in rows])
        basis.extend([block==i for i in sorted(set(block))[1:]])
    lag=0 if kind=='sync' else float(kind[-1])
    offsets=[lag,-lag] if kind.startswith('pair') else [lag]
    factors={0.:'zero',1.:'plus1',-1.:'minus1',7.:'plus7',-7.:'minus7'}
    P=np.mean([np.array([[float(q[factors[s]+'_'+j]) for j in 'en']for q in rows])for s in offsets],axis=0)
    X=np.column_stack([np.kron(np.array(basis).T,np.eye(2)),P.ravel()])
    R=null_space(X.T).T
    assert len(R)==2*len(t)-X.shape[1] and np.max(abs(R@X))<1.e-9
    np.testing.assert_allclose(R@R.T,np.eye(len(R)),atol=1.e-10)
    return R,t,offsets
def norm(d):return np.sqrt(np.einsum('ij,ij->i',d,d))
def ref_positions(g,t,offsets,R):
    m,x,h,v=(g[q] for q in ['m','x','h','v'])
    T=len(t);n=len(x)
    time=t if offsets==[0.] else np.concatenate([t]+[t+d for d in offsets])
    rel,star,B=predict(m,x,h,time)
    measured=star[:,:T] if len(time)==T else star[:,T:].reshape(n,len(offsets),T,3).mean(1)
    reconstructed=rel[:,:T]+measured
    mismatch=(np.max(abs(rel+star-B)))
    assert mismatch<1.e-6
    if len(time)==T:np.testing.assert_allclose(reconstructed,B,rtol=1.e-10,atol=1.e-7)
    projected=lambda r:1000.*r[:,:,:2].reshape(n,-1)@R.T
    return projected(reconstructed),projected(measured-star[:,:T]),mismatch
def cells(t,offsets,R,g,rng,periods):
    m,x,h,v=(g[q] for q in ['m','x','h','v'])
    n=len(v);T=len(t)
    ma,mb,mc,px=v[:,4:8].T
    hill=.4*v[:,0]*(1.-v[:,1])*np.cbrt((mb/MJ)/(3.*(ma+mc/MJ)))
    factor=(ma*MJ/mb)**(2./3.)
    time=t if offsets==[0.] else np.concatenate([t]+[t+d for d in offsets])
    for p in periods:
        o=np.column_stack([np.ones(n)*np.log(p),-np.log(mb),rng.uniform(0.,.8,n),
                        rng.uniform(-1.,1.,n),rng.uniform(0.,2*np.pi,(n,3))])
        d=additional(time-m.ref,o,mb/MJ,px,False)[:,:,:2]
        # Reverse the stellar wobble sign. The relative motion then equals
        # d in either placement. Use the equivalent mass, with no clipping.
        c=o.copy();c[:,1]=np.log(factor)
        other=additional(time-m.ref,c,ma,px,True)[:,:,:2]
        err=np.max(abs(d-other))
        assert err<1.e-7
        delta0=d[:,:T]
        dd=delta0-(other[:,:T] if len(t)==len(time) else other[:,T:].reshape(n,len(offsets),T,2).mean(1))
        if len(t)==len(time):assert np.max(abs(dd))<1.e-8
        keep=hill>=np.cbrt(mb/MJ*(p/YR)**2)*(1.+o[:,2])
        sig=1000.*delta0.reshape(n,-1)@R.T
        copy=1000.*dd.reshape(n,-1)@R.T
        u=(mb/MJ*(p/YR)**2)**(1./3.)*px*1000./mb
        yield p,sig,copy,keep,factor,mb,u,err
def survival(cut,x,df):
    # Compute conditional Gaussian tails in the transition interval and
    # bound the far tails by projecting the multivariate normal on its mean.
    b=np.sqrt(cut)
    low=x<b-16.;high=x>b+14.
    out=np.zeros(len(x));out[high]=1.
    i=~(low|high)
    out[i]=ncx2.sf(cut,df,x[i]*x[i])
    assert np.isfinite(out).all() and np.max(out)<=1.+1.e-12
    return out
def calibrate(mu,df):
    # Average over the predicted nuisance displacement as well as independent
    # isotropic measurement errors. Retain the worse of the two stellar nulls.
    lower=chi2.isf(.01,df)
    def upper(x):
        if np.max(x)<1.e-5:return lower
        def loss(c):return survival(c,x,df).mean()-.01
        if loss(lower)<=1.e-10:return lower
        return brentq(loss,lower,(max(x)+17.)**2,xtol=1.e-8)
    h=np.array([upper(q) for q in mu])
    a=max(h)
    assert max(survival(a,x,df).mean() for x in mu)<.0100001
    # A fine S/N grid avoids repeated noncentral-chi evaluations. Check
    # error independently at off-grid points for each new critical value.
    root=np.sqrt(a)
    x=np.linspace(max(0.,root-16.),root+14.,18001)
    y=survival(a,x,df)
    z=np.linspace(x[0]+.0001,x[-1]-.0001,297)
    err=np.max(abs(survival(a,z,df)-np.interp(z,x,y)))
    assert err<1.e-6,(err,df,a)
    return a,h,x,y,err
def trial(index,pilot):
    k=KEYS[index]
    raw=[r for r in CAL if r['hd']==k]
    n=384 if pilot else 8192
    data,meta=read_draws(k,n)
    print(k,len(data),len(meta),flush=True)
    checks=[];results=[];screens=[]
    configs=[(p,'sync',False) for p in dict.fromkeys(z['program']for z in raw)]
    configs+=[('three',q,False) for q in ('late1','late7','pair7')]+[('three','sync',True)]
    if pilot:configs=[configs[0],configs[-2]]
    for cfg,(p,kind,season) in enumerate(configs):
        rows=[r for r in raw if r['program']==p]
        R,t,d=projection(rows,kind,season);df=len(R)
        states={key:ref_positions(g,t,d,R)for key,g in data.items()}
        reps=sorted(set(a[0] for a in states))
        label=dict(hd=k,plan=p,timing=kind,season=int(season),date_count=len(rows),df=df)
        # Same underlying resampling and synthetic satellite across designs.
        for rep in reps:
            train=np.array([np.concatenate([states[j,a][0] for j in reps if j!=rep])for a in [0,1]])
            center=np.mean(train,axis=(0,1))
            unc=np.array([norm(u-center) for u in train])
            tests={}
            for ae,re in ([(30,30)] if pilot else PREC):
                s=math.hypot(ae,re)
                cut,limits,x,y,err=calibrate(unc/s,df)
                tests[ae,re]=cut,limits,x,y
                for a in (0,1):
                    val,leak,exact=states[rep,a]
                    w=norm(val-center);raw0=norm(val)
                    naive=chi2.isf(.01,df)
                    checks.append(dict(**label,rep=rep,star=a,sA=ae,sR=re,joint_sigma=s,
                        cut=cut,base_cut=naive,limit0=limits[0],limit1=limits[1],projection=exact,
                        interpolation=err,raw_fp=survival(naive,raw0/s,df).mean(),
                        centered_fp=survival(naive,w/s,df).mean(),trained_fp=survival(cut,w/s,df).mean(),
                        unremoved=np.median(raw0),left50=np.median(w),left99=np.quantile(w,.99),
                        remaining99=np.quantile(norm(leak),.99)))
            for a in (0,1):
                key=rep,a;g=data[key];residual=states[key][0]-center
                rng=np.random.default_rng(740913+101*index+7*rep+a)
                for per,sig,copy,mask,factor,mb,alpha,err in cells(t,d,R,g,rng,[171.4] if pilot else PER):
                    for mass in ([.4,1.] if pilot else MASS):
                        good=mask&(mass<=mb/11.)
                        both=good&(mass*factor<=13.)
                        pr=norm(residual+mass*sig)
                        pc=norm(residual+mass*copy)
                        q=dict(**label,rep=rep,star=a,period=per,mass=mass,n=n,hill=int(mask.sum()),
                               accepted=int(good.sum()),shared=int(both.sum()),alpha=np.median(alpha)*mass,
                               twin=np.median(factor)*mass,check=err)
                        for (ae,re),(cut,lim,x,y) in tests.items():
                            s=math.hypot(ae,re)
                            b=np.interp(pr/s,x,y);c=np.interp(pc/s,x,y)
                            if d==[0.]:
                                np.testing.assert_allclose(pc,norm(residual),atol=1.e-5)
                            def avg(z,ok):return float(z[ok].mean()) if ok.any() else ''
                            results.append(dict(**q,sA=ae,sR=re,all_B=b.mean(),
                                valid_B=avg(b,good),same_B=avg(b,both),same_A=avg(c,both)))
        print(k,cfg,p,kind,len(results),flush=True)
    tag=('initial' if pilot else 'tested')+'_'+k
    store0(tag+'_draws',meta);store0(tag+'_nulls',checks);store0(tag+'_rates',results)
if __name__=='__main__':
    trial(int(os.environ['SLURM_ARRAY_TASK_ID']),sys.argv[1]=='check')
