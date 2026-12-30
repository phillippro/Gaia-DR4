"""Out-of-sample scores of a complete, ambiguous interferometric position map.

The orbit never chooses an interferometric peak. For each predeclared variant
integrate all sky positions within the search box. Use only the held-out
position after training on the other dates. Same-year common errors are in
the predictive distribution. A separate Gaussian visit calibration scale
is a sensitivity test. Conditions on the terrestrial fit, noise multiplier
and amplitude prior, so this is a diagnostic and no detection statistic.

Coordinates are always east, north in mas, arrays are indexed north, east.
"""
from modes import *
import sys
from scipy.ndimage import map_coordinates,gaussian_filter,spline_filter
from scipy.stats import qmc
from scipy.special import ndtri
D=OUT.parents[1]
def opts(k):
    return [(i,.15,4) for i in (0,1,5,6,11,4,23,20)]+[(0,.09375,3),(0,.225,6),(0,.13043,5)]
def at(z,coords):
    return map_coordinates(z,coords[::-1],order=3,mode='nearest',prefilter=False)
def smooth(z):
    # Reflect extension has derivative zero at the cell interface.
    return spline_filter(z,order=3,mode='reflect')
def resample(z,q):
    n=len(z)
    a=(np.arange(n*q)+.5)/q-.5
    b=np.empty((n*q,n*q))
    for i in range(0,len(a),48):
        x,y=np.meshgrid(a,a[i:i+48])
        b[i:i+48]=at(z,np.stack((x,y)))
    return b
def density(ld,dh,scale):
    # Integrate positive fine pixels, optionally bin well below the spatial
    # width of the kernel. Keep edge mass and apply no circular wrap.
    n=len(ld)
    bs=max(1,int(scale/dh/10.))
    while bs>1 and n%bs:bs-=1
    if bs>1:a=ld.reshape(n//bs,bs,n//bs,bs).mean((1,3))
    else:a=ld
    h=dh*bs
    b=gaussian_filter(a,scale/h,mode='constant',cval=0.,truncate=13.)
    return smooth(np.log(np.maximum(b,1.e-195))),h
def data(hd,night):
    tag=night[:5]
    sub='cprior' if tag in ('60127','59454') else 'cmore'
    for i in range(15):
        with np.load(D/'outputs'/sub/('forecast_%02d.npz'%i)) as d:
            yield i,d['p'+tag],d['C'+tag],d['idx']
def integrated(p,L,idx,tile,h,center,area,rng,nodes=16):
    n=len(p)
    # Independently shift a scrambled Sobol design on each orbit. Retain
    # the two halves separately as a numerical diagnostic. Never count
    # a repeated draw from a nested run as a new posterior sample for ESS.
    m=np.log2(nodes)
    assert m==int(m) and m>0.
    sim=qmc.Sobol(2,scramble=True,seed=rng).random_base2(int(m))
    z=ndtri(np.clip((rng.random((n,1,2))+sim[None,:,:])%1.,1.e-14,1-1.e-14))
    pos=p[:,None,:]+np.einsum('nij,nkj->nki',L,z)
    a=((pos-center)/h+(.5*len(tile)-.5)).transpose(2,0,1)
    g=at(tile,a)
    outside=(a.min(0)<-.5)|(a.max(0)>len(tile)-.5)
    g[outside]=-np.inf
    h1,h2=[logsumexp(x)-np.log(x.size) for x in np.split(g,2,axis=1)]
    y=logsumexp(g,axis=1)-np.log(nodes)
    res=logsumexp(y)-np.log(n)
    w=np.exp(y-logsumexp(y))
    wu=np.bincount(idx,weights=w)
    return dict(log_predictive=res,ln_relative_uniform=res+np.log(area),split=abs(h1-h2),
                ess=1./(w@w),unique_ess=1./(wu@wu),max_weight=wu.max(),
                outside=outside.mean(),n=n,nodes=nodes)
def test():
    # Closed-form two-dimensional Gaussian convolution on arbitrary nodes.
    rng=np.random.default_rng(349753)
    out=[]
    for n,q in [(360,4),(600,3),(240,6)]:
        h=54./n
        a=(np.arange(n)+.5)*h-27.
        x,y=np.meshgrid(a,a)
        c=np.array([.7383,-.478])
        C=np.array([[.058**2,.001],[.001,.092**2]])
        def normal(p,C):
            return -.5*np.einsum('...i,ij,...j->...',p,np.linalg.inv(C),p)-np.log(2*np.pi*np.sqrt(np.linalg.det(C)))
        z=smooth(normal(np.stack([x,y],-1)-c,C))
        d=resample(z,q);d=np.exp(d)
        assert abs(d.sum()*(h/q)**2-1)<.00001
        for s in (0.,.1,.3,1.,3.):
            tile,ds=density(d,h/q,s) if s else (z,h)
            T=C+s*s*np.eye(2)
            pts=rng.multivariate_normal(c,T,512)
            t=at(tile,((pts/ds+len(tile)*.5-.5).T))
            rel=np.abs(t-normal(pts-c,T))
            # Include draw-level predictive covariance in an independent check.
            v=.0009*np.eye(2)
            p=np.tile(c+[.14,.04],(32768,1))
            got=integrated(p,np.tile(np.linalg.cholesky(v),(len(p),1,1)),np.arange(len(p)),
                           tile,ds,np.zeros(2),54**2,rng)
            e=abs(got['log_predictive']-normal(p[0]-c,T+v))
            assert np.max(rel)<.015 and e<.006,(n,s,e,rel.max())
            out.append(dict(mesh=n,oversample=q,sigma=s,error_max=rel.max(),integral_error=e,**got))
            print(n,s,e,rel.max(),flush=True)
    save('heldc_test',out)
def build(s,h,choices):
    n=int(np.ceil(2*s.radius/h/12))*12
    h=2*s.radius/n
    a=(np.arange(n)+.5)*h-s.radius
    z=np.empty((len(choices),n*n))
    for lo in range(0,n*n,768):
        it=np.arange(lo,min(lo+768,n*n))
        x=np.c_[a[it%n],a[it//n]]+s.origin
        u,b=totals(s,x)
        # A node may lie exactly at the star. Its response belongs to
        # the leakage subspace, hence N=B=0 and the proper flux integral
        # equals one. Never repair a nonpositive norm off the stellar null.
        null=(x==0.).all(axis=1) if s.factored else np.zeros(len(x),bool)
        assert np.isfinite(u).all() and np.isfinite(b).all()
        assert np.all(b[:,~null]>0.),(x[np.any(b<=0.,axis=0)][:3],b.min())
        if null.any():
            assert (b[:,null]==0.).all() and (u[:,null]==0.).all()
            assert all((logbf(u[:,null],b[:,null],amp,scale)==0.).all() for _,amp,scale in choices)
            print('exact stellar null',x[null],flush=True)
        for j,(_,amp,scale) in enumerate(choices):z[j,it]=logbf(u,b,amp,scale)
    return z.reshape((-1,n,n)),h
def job(hd,i,night=''):
    assert hd in ('206c','c206','j206')
    if not night:night='60127c' if hd=='206c' else '59454c'
    assert night in ('59454c','60127c','60462c','60465c','60491c','60834c')
    variant,spacing,q=opts(hd)[i]
    t=time.time()
    lab,s=model(hd,night,variant)
    info=read(OUT/('solutions_%s_%s.csv'%(night,lab)))[0]
    dof=2*sum(t.n-t.Q.shape[1]//2 for t in s.r)-len(s.labels)-2
    v=max(1.,(s.total-float(info['gain']))/dof)
    choices=[a for a in spec(hd,v) if a[0] in (('main','hot','quoted','wide','narrow') if not i else ('main','hot','quoted'))]
    raw,h=build(s,spacing,choices)
    print(lab,night,v,len(raw[0]),time.time()-t,flush=True)
    tests=[];out=[];checks=np.random.default_rng(217691)
    forecast=list(data(hd,night))
    # Interpolation checks against a direct evaluation at random subpixels.
    xx=checks.uniform(-s.radius+2.,s.radius-2.,size=(192,2))
    xx=np.r_[xx,forecast[0][1][:256]-s.origin]
    assert abs(xx).max()<s.radius
    N,B=totals(s,xx+s.origin)
    for (tag,a,k),ld in zip(choices,raw):
        z=smooth(ld);n=len(z);dh=h/q
        diff=at(z,(xx/h+.5*n-.5).T)-logbf(N,B,a,k)
        d=resample(z,q)
        ln=logsumexp(d)+2.*np.log(dh)
        peak=s.origin+(np.array(np.unravel_index(d.argmax(),d.shape))[::-1]+.5)*dh-s.radius
        edge=int(1./dh)
        missed=-np.expm1(logsumexp(d[edge:-edge,edge:-edge])+2*np.log(dh)-ln)
        d-=ln;np.exp(d,out=d)
        meta=dict(hd=hd,night=night,task=i,variant=lab,prior=tag,amp=a,var=k,grid=h,q=q,radius=s.radius,
                  norm=ln,xpeak=peak[0],ypeak=peak[1],edge1=missed,max_err=max(abs(diff)),p95=np.quantile(abs(diff),.95))
        tests.append(meta)
        print(meta,flush=True)
        for sigma in (0.,.1,.3,1.,3.):
            tile,ds=density(d,dh,sigma) if sigma else (z-ln,h)
            for row,p,C,idx in forecast:
                rep,j=divmod(row,5)
                rng=np.random.default_rng(700814+row)
                r=integrated(p,np.linalg.cholesky(C),idx,tile,ds,s.origin,(s.radius*2.)**2,rng)
                out.append(dict(**meta,rep=rep,model=j,sigma=sigma,**r))
        print(tag,'t',time.time()-t,flush=True)
    save('heldc_'+night+'_%02d'%i,out);save('heldtest_'+night+'_%02d'%i,tests)
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    else:job(sys.argv[1],int(sys.argv[2]),*sys.argv[3:])
