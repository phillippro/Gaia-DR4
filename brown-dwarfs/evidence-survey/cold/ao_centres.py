"""Paired detector coordinates of USco 1610-1913. No external position in fit."""
from ao_fit import *
from scipy.ndimage import shift
def locate(z):
    u,v=coord(len(z));good=np.isfinite(z)
    m=np.nanmedian(z);w=np.where(good,z-m,0.)
    q=gaussian_filter(median_filter(w,3),1.2)
    q-=gaussian_filter(q,8.)
    best=np.unravel_index(np.argmax(np.where(np.hypot(u,v)<22.,q,-np.inf)),q.shape)
    return int(u[best]),int(v[best]),q[best]/max(mad(q[good]),.01)
def cutout(z,x,y):
    # Recentering by an integer always keeps original pixel values.
    return shift(z,(-y,-x),order=0,cval=np.nan)
def measure(z,model,xc=None):
    dx,dy,snr=locate(z)
    if xc is not None:dx,dy=xc
    a=cutout(z,dx,dy)
    try:
        s=prep(a)
    except (AssertionError,ValueError):return None
    U,V,D,hot,peak,noise=s
    if model.startswith('peak'):
        r0=5.5 if model=='peak5'else 8.
        mask=(U*U+V*V<r0*r0)&~hot
        y=D[mask];x=U[mask];t=V[mask]
        w=max(1.e-3,noise)
        def fn(z):
            u,v,h,fwhm,k,q,s,b1,b2=z
            return (h*moffat(x-u,t-v,fwhm,k,q,3.5)+s+b1*x+b2*t-y)/w
        fit=least_squares(fn,[0.,0.,1.,4.,0.,0.,0.,0.,0.],bounds=([-4.,-4.,.01,1.,-.8,-.8,-1.,-.3,-.3],
            [4.,4.,5.,15.,.8,.8,2.,.3,.3]),loss='soft_l1',f_scale=max(1.5,.03/w),ftol=1.e-8,x_scale='jac',max_nfev=75)
        a0,a1,a2,a3,t1,t2,b0,b1,b2=fit.x
        p=np.array([a0,a1,a2,a3,0.,0.,t1,t2,b0,b1,b2])
        c=fit.cost;ok=fit.success
    else:p,c,ok=solve(s,model)
    # Background-subtracted aperture and PSF-scale diagnostics, in
    # the original units per coadd and without a fitted stellar halo.
    b=U-p[0];g=V-p[1];r=np.hypot(b,g)
    v=D-p[8]-p[9]*U-p[10]*V
    inside=(r<5.)
    sky=np.nanmedian(D[(r>18.)&(r<24.)])
    f=(D[inside]-sky).sum()*peak
    g0=(D[(r<7.)]-sky).sum()*peak
    sat=np.nanmax(a[35:46,35:46])
    return dict(x=p[0]+dx,y=p[1]+dy,sky=sky,flux=f,fseven=g0,xmax=dx,ymax=dy,
             cost=c,ok=int(ok),snr=snr,peak=peak,hmax=sat,sd=noise*peak,w=p[3],h=p[4],q=p[5],defect=int(hot[inside].sum()))
def one(k,extra=False):
    hdr=rd(S0/f'{k}_AB.csv')
    with np.load(S0/f'{k}_AB.npz')as f:
        x=f['data'].astype(float);r=f['reference'].astype(float)
    assert x.shape==r.shape
    Q.mkdir(exist_ok=True)
    res=[]
    for i,(h,z,bg)in enumerate(zip(hdr,x,r)):
        for model in (['peak5','peak8'] if extra else ['analytic','original','short','broad']):
            W=z if model=='original'else z-bg
            a=measure(W[0],model,(0,0))
            b=measure(W[1],model)
            q=dict(i=h['i'],model=model,valid=int(a is not None and b is not None),snra=0.,snrb=0.,
                   xa=0.,ya=0.,xb=0.,yb=0.,dmag='',dmag7='')
            if q['valid']:
                q.update({v+'a':u for v,u in a.items()})
                q.update({v+'b':u for v,u in b.items()})
                if min(a['flux'],b['flux'])>0.:q['dmag']=-2.5*np.log10(b['flux']/a['flux'])
                if min(a['fseven'],b['fseven'])>0.:q['dmag7']=-2.5*np.log10(b['fseven']/a['fseven'])
            if model=='analytic':print(k,h['i'],q['valid'],q['snrb'],q['dmag'],q['xb'],q['yb'],flush=True)
            res.append(q)
    names=list(dict.fromkeys(z for r in res for z in r))
    prefix='precise'if extra else 'centres'
    save(Q/f'{prefix}_{k}.csv',res,names)
if __name__=='__main__':one(sys.argv[1],len(sys.argv)>2)
