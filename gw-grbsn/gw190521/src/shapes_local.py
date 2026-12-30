"""Smooth source and lens families. Response kernels shared with the project's earlier J1249 analysis."""
from phot import *
from scipy.ndimage import map_coordinates
from scipy.special import erfcx
from scipy.interpolate import CubicHermiteSpline
from scipy.stats import qmc
from binaries import mag,alpha
MAX_MEAN=2*np.sqrt(2/np.pi)
RAM=(1+Z)*1.3271244e11/86400.
def cdf(x):
    x=np.maximum(x,0.)
    return np.maximum(0,erf(x/np.sqrt(2))-np.sqrt(2/np.pi)*x*np.exp(-.5*x*x))

def convolved(y,b):
    """Convolution of a Maxwell PDF with exp(-t/t_e), y=t/s, b=s/t_e."""
    y=np.maximum(y,0.)
    b=np.broadcast_to(b,y.shape)
    d=(b-y)/np.sqrt(2)
    # Stable integral of exp[-u^2/2-b(y-u)] from 0 to y.
    v=np.exp(-b*y)
    q=np.exp(-.5*y*y)
    integral=q*erfcx(np.maximum(d,0))
    m=d<0
    integral[m]=np.exp((.5*b[m]-y[m])*b[m])*(1-erf(d[m]))
    j=np.sqrt(np.pi/2)*(integral-v*erfcx(b/np.sqrt(2)))
    out=np.sqrt(2/np.pi)*((1+b*b)*j+b*v-(b+y)*q)
    return np.maximum(out,0.)

@lru_cache(maxsize=1)
def peaks():
    # Dimensionless, smooth peak locations for finite-duration heating.
    lg=np.linspace(-6.,5.,1601)
    z=np.exp(lg)
    lo=z.copy();hi=z+4
    for _ in range(48):
        mid=(lo+hi)*.5
        higher=2*np.log(mid/np.maximum(mid-z,1e-90))>mid*z-.5*z*z
        lo=np.where(higher,mid,lo);hi=np.where(higher,hi,mid)
    xb=(lo+hi)/2
    ab=cdf(xb)-cdf(xb-z)
    b=z
    lo=np.full_like(z,1.414);hi=np.full_like(z,12.)
    for _ in range(45):
        mid=(lo+hi)/2
        rise=np.sqrt(2/np.pi)*mid**2*np.exp(-.5*mid**2)>b*convolved(mid,b)
        lo=np.where(rise,mid,lo);hi=np.where(rise,hi,mid)
    xe=(lo+hi)/2
    ae=convolved(xe,b)
    return lg,xb,ab,xe,ae

def shock_kernel(time,delay,diff,width,engine):
    s=diff/MAX_MEAN
    y=(time[None,:]-delay[:,None])/s[:,None]
    active=y>0
    if engine=='impulse':
        r=np.maximum(y,0.)**2/2
        return r*np.exp(1-r),delay+np.sqrt(2)*s,s*np.sqrt(2*np.pi)*np.e/4
    lg,xb,ab,xe,ae=peaks()
    if engine=='constant':
        z=width/s
        xp=np.interp(np.log(z),lg,xb)
        norm=np.exp(np.interp(np.log(z),lg,np.log(ab)))
        val=cdf(y)-cdf(y-z[:,None])
    elif engine=='exponential':
        z=s/width
        xp=np.interp(np.log(z),lg,xe)
        norm=np.exp(np.interp(np.log(z),lg,np.log(ae)))
        val=convolved(y,z[:,None])
    else:raise ValueError(engine)
    return np.where(active,np.maximum(0,val)/norm[:,None],0.),delay+s*xp,width/norm

def pspl(u):
    u=np.asarray(u,float)
    s=u*np.sqrt(u*u+4.)
    return 4/(s*(u*u+2+s))


@lru_cache(maxsize=1)
def table():
    data=np.load(DATA/'uniform_disk.npz',allow_pickle=False)
    return data['lr'],data['v'],data['grid']

def fspl(u,rho):
    lr,v,grid=table()
    u,rho=np.broadcast_arrays(u,rho)
    ir=(np.log(rho)-lr[0])/(lr[1]-lr[0])
    if ir.min()<0 or ir.max()>len(lr)-1:raise ValueError('rho outside grid')
    iv=(np.log(np.maximum(u/rho,1e-12))-v[0])/(v[1]-v[0])
    a=map_coordinates(grid,np.array([ir.ravel(),iv.ravel()]),order=1,mode='nearest',prefilter=False)
    out=np.exp(a.reshape(u.shape))
    distant=iv>=len(v)-1
    if distant.any():out[distant]=pspl(u[distant])
    return out
@lru_cache(maxsize=1)
def thin_table():
    z=np.load(DATA/'thin_disk.npz')
    return z['logh'],z['logx'],z['logamp']
def thin(u,rho):
    rh,x,A=thin_table()
    u,h=np.broadcast_arrays(u,rho)
    ir=(np.log(h)-rh[0])/(rh[1]-rh[0])
    ix=(np.log(np.maximum(u/h,1.e-20))-x[0])/(x[1]-x[0])
    if ir.min()<0 or ir.max()>len(rh)-1:raise ValueError('outside thin-disk grid')
    a=map_coordinates(A,np.stack([ir.ravel(),ix.ravel()]),order=1,mode='nearest',prefilter=False)
    z=np.exp(a.reshape(u.shape))
    far=ix>=len(x)-1
    if far.any():z[far]=pspl(u[far])
    return z
def log_pdf(x,m,V):
    w=x-m
    C=np.linalg.cholesky(V)
    v=w@np.linalg.inv(C.T)
    return -.5*(v*v).sum(axis=1)-np.log(np.diag(C)).sum()

def proposal_draw(prop,power,seed):
    # The first Sobol coordinate selects the component of the mixture.
    # Remaining coordinates are transformed to an unconstrained Gaussian.
    wt,mu,cov=prop
    d=mu.shape[-1]
    raw=qmc.Sobol(d+1,scramble=True,seed=int(seed)).random_base2(power)
    j=np.searchsorted(np.cumsum(wt),raw[:,0])
    z=ndtri(np.clip(raw[:,1:],1.e-14,1-1.e-14))
    x=np.zeros_like(z)
    for i,(m,v) in enumerate(zip(mu,cov)):
        h=j==i
        if h.any():x[h]=m+z[h]@np.linalg.cholesky(v).T
    logmix=logsumexp(np.stack([np.log(w)+log_pdf(x,m,v) for w,m,v in zip(wt,mu,cov)]),axis=0)
    lp=-.5*np.sum(x*x,axis=1)
    return x,lp-logmix
@lru_cache(1)
def orbit():
    a=np.load(DATA/'motion.npz')
    return CubicHermiteSpline(a['t'],a['pos'],a['v'],axis=0),a['tg'],a['pg']
def projected(nd,t0,pi,angle):
    t=nd.t
    e,tg,pg=orbit()
    p=e(t)
    for j in range(nd.ev.m,len(t)):
        i=np.argmin(abs(tg-t[j]))
        assert abs(tg[i]-t[j])<.001
        p[j]=pg[i]
    ref=e(t0); vel=e(t0,1); delta=t[None,:]-t0[:,None]
    dn=p[:,0]-ref[:,0,None]-vel[:,0,None]*delta
    de=p[:,1]-ref[:,1,None]-vel[:,1,None]*delta
    npi=(pi*np.cos(angle))[:,None]; epi=(pi*np.sin(angle))[:,None]
    return dn*npi+de*epi,de*npi-dn*epi
@lru_cache(1)
def mass():
    return np.loadtxt(DATA/'gw_host_mass.csv',skiprows=1,delimiter=',').T
@lru_cache(1)
def trace():
    x=np.genfromtxt(DATA/'published_shapes.csv',delimiter=',',names=True)
    return x['t'],x['lens']
def lu(u,l,h):return l*np.exp(u*np.log(h/l))
def proposal(name,scene):
    f=DATA/'proposals'/(name+'_'+scene+'.npz')
    with np.load(f) as a:return tuple(a[k] for k in ['weights','mu','cov'])
def get_proposal(name,scene='base'):
    main=proposal(name,'calibrated')
    alt={'rapid':'short_cal','broad':'broad','difference':'subtracted','rough':'rough_cal'}.get(scene)
    if not alt or not (DATA/'proposals'/(name+'_'+alt+'.npz')).exists():return main
    w,m,c=proposal(name,alt)
    return np.r_[.30*main[0],.70*w],np.vstack([main[1],m]),np.concatenate([main[2],c])

FIXED=['table_point','table_finite','table_binary','trace']
def pub_binary():
    return np.array([[np.log(2.51),np.log(.98),.09,3.09,np.log(.00026),np.log(380.2),59084.1-58624.12672916667]])
def fixed(name,t):
    # Table entries are rounded parameter summaries, not draws from a chain.
    if name=='table_binary':
        cache=DATA/'binary_checks.npz'
        if cache.exists():
            with np.load(cache,allow_pickle=False) as a:
                if a['t'].shape==t.shape and np.allclose(t,a['t'],rtol=0,atol=2.e-10):
                    assert np.allclose(a['rounded_params'],pub_binary(),atol=1.e-13,rtol=1.e-13)
                    return a['pub']-1
        return mag(pub_binary(),t,.00002)[0]-1
    if name=='trace':return np.interp(t,*trace())
    if name=='table_point':return pspl(np.hypot(.17,(t-(58670.64-58624.12672916667))/23.9))
    if name=='table_finite':return fspl(np.hypot(.44,(t-(58670.91-58624.12672916667))/25.7),.03)
    raise ValueError(name)

def shape(nd,name,x):
    """Return the *unnormalized* single lens excess per unit of compact source flux;
    other models return excess per unit of peak flux. All Gaia transits integrated."""
    t=nd.t
    out={}
    n=len(x)
    key='pl';colour=alpha(x); cap=np.full(n,1.1)
    if name in FIXED:
        h=np.broadcast_to(fixed(name,t),(n,len(t)))
        if name=='trace':cap[:]=np.inf
    elif name in ['pspl','fspl','thin_pi']:
        pk=x[:,0]*360.-180.
        u=lu(x[:,1],.02,1.5)
        te=lu(x[:,2],3.,400.)
        out.update(u0=u,tE=te,peak=pk)
        tc=(t-pk[:,None])/te[:,None]
        ucol=u[:,None]
        if name=='thin_pi':
            assert nd.level==0
            pi=lu(x[:,4],.001,3.);ang=x[:,5]*np.pi*2
            dt,db=projected(nd,pk,pi,ang)
            tc+=dt;ucol=ucol+db
        r=np.hypot(tc,ucol)
        if name=='pspl':
            h=pspl(r);mx=pspl(u)
        else:
            rho=lu(x[:,3],.002,2.)
            out['rho']=rho
            if name=='thin_pi':
                scale=np.r_[np.array([480.,625.,780.])[nd.ev.bi[:nd.ev.m]],np.full(len(t)-nd.ev.m,635.)]
                h=thin(r,rho[:,None]*(scale/625.)**(4./3));mx=thin(u,rho)
            else:h=fspl(r,rho[:,None]);mx=fspl(u,rho)
        out['mx']=mx
    else:
        cap[:]=np.inf
        if name in ['gaussian','tdelike']:
            pk=x[:,0]*360.-180.
            rise=lu(x[:,1],1.5,60)
            fall=lu(x[:,2],4,180)
            dt=t-pk[:,None]
            left=np.exp(-.5*(np.minimum(dt,0.)/rise[:,None])**2)
            right=np.maximum(0.,dt)/fall[:,None]
            h=left*(np.exp(-right) if name=='gaussian' else (1.+right)**(-5./3))
            key='pl' if name=='gaussian' else 'bb'
            out.update(peak=pk,rise=rise,fall=fall)
        elif name in ['unrelated','decay','shock','decay_dust']:
            if name=='unrelated':
                delay=x[:,2]*360.-180.
            else:
                m=np.interp(x[:,3],*mass())
                speed=lu(x[:,2],120.,950.)
                delay=RAM*m/speed**3
            h,peak,_=shock_kernel(t,delay,lu(x[:,0],2.,80.),lu(x[:,1],1.,90.),
                                  'constant' if name=='shock' else 'exponential')
            out.update(delay=delay,peak=peak)
            key='bbdust' if name=='decay_dust' else 'bb'
        else:raise ValueError(name)
        colour=lu(x[:,-1],6000.,80000.) if key!='pl' else -2.+3*x[:,-1]
    sed=spectrum(colour,key)
    out.update(cap=cap,colour=colour,green=sed[:,3])
    return nd.colored(h,sed),out
