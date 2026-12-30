"""First-pass single-exposure fits to stationary features, before stellar-template tests.
A positive stellar velocity shifts the template to longer wavelength. Every spectrum
is placed on the same barycentric log-lambda frame. No use of astrometric phase.
"""
from kcal import *
from collections import defaultdict
from scipy.ndimage import convolve1d
from scipy.special import softmax
X0=np.linspace(-1,1,2048)
def name(i):
    if i>=76:return 'compB' if (i-76)%20<16 else 'compA'
    return 'w04B' if i<4 else 'w12A' if (i<8 or 32<=i<=35) else 'w12B' if i<56 else 'standard' if i<70 else 'control'
def clean(i):
    return float(M[i]['trace_scatter'])<.65 and float(M[i]['snr'])>=1.0 and float(M[i]['trace_range'])<4. and float(M[i]['valid'])>.55
@lru_cache(None)
def ref(which=0):
    d=defaultdict(list);a={(int(r['i']),int(r['j'])):r for r in rd(N/'cal.csv')}
    for i in range(14):
        I=i+56
        if float(M[I]['snr'])<18.:continue
        for j in range(9):
            s=a[I,j]
            d[setting(I),j].append(np.array([float(s[k]) for k in 'ABCDE']))
    o={k:np.median(v,axis=0)for k,v in d.items()}
    for j in range(9):
        # Only one clean September calibrator nod. Transfer the differential
        # nod tilt using the same 12" slit in March. Check the residual zero
        # in the target exposures themselves.
        o['SA',j]=o['SB',j]-(o['MB',j]-o['MA',j])
    return o
def vacuum(i,j):
    return U5@ref()[setting(i),j]
@lru_cache(None)
def trbasis(mode):
    w,b,c=atm()
    a=.50 if mode=='N' else .44
    tau=np.maximum(np.sinh(b[0]),0.)
    sig=3.1 if mode=='N' else 4.25
    dw=np.median(np.diff(w))
    T=np.exp(-a*tau)
    # Independent depth corrections, including temperature and water.
    f=gaussian_filter1d(T,sig/dw)
    g=gaussian_filter1d(T*np.cosh(b[0])*b[1:7],sig/dw)
    v=np.vstack([f,g*100.,gaussian_filter1d(-T*tau,sig/dw),
                gaussian_filter1d(T,(sig+.8)/dw)-f])
    return CubicSpline(w,v.T)
def cal_one(i,j,f,var,lo=36,hi=2012):
    v0=vacuum(i,j)
    z=np.isfinite(f+var)&(var>0.)&(X>=lo)&(X<hi)
    med=np.nanmedian(f)
    if med<4 or z.sum()<580:return
    F=f/med;V=var/med**2
    z&=(F<3.+4.*np.sqrt(V))&(F>-.25-4.*np.sqrt(V))
    if z.sum()<560:return
    W=np.where(z,1./(V+.055**2),0.)
    F=np.nan_to_num(F)
    u=U;A=np.polynomial.chebyshev.chebvander(u,6)
    B=np.c_[np.ones(len(u)),u,u*u-.3333]
    # Remove slowly varying slope for the initial search.
    hp=pre_h(f)
    H=temp(3. if setting(i)[0]=='N'else 4.)
    G=trbasis(setting(i)[0]);b=H(v0)
    vspan=26 if setting(i)=='SA' else 12
    trial=np.arange(-vspan,vspan+.01,.8)
    dat=H(v0[None,:]+trial[:,None])
    sigma=np.sqrt(np.maximum(.0001,(dat*dat)@W))
    profile=(dat@(W*hp))/sigma
    offset=trial[np.argmax(profile)]
    Coef=G(v0)[:,0]
    qual=np.mean((.02<Coef)&(Coef<.85)&z)
    if qual<.004:return
    if profile.max()<1.:offset=0.
    init=offset
    b=np.array([offset,0.,0.]);WT=W.copy()
    for it in range(8):
        q=v0+B@b
        J=G(q);P0=np.c_[J[:,0,None]*A,J[:,1:],J[:,7]*u]
        R=np.r_[[1.e-4],np.full(6,.2),np.full(6,.012),[.1,.09,.5]]
        M0=P0.T*WT
        Q=M0@P0+np.diag(R);y=np.linalg.solve(Q,M0@F)
        det=P0@y;res=F-det
        edge=G(q,1)
        dr=(edge[:,0]*(A@y[:7])+edge[:,1:]@y[7:-1]+edge[:,7]*u*y[-1])[:,None]*B
        Z=np.c_[P0,dr]
        r=np.r_[R,[1./12.**2,1./2.**2,1./1.5**2]]
        V0=Z.T*WT
        V=np.linalg.inv(V0@Z+np.diag(r))
        step=V@(V0@res-r*np.r_[y,b])
        b+=np.clip(step[-3:],-2.,2.)
        X2=res*res*W
        WT=W/(1.+X2/16.)
        if it>2 and np.max(abs(step[-3:]))<.004:break
    rms=np.sqrt(WT@(res**2)/z.sum())
    var0=V[-3:,-3:]*max(1.,rms)**2
    return dict(i=i,j=j,name=name(i),setup=setting(i),shift=b[0],sl=b[1],curve=b[2],sig=np.sqrt(var0[0,0]),slerr=np.sqrt(var0[1,1]),seed=init,peak=profile.max(),qual=qual,rms=rms,n=z.sum())
def calibrate(comparison=False):
    rows=[];tab=[]
    for i in sorted(M):
        if (i>=76)!=comparison or 70<=i<76:continue
        if (i<56 or i>=76) and not clean(i):continue
        f,v=get(i)
        d=[r for r in (cal_one(i,j,f[j],v[j])for j in range(9))if r is not None]
        if not d:continue
        rows.extend(d)
        w=np.array([1./(s['sig']**2+.2**2)for s in d])
        vals=np.array([s['shift']for s in d])
        av=np.median(vals)
        for r in range(7):
            a=w/(1.+w*(vals-av)**2/12.)
            av=a@vals/a.sum()
        formal=1./np.sqrt(a.sum())
        rms=np.sqrt(a@(vals-av)**2/max(1,len(w)-1))
        stat=dict(i=i,name=name(i),setup=setting(i),n=len(d),center=av,formal=formal,wrms=rms,median=np.median(vals),snr=M[i]['snr'])
        tab.append(stat)
        print(i,setting(i),round(av,2),round(formal,2),round(rms,2),np.round(vals,1),flush=True)
    prefix='com_' if comparison else ''
    save(N/(prefix+'stationary.csv'),rows);save(N/(prefix+'slit.csv'),tab)
def vacuum_from_air(x):
    # SVO converted the CIFIST tables to air wavelengths. Use the VALD
    # inverse formula. This convention affects the common velocity zero.
    s2=(1.e4/x)**2
    n=1.+.00008336624212083+.02408926869968/(130.1065924522-s2)+.0001599740894897/(38.92568793293-s2)
    return x*n
@lru_cache(None)
def model(t,vs,sig,use_air=False):
    if os.getenv('BD_COMPACT'):
        with np.load(N/'co_ref.npz')as h:
            wav=h['sw'];y=h['s'+str(int(t))].astype(float)
            start=h['start']
    else:
        with np.load(N/f'bt{int(t)}.npz')as h:
            wav=h['wave'];y=h['flux'].astype(float)
            start=wav[0]
    x=C*np.log((wav if use_air else vacuum_from_air(wav))/22000.)
    left=C*np.log((start if use_air else vacuum_from_air(start))/22000.)
    step=1.;g=np.arange(left+np.ceil(x[0]-left),x[-1],step)
    a=np.interp(g,x,y)
    z=(np.arange(-int(vs),int(vs)+1)/max(vs,.05))**2
    ker=2.*.4*np.sqrt(np.maximum(1.-z,0.))+.3*np.pi*(1.-z)
    a=convolve1d(a,ker/ker.sum())
    a=gaussian_filter1d(a,sig/step)
    a=a/gaussian_filter1d(a,95./step)-1.
    return CubicSpline(g,a)
if __name__=='__main__'and sys.argv[1]=='slit':calibrate('comparison'in sys.argv)
