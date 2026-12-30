"""Velocity-guided change of variables for the A-only and A+B models.

Marginalize neither sky geometry nor nuisance uncertainty by approximation.
A velocity-only Gaussian conditional and a deliberately coarse pilot
phase histogram are proposals. A normalized mixture with the full
physical support is evaluated at each sample.
"""
from stellar import *
from scipy.special import ndtri
from scipy.ndimage import gaussian_filter
ll.lib=lambda:fn('guide.so')
def coeff(h,p,m,orbit):
    n=len(orbit);assert p.shape in ((n,len(h.u)),(1,len(h.u)))
    pp,bb,xx=[np.ascontiguousarray(a,np.float64) for a in [p,m[:,[36,37,38,39,40,61]],orbit]]
    f=h.engine.star_rv;v=ct.c_void_p;i=ct.c_int
    f.argtypes=[v,i,v,v,i,v,v];f.restype=None
    z=np.empty((n,5))
    f(h.ptr,n,pp.ctypes.data,bb.ctypes.data,int(len(p)>1),xx.ctypes.data,z.ctypes.data)
    assert np.isfinite(z).all() and (z[:,0]*z[:,2]-z[:,1]**2>0.).all()
    return z.T
def evidence(M,sigma=5.):
    a,b,c,d,e=M
    x=a+sigma**-2;y=c+sigma**-2;det=x*y-b*b
    return .5*((y*d*d-2*b*d*e+x*e*e)/det-np.log(det*sigma**4))
def guide_orbit(h,p,m,w,U,k,style):
    # The pilot uses one representative nonlinear state. Its statistic
    # sets the probability of cells and never enters the target density.
    rng=np.random.default_rng(k+1984)
    site=h.rv[:,3].astype(int)
    t=h.rv[:,0]
    quality=1./np.median(p[:,49:49+len(h.src)],axis=0)[site]**2
    epoch=np.average(t,weights=quality)
    trial=rng.choice(len(w),2000,p=w)
    jitter=np.log(p[trial,49:49+len(h.src)])
    best=trial[np.argmin(np.sum((jitter-np.median(jitter,axis=0))**2,axis=1))]
    span=float(np.ptp(t));nf=math.ceil(span*(.1-1./300.)*(7+6*style))
    dims=(nf,5+2*style,9+4*style)
    f=np.log(np.linspace(1./300.,.1,nf+1));width=np.diff(f)
    base=np.broadcast_to(width[:,None,None]/(math.log(30.)*dims[1]*dims[2]),dims)
    score=np.zeros(base.size);offset=rng.uniform(.20,.80,3)
    b0=p[best:best+1];m0=m[best:best+1]
    for j in range(0,len(score),16384):
        ids=np.arange(j,min(j+16384,len(score)))
        a,b,c=np.unravel_index(ids,dims)
        P=np.exp(-(f[a]+width[a]*offset[0]))
        orb=np.c_[P,(b+offset[1])*.80/dims[1],((c+offset[2])/dims[2]-epoch/P)%1.]
        G=coeff(h,b0,m0,orb)
        score[ids]=np.logaddexp(evidence(G,3.),evidence(G,11.))
    scale=.82 if style else .74
    raw=np.exp(np.minimum(scale*score,30.)).reshape(dims)*base
    period=raw.sum((1,2))
    mix=gaussian_filter(raw/raw.sum(),[1.6+style,.62,.86],mode=('nearest','nearest','wrap'))
    low=gaussian_filter(period/period.sum(),4,mode='nearest')[:,None,None]*np.ones(dims)
    d=.22*base+.60*mix/mix.sum()+.18*low/low.sum()
    assert abs(d.sum()-1.)<1.e-10 and np.all(d>0)
    cd=np.cumsum(d);cd[-1]=1.
    a,b,c=np.unravel_index(np.searchsorted(cd,U[:,0]),dims)
    P=np.exp(-(f[a]+width[a]*U[:,1]))
    orb=np.c_[P,(b+U[:,2])*.80/dims[1],((c+U[:,3])/dims[2]-epoch/P)%1.]
    print('guide',k,best,dims,score.max(),np.max(d),flush=True)
    return orb,np.log(d[a,b,c]/base[a,b,c])
def velocity(h,m,orb,M,U,style):
    # K1, K2 = K sin(omega), K cos(omega) in m/s. Conditioned on K
    # the measure d(log axis) d(cos i)/2 d(omega)/(2 pi) is
    # dK1 dK2 d|cos i| /(2 pi K^2), with an independent fair sign.
    P,e,_=orb.T
    U=np.maximum(U,1.e-14);a,b,c,d,g=M
    V=T*KV*1000.*(P/Y)**(2/3)/(P*np.sqrt(1.-e*e))
    if h.close:V/=m[:,36]
    L,H=interval(h)
    v1=V*np.exp(L);v2=V*np.exp(H)
    # Gaussian proposal components in projected velocity. Ground-based
    # data can concentrate the likelihood near very small K.
    w=[.48,.22,.18,.12];scales=[1.,2.35]
    floor=2.25 if style else 1.35
    tau=8.+style*3.
    q=U[:,4];x=ndtri(U[:,5]);y=ndtri(U[:,6])
    v=np.empty_like(x);u=np.empty_like(y)
    steps=[]
    for k,(weight,prec) in enumerate(zip(w[:3],[1.,1./scales[1]**2,0.])):
        l=prec*a+(1./tau**2 if prec else 1./floor**2)
        h0=prec*b;r=prec*c+(1./tau**2 if prec else 1./floor**2)
        det=l*r-h0*h0
        z1=prec*(d*r-g*h0)/det;z2=prec*(g*l-d*h0)/det
        sel=(q>=sum(w[:k]))&(q<sum(w[:k+1]))
        v[sel]=(z1+np.sqrt(r/det)*x)[sel]
        u[sel]=(z2+np.sqrt(l/det)*(y-x*h0/np.sqrt(det)))[sel]
        steps.append((weight,l,h0,r,z1,z2,det))
    defensive=q>=sum(w[:3])
    U0=U[:,7]
    # In the defensive branch log length and signed inclination are
    # independent. Its density is also counted in the velocity branch.
    amp=np.exp(L+(H-L)*U[:,8])*V
    ci0=U[:,9];w0=T*U[:,10]
    v[defensive]=(amp*np.sqrt(1-ci0**2)*np.sin(w0))[defensive]
    u[defensive]=(amp*np.sqrt(1-ci0**2)*np.cos(w0))[defensive]
    K=np.hypot(v,u)
    assert (K>0.).all()
    valid=K<v2
    ratio=np.minimum(K/v2,1.-1.e-12)
    bottom=np.minimum(K/v1,1.)
    A=np.sqrt(1.-bottom**2);B=np.sqrt(1.-ratio**2)
    a0=np.arccosh(1./bottom);b0=np.arccosh(1./ratio)
    frac=.38
    s=np.where(U[:,11]<frac,A+(B-A)*U0,np.tanh(a0+(b0-a0)*U0))
    s[defensive]=ci0[defensive]
    # When K happens to exceed the outer support of the orbit the
    # corresponding draw contributes zero to all normalized integrals.
    s=np.minimum(s,1.-1.e-15)
    vmin=1.e-300
    with np.errstate(divide='ignore',invalid='ignore'):
        sinc=frac/np.maximum(B-A,vmin)+(1.-frac)/np.maximum((b0-a0)*(1.-s*s),vmin)
        density=0.
        for weight,l,a0,r,y1,y2,det in steps:
            r1=v-y1;r2=u-y2
            density+=weight*np.sqrt(det)*np.exp(-.5*(l*r1**2+2*a0*r1*r2+r*r2**2))
        q0=np.log(w[3]/(H-L)+K*K*density*sinc)
        q0[~valid]=np.inf
    axis=(P/Y)**(2/3)*K/(V*np.sqrt(1.-s*s))
    omega=np.arctan2(v,u)%T
    ci=s*np.where(U[:,12]>.5,1.,-1.)
    out=np.c_[orb,axis,ci,T*U[:,13],omega]
    test=defensive&valid
    np.testing.assert_allclose(axis[test],(amp/V*(P/Y)**(2/3))[test],rtol=1.e-10)
    assert np.isfinite(out).all() and np.isfinite(q0[valid]).all()
    return out,q0
def proposal(h,p,m,w,ix,U,style,k):
    orbit,q=guide_orbit(h,p,m,w,U,k,style)
    a=[]
    for start in range(0,len(ix),8192):
        sl=slice(start,start+8192)
        a.append(coeff(h,p[ix[sl]],m[ix[sl]],orbit[sl]))
    z,y=velocity(h,m[ix],orbit,np.hstack(a),U,style)
    return z,q+y
def test(c,j,n):
    h=Anchored(c,j+1);g=Anchored(c,j)
    rng=np.random.default_rng(82376)
    states=[]
    for i in range(150000):
        x=rng.uniform(.10,.90,g.dim)
        r,p,m=g.get(x)
        if r>-1.e50 and (not h.close or abs(m[61]-.5)>.49999999):states.append((r,p,m))
        if len(states)==n:break
    assert len(states)==n
    r,p,m=map(np.array,zip(*states));u=rng.random((n,16))
    orb=np.c_[10.*30.**u[:,0],.8*u[:,1],u[:,2]]
    mat=coeff(h,p,m,orb)
    z,q=velocity(h,m,orb,mat,u,0)
    # Compare the full score to the five-parameter velocity quadratic.
    # For a close pair freeze the wide orbit in the independent check.
    a,b,c0,d,e=mat
    K=T*KV*1000.*z[:,3]/z[:,0]*np.sqrt((1.-z[:,4]**2)/(1.-z[:,1]**2))
    if h.close:K/=m[:,36]
    v=K*np.sin(z[:,6]);y=K*np.cos(z[:,6])
    inc=v*d+y*e-.5*(v*v*a+2*v*y*b+y*y*c0)
    high=batch(h,fill(h,p,z))
    err=[]
    for i in range(n):
        t,vel,noise,l=g.rv.T
        X=check.displacement(t,fill(h,p[i:i+1],z[i:i+1])[0],j+1,0)[1][:,2]*KV*1000.
        if g.close:
            X/=m[i,36]
            A=m[i,37:41].reshape(2,2)
            M=A.T@A;D=np.eye(2)*np.linalg.eigvalsh(M)[-1]-M
            w=np.linalg.eigh(D)[1][:,-1]*np.sqrt(np.trace(D))
            if w[0]<0.:w=-w
            base=check.orbit(t,p[i,0]*Y,p[i,1],p[i,2])[1]@w*(KV*1000.*p[i,3]/(1+p[i,3])/m[i,36])
            vel=1000.*vel+(1 if m[i,61]>.5 else -1)*base
        else:vel=vel*1000.
        Q=np.eye(len(g.src))[l.astype(int)]
        Q=np.linalg.qr(Q,mode='complete')[0][:,len(g.src):]
        G=np.diag(1.e6*(noise**2+p[i,49+l.astype(int)]**2))
        if p[i,11]>0:
            dt=t/Y-p[i,10]
            f=np.c_[dt*p[i,11],.5*dt*dt*p[i,12]]*1000.
            G+=f@f.T
        H=np.linalg.cholesky(Q.T@G@Q)
        s,u0=np.linalg.solve(H,Q.T@np.c_[X,vel]).T
        score=s@u0-.5*(s@s)
        err.append(abs(inc[i]-score)/max(1.,abs(score)))
        if not h.close:err.append(abs(inc[i]-(high[i,7]-m[i,9]))/max(1.,abs(score)))
    assert max(err)<2.e-6,(c,j,max(err))
    return dict(case=c,j=j,n=n,err=max(err))
if __name__=='__main__':
    cases=sys.argv[2].split(',')
    if sys.argv[1]=='check':
        rows=[test(c,j,int(sys.argv[3])) for c in cases for j in [0,2]]
        write(HERE/sys.argv[4],rows);print(len(rows),max(r['err'] for r in rows))
    else:
        k=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
        rep,a=divmod(k//2,len(cases))
        study(cases[a],2*(k%2),rep+int(sys.argv[5]),int(sys.argv[3]),sys.argv[4],proposal)
