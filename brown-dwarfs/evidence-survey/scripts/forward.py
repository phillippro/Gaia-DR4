"""Vectorized Cartesian propagation for held-out positions, velocities and schedules."""
from joint import *
import datetime
def unp(x):
    r=x[...,0:6].copy();p=x.shape[-1]
    assert p in (9,16)
    if p==16:
        ma,mb,mc,plx=np.moveaxis(x[...,12:16],-1,0);c=x[...,6:12].copy()
        r-=c*(mc/(ma*MJ+mc))[...,None]
    else:
        ma,mb,plx=np.moveaxis(x[...,6:9],-1,0);mc=np.zeros_like(ma);c=None
    def phys(r):
        return np.stack([r[...,0]/plx,r[...,1]/plx,r[...,4],r[...,2]/plx,r[...,3]/plx,r[...,5]],-1)
    return phys(r),phys(c) if c is not None else None,ma,mb,mc,plx
def cart(s,m,dt):
    # Classical eccentric-anomaly increment in the osculating two-body orbit.
    mu=(2*np.pi)**2*m
    x=s[...,:3];v=s[...,3:]
    r=np.linalg.norm(x,axis=-1)
    a=1./(2./r-np.sum(v*v,axis=-1)/mu);w=np.sqrt(mu/a**3)
    ec=1.-r/a;es=(x*v).sum(-1)/np.sqrt(mu*a)
    F=w[...,None]*np.atleast_1d(dt)/YR
    h,j=ec[...,None],es[...,None]
    # Damped initial offset with a monotone fallback for very eccentric draws.
    g=F-j
    u=g+np.sign(h*np.sin(g)+j*np.cos(g))*.85*np.hypot(h,j)
    for _ in range(14):
        z=u-h*np.sin(u)+j*(1.-np.cos(u))-F
        d=z/(1.-h*np.cos(u)+j*np.sin(u))
        u-=d
        if np.max(abs(d))<1.e-11:break
    # A monotone bracket is guaranteed since hypot(h,j)=e < 1.
    bad=~(abs(u-h*np.sin(u)+j*(1.-np.cos(u))-F)<1.e-11)
    if bad.any():
        a0=g[bad]
        hi=np.broadcast_to(h,g.shape)[bad];ji=np.broadcast_to(j,g.shape)[bad]
        lo,bp=a0-1.,a0+1.
        for _ in range(52):
            t=.5*(lo+bp);left=t-hi*np.sin(t)-ji*np.cos(t)<a0
            lo,bp=np.where(left,t,lo),np.where(left,bp,t)
        u[bad]=.5*(lo+bp)
    assert np.max(abs(u-h*np.sin(u)+j*(1.-np.cos(u))-F))<1.e-8
    C=1.-np.cos(u);S=np.sin(u)
    f=1.-C*(a/r)[...,None];g=(S*(1.-h)+j*C)/w[...,None]
    R=1.-h*np.cos(u)+j*np.sin(u)
    fp=-S*(w*a/r)[...,None]/R;gp=1.-C/R
    return f[...,None]*x[...,None,:]+g[...,None]*v[...,None,:],fp[...,None]*x[...,None,:]+gp[...,None]*v[...,None,:]
def additional(t,o,mass,plx,stellar):
    P,l,e,ci,O,w,M=np.moveaxis(o,-1,0);P=np.exp(P);l=np.exp(l)
    frac=l/(mass*MJ) if stellar else l
    a=frac*(mass*(P/YR)**2)**(1./3.)
    n=2*np.pi/P;F=n[...,None]*np.atleast_1d(t)+M[...,None]
    r=e[...,None]
    E=F+.85*r*np.sign(np.sin(F))
    for _ in range(10):
        de=(E-r*np.sin(E)-F)/(1.-r*np.cos(E));E-=de
        if np.max(abs(de))<1.e-11:break
    X=a[...,None]*(np.cos(E)-r);Y=(a*np.sqrt(1.-e*e))[...,None]*np.sin(E)
    A=np.cos(w)[...,None]*X-np.sin(w)[...,None]*Y
    B=np.sin(w)[...,None]*X+np.cos(w)[...,None]*Y
    x=np.sin(O)[...,None]*A+(np.cos(O)*ci)[...,None]*B
    y=np.cos(O)[...,None]*A-(np.sin(O)*ci)[...,None]*B
    z=(a*n*np.sqrt(1.-ci**2)*AU/86400.)[...,None]*((np.cos(w)*np.sqrt(1.-e*e))[...,None]*np.cos(E)-
        np.sin(w)[...,None]*np.sin(E))/(1.-r*np.cos(E))
    return np.stack([x*plx[...,None],y*plx[...,None],z],-1)
def predict(m,X,h,t):
    """Return B-A, A and B, each as E,N [mas] and barycentric dz/dt [m/s].
    The third component of the first result is the B-A difference velocity.
    """
    t=np.atleast_1d(t)
    r,c,ma,mb,mc,plx=unp(X[...,:m.nw])
    total=ma+(mb+mc)/MJ
    def rv(s,mass):
        r,v=cart(s,mass,t-m.t0)
        return np.stack([r[...,0]*plx[...,None],r[...,1]*plx[...,None],v[...,2]*(AU/(86400*YR))],-1)
    outer=rv(r,total)
    A=-outer*(mb/MJ/total)[...,None,None]
    B=outer+A
    if c is not None:A-=rv(c,ma+mc/MJ)*(mc/(MJ*ma+mc))[...,None,None]
    for j,k in enumerate(h):
        i=m.nw+j*7
        if k=='A':A-=additional(t-m.ref,X[...,i:i+7],ma,plx,True)
        else:B+=additional(t-m.ref,X[...,i:i+7],mb/MJ,plx,False)
    return B-A,A,B
def check(m,X,h):
    for x in X[:6]:
        t=np.r_[m.d['ti'],m.d['tg'],m.d['tr']]
        rel,A,B=predict(m,x,h,t)
        z=m.predict(x[:m.nw+7*len(h)],h)[0]
        idx=np.flatnonzero(m.d['bb'])
        np.testing.assert_allclose(rel[idx,:2],z[m.icol].reshape(-1,2)[idx],atol=1.e-7)
        np.testing.assert_allclose(A[-m.nr:,2],z[m.rcol],atol=1.e-6)
        proj=(A[m.ni:-m.nr,:2]*m.d['H'][:,:2]).sum(1)+x[m.nw-1]*m.d['pf']
        np.testing.assert_allclose(proj,z[m.acol],atol=1.e-7)
def calendar(mjd):
    return (datetime.date(1858,11,17)+datetime.timedelta(days=float(mjd))).isoformat()
def cadence(k,mode='two'):
    import csv
    file='visits.csv' if mode in ('one','two') else 'planned.csv'
    rows=[r for r in csv.DictReader(open(D/'inputs'/file)) if r['hd']==k and r['mode']==mode]
    assert rows,(file,k,mode)
    return np.array([float(r['mjd']) for r in rows])

