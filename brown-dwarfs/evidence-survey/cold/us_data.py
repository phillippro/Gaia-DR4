"""Independent response of Gaia and the wide NIRC2 positions to Aa, Ab and B.

All positions are in the primary tangent plane. The five Gaia parameters
per source enter via linear columns. We link the parallaxes with a
proper prior for the difference. We do not import catalogue coordinates
or motions as measurements. The conditional image orbit uses a fixed
distance scale, as documented in us_orbit.
"""
from us_orbit import *
from scipy.linalg import block_diag,solve_triangular
from scipy.special import expit
from functools import lru_cache
from collections import defaultdict
def geometry(dest):
    from astropy.time import Time
    from astropy.coordinates import get_body_barycentric
    a,d=np.deg2rad([242.63308642499968,-19.218470673270435])
    R=np.array([[-np.sin(a),np.cos(a),0],[-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)]])
    data=[]
    for r in U0:
        q=Time(float(r['mjd']),scale='utc',format='mjd')
        z=get_body_barycentric('earth',q).xyz.to_value('AU')
        x,y=-R@z
        t=q.tcb.mjd+np.dot(z,[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])*499.0047838/86400.
        data.append(dict(date=r['date'],mjd=r['mjd'],tcb=t,t=(t-REF)/Y,pE=x,pN=y))
    save(dest,data)
def inputrows(opt):
    rows=rd(P/'input/w34.csv')
    code='median'if opt=='median'else 'strict'if opt=='strict'else 'agis'
    return sorted([x for x in rows if x['mode']==code],key=lambda x:(x['body'],float(x['t'])))
def response(x,beta,sig,code):
    # Fraction of Ab-Aa AL separation transferred to the brighter
    # maximum of the single-source Gaussian correlation. In this field
    # beta<=0.08, so simple fixed-point iteration is a contraction.
    if code in ('dark','angles','high','still','drift'):return x*0.
    if code=='photo':return x*beta[:,None]
    if code in ('simple','wide'):return x*beta[:,None]*np.exp(-.25*(x/sig[:,None])**2)
    h=.25*(x/sig[:,None])**2;b=beta[:,None];a=np.log(b/(1.-b))
    z=b
    for _ in range(12):z=expit(a+h*(2.*z-1.))
    assert np.max(np.abs(z-expit(a+h*(2.*z-1.))))<1.e-10
    return x*z
def project(pos,u):return np.einsum('ntk,tk->nt',pos,u)
def light_fraction(z,code):
    if code=='uniform':return .08*z[:,2]
    return .001*np.exp(z[:,2]*np.log(80.))
def invmass(z):
    return .115+.035*ndtri(ndtr((.025-.115)/.035)+z*(ndtr((.26-.115)/.035)-ndtr((.025-.115)/.035)))
def scene(s,par,F,beta,sig,code='gauss',ua=None,ub=None):
    sa=s.a;sb=s.b;ww=s.w
    fast=0. if ua is None else ua[:,sa]
    p=par[:,sa]
    # A physical acceleration can be set to zero separately from light.
    if code in ('still','drift'):offset=-F[:,None]*p*0.
    else:offset=-F[:,None]*p
    if code=='fixed':
        phi=response(par[:,sa]-fast,beta,sig,'gauss')
    else:phi=response(p-fast,beta,sig,code)
    out=np.zeros_like(par)
    out[:,sa]=offset+fast+phi
    if ub is not None:out[:,sb]=ub[:,sb]
    if len(ww):
        if code not in ('still','drift'):out[:,ww]=F[:,None]*par[:,ww]
        if ua is not None:out[:,ww]-=ua[:,ww]
        if ub is not None:out[:,ww]+=ub[:,ww]
    return out
class Data:
    def __init__(self,opt='main',image='main'):
        rows=inputrows(opt);bands=[r['body']for r in rows]
        self.a=np.flatnonzero(np.array(bands)=='A')
        self.b=np.flatnonzero(np.array(bands)=='B')
        self.ng=ng=len(rows)
        self.N=len(rows)+(0 if opt in ('gaia','aonly','bonly')else 6)
        self.w=np.arange(ng,self.N)
        self.opt=opt
        x=lambda k:np.array([float(r[k])for r in rows])
        u=np.c_[x('u'),x('v')];t=x('t')/Y
        self.trans=np.array([r['transit_id']for r in rows])
        p=x('pf')
        self.U=U=np.vstack([u,np.tile(np.eye(2),(len(self.w)//2,1))])
        g=rd(AO/'us_geometry.csv')
        tm=np.array([float(r['t'])for r in g])
        self.tim=tm
        self.t=t=np.r_[t,np.repeat(tm[1:],2)[:len(self.w)]]
        tm0,z,_=series(image,True)
        assert max(abs(tm[1:]-tm0))<.0001
        self.plate=z
        self.y=np.r_[x('y'),z.ravel()[:len(self.w)]]
        # Linear coordinates consist of Aa-Ab barycentre position and
        # PM, B position and PM, and the shared parallax.
        a=np.zeros(self.N);b=a.copy()
        a[self.a]=1.;a[self.w]=-1.;b[self.b]=1.;b[self.w]=1.
        D=np.c_[U,U*t[:,None]]
        X=np.c_[a[:,None]*D,b[:,None]*D,np.r_[p,np.zeros(len(self.w))]]
        self.X=X
        Z=np.zeros((self.N,3))
        Z[self.a,0]=x('colour')[self.a]*.15;Z[self.b,1]=x('colour')[self.b]*.15
        Z[:,2]=np.r_[p,np.array([[float(v['pE']),float(v['pN'])]for v in g[1:]]).ravel()[:len(self.w)]]*b*(1. if opt=='diff'else .10)
        self.Z=Z
        white=np.maximum(x('scaled'),x('formal'))
        if opt=='median':white=np.maximum(white,x('sigma'))
        sd=np.r_[white,np.zeros(len(self.w))]
        floor=.12 if opt not in ('loose','tight')else (.20 if opt=='loose'else .065)
        self.C=C=Z@Z.T+np.diag(sd**2)
        # Correlate nearby transits in the two windows at a small
        # calibration floor. The total error floor stays fixed.
        C[self.a,self.a]+=floor**2
        C[self.b,self.b]+=(.45 if opt=='broadB'else .20)**2
        near=np.abs(t[self.a,None]-t[None,self.b])<.002/Y
        al=U[self.a]@U[self.b].T
        cb=.045**2*al*near if opt!='independent'else near*0.
        C[np.ix_(self.a,self.b)]=cb;C[np.ix_(self.b,self.a)]=cb.T
        self.near=int(near.sum())
        if len(self.w):
            # Separate a nightly isotropic floor from rotation and
            # scale terms common to the pre/post AO realignment eras.
            r=np.arange(ng,self.N)
            mul=2. if opt=='plate2'else (.55 if opt=='plateTight'else 1.)
            C[r,r]+=(3.3*mul)**2
            for group in ([0,1],[2]):
                ii=np.array(group)
                a=r.reshape(-1,2)[ii].ravel()
                term=z[ii].ravel()*.00065
                tw=z[ii][:,::-1]*np.array([1.,-1.])*np.deg2rad(.035)
                C[np.ix_(a,a)]+=mul**2*(np.outer(term,term)+np.outer(tw.ravel(),tw.ravel()))
        # A deterministic centering in the common linear space.
        self.where=np.linalg.lstsq(X,self.y,rcond=None)[0]
        self.y=self.y-X@self.where
        self.fold=np.zeros(self.N,dtype=int)-1
        for idx in (self.a,self.b):
            self.fold[idx]=np.arange(len(idx))*5//len(idx)
        self.m=np.ones(self.N,dtype=bool)
        if opt=='aonly':self.m[self.b]=False
        elif opt=='bonly':self.m[self.a]=False
    def extra(self,code):
        cols=[];t=self.t;r=np.arctan2(self.U[:,0],self.U[:,1]);ia=np.zeros_like(r);ia[self.a]=1.
        if code in ('angles','high','mix'):
            for h in ([3,5,7,9]if code=='high'else [3,5]):
                cols.extend([ia*np.cos(h*r),ia*np.sin(h*r)])
        if code=='drift':
            for k in (2,3):cols.extend((ia[:,None]*self.U*t[:,None]**k/(2. if k==2 else 12.)).T)
        Z=np.stack(cols,axis=1)if cols else np.zeros((len(r),0))
        return Z
    def choose(self,fold,omit='A'):
        m=self.m.copy()
        if fold is not None:
            ix=self.a if omit=='A'else self.b
            m[ix]=self.fold[ix]!=fold
        return m

def qnodes(n=28):
    p,w=np.polynomial.legendre.leggauss(n)
    return .01*200.**((p+1.)/2.),np.log(w*.5)
class Metric:
    """Integrate the linear parameters and A excess variance exactly by QR and quadrature."""
    def __init__(self,s,code='gauss',fold=None,omit='A',n=28):
        self.keep=m=s.choose(fold,omit);X=s.X[m];X=X[:,np.any(X!=0.,axis=0)]
        self.X=X;self.y=s.y[m]
        z=s.extra(code)[m];self.base=C=s.C[np.ix_(m,m)]+z@z.T
        Q,R=np.linalg.qr(X,mode='complete')
        U=Q[:,X.shape[1]:]
        L=np.linalg.cholesky(U.T@C@U)
        W=solve_triangular(L,U.T,lower=True)
        d=np.zeros(s.N);d[s.a]=1.
        D=self.D=d[m]
        lam,V=np.linalg.eigh((W*D[None,:])@W.T)
        assert lam.min()>-1.e-7
        self.W=V.T@W
        self.j,self.logw=qnodes(n)
        self.lam=1./(1.+np.maximum(lam,0.)[None,:]*self.j[:,None]**2)
        self.norm=self.logw+.5*np.log(self.lam).sum(1)-np.log(np.diag(L)).sum()-np.log(abs(np.diag(R[:X.shape[1]]))).sum()-.5*len(U.T)*np.log(T)
        assert np.max(abs(self.W@X))<1.e-9
    def full(self,pred):
        z=(self.y[None,:]-pred[:,self.keep])@self.W.T
        return self.norm[None,:]-.5*(z*z)@self.lam.T
    def validate(self,pred):
        L=self.full(pred[:3]);diff=[]
        for k in (0,len(self.norm)//2,len(self.norm)-1):
            C=self.base+np.diag(self.D)*self.j[k]**2
            l=np.linalg.cholesky(C)
            b=solve_triangular(l,np.c_[self.X,(self.y[None]-pred[:3,self.keep]).T],lower=True)
            v,h=np.linalg.qr(b[:,:self.X.shape[1]])
            g=b[:,self.X.shape[1]:];g-=v@(v.T@g)
            z=-.5*(g*g).sum(0)-np.log(abs(np.diag(h))).sum()-np.log(np.diag(l)).sum()-.5*(len(v)-v.shape[1])*np.log(T)+self.logw[k]
            diff.extend(abs(z-L[:,k]))
        assert max(diff)<1.e-6,max(diff)
        return max(diff)
if __name__=='__main__':geometry(AO/'us_geometry.csv')
