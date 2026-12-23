"""Physical Keplerian orbit(s) with shared three-dimensional geometry, Jacobi coordinates.
Times in Julian years from J2017.5, angles radians, AU, solar mass, mas and km/s.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np, gzip, json,csv
from scipy.special import ndtr,ndtri,logsumexp,gammaincc
from pathlib import Path
ROOT=Path(os.environ.get('GJCC_REFIT', Path(__file__).resolve().parent.parent))
def rows(p):
    with (ROOT/p).open() as f:return list(csv.DictReader(f))
IDS={12:'3675257498632709248',17:'1956818887114347904'}
M0={12:(1.36,.34),17:(1.40,.20)}
MS={12:(1.10,.07),17:(1.40,.20)}
XP={12:(1.677,.17),17:(1.306,.17)}
DAYS=365.25
G_AU=4.74047046
TWOPI=2*np.pi
MGRID=[0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.,1.1,1.2,1.3,1.4,1.5,1.6,1.65,1.8,2.,2.2,2.5]
GMAG=[25,14.291,11.751,10.624,9.67,8.82,7.933,6.83,6.015,5.34,4.635,4.159,3.74,3.372,3.063,2.69,2.526,2.47,2.0,1.6,1.1,.6]
def beta(m,star):return 10**(-.4*(np.interp(m,MGRID,GMAG)-{12:1.96927,17:.451832}[star]))
def massprior(x,u,s):
    return ndtri(ndtr((.6-u)/s)+x*(ndtr((2.3-u)/s)-ndtr((.6-u)/s)))*s+u
def logdensity(x,u,s):
    return -.5*((x-u)/s)**2-np.log(s*(ndtr((2.3-u)/s)-ndtr((.6-u)/s)))
INNER_MIN=.005
def elements(u,inner=False):
    # P (yr), companion mass, e, M at reference, cos(angle of radius to LOS),
    # position angle of radius, and rotation of transverse velocity about radius
    p,m,e,M,z,a,b=u.T
    if inner:p=1300/DAYS*(2050/1300)**p;m=INNER_MIN*(1.1/INNER_MIN)**m
    else:p=6*20**p;m=.01*500**m
    return p,m,.85*e,TWOPI*M,2*z-1,TWOPI*a,TWOPI*b
def solve(M,e):
    E=M+.85*e*np.sign(np.sin(M))
    for j in range(5):
        se=e*np.sin(E);f=E-se-M;fp=1-e*np.cos(E)
        E-=f/(fp-.5*f*se/fp)
    return E
def basis(el):
    p,m,e,M,z,a,b=el
    s=np.sqrt(1-z*z);cb=np.cos(b);sb=np.sin(b);ca=np.cos(a);sa=np.sin(a)
    # (north,east,away). U follows the companion-to-primary direction at reference.
    U=np.array([s*ca,s*sa,z]);V=np.array([z*ca*cb-sa*sb,z*sa*cb+ca*sb,-s*cb])
    E=solve(M,e)
    co=(np.cos(E)-e)/(1-e*np.cos(E));si=np.sqrt(1-e**2)*np.sin(E)/(1-e*np.cos(E))
    return U*co-V*si,U*si+V*co,np.cross(U.T,V.T)
def geometry(el,mi):
    p,m,e,*_=el
    ar=np.cbrt((mi+m)*p**2)
    return ar,m/(mi+m)
def hierarchy(inn,out,m1):
    ai,qi=geometry(inn,m1);ao,qo=geometry(out,m1+inn[1])
    ni,no=basis(inn)[2],basis(out)[2]
    tilt=np.arccos(np.clip(np.sum(ni*no,axis=1),-1,1));e=out[2]
    lim=2.8*((1+out[1]/(m1+inn[1]))*(1+e)/np.sqrt(1-e))**.4*(1-.3*tilt/np.pi)
    return ao*(1-e)/ai/lim
def tracks(el,mass,light,t,nt,cs,sn):
    # Jacobi signed photocentre coefficient. RV follows the spectrum of the primary.
    p,m,e,M=el[:4]
    ar,q=geometry(el,mass);a=ar*(q-light)
    A,B,normal=basis(el)
    E=solve(M[:,None]+(TWOPI/p)[:,None]*t,e[:,None])
    s=np.sin(E);c=np.cos(E);g=np.sqrt(1.-e**2)
    X=c[:,:nt]-e[:,None];Y=s[:,:nt]*g[:,None]
    al=a[:,None]*((A[0,:,None]*cs+A[1,:,None]*sn)*X+(B[0,:,None]*cs+B[1,:,None]*sn)*Y)
    rv=(G_AU*TWOPI*ar*q/p)[:,None]*(-A[2,:,None]*s[:,nt:]+(B[2]*g)[:,None]*c[:,nt:])/(1-e[:,None]*c[:,nt:])
    return al,rv
class Model:
    def __init__(self,star,kind,light='dark',rho=.25,uncorr=False,common=False):
        self.star=star; self.kind=kind;self.light=light; sid=IDS[star]
        self.di=kind in ('H','S');self.do=kind in ('H','L')
        self.ndim=1+7*int(self.di)+7*int(self.do)
        src=json.load(gzip.open(ROOT/'epoch.json.gz','rt'))[sid]
        m=src['metadata'];e=src['epochs'];su=src['summary']
        t,psi,f,y,sig,tid=[np.array(e[k]) for k in 't_ast_yr psi plx_factor ast_obs ast_err transit_id'.split()]
        ref={int(x['transit_id']):x for x in rows('common_mode.csv') if x['source_id']==sid}
        use=lambda k:np.array([float(ref[t0][k]) for t0 in tid])
        y-=use('perspective_mas')
        if common:y-=use('correction_mas')
        sig*=su['k'];self.t=t;self.cs=np.cos(psi);self.sn=np.sin(psi);self.n=len(t);self.f=f
        self.b=0. if uncorr else m['tentative_parallax_bias']
        self.y=y-self.b*f
        X=np.c_[self.sn,self.cs,t*self.sn,t*self.cs,np.sin(3*psi),np.cos(3*psi),use('T_mas')]
        grp=np.cumsum(np.r_[0,np.diff(t)>.30/DAYS])
        cov=np.diag(sig**2)*(1-rho)+rho*(grp[:,None]==grp[None,:])*np.outer(sig,sig)
        H=np.linalg.inv(np.linalg.cholesky(cov))
        Q,_=np.linalg.qr(H@X,mode='complete');self.W=H.T@Q[:,X.shape[1]:]
        self.wy=self.y@self.W
        self.profile=self.W@self.W.T@cov;self.sig=sig;self.tid=tid
        self.nu=self.n-X.shape[1]-1
        r=[x for tab in ['spectroscopy/rv_epochs.csv','spectroscopy/rv_rave.csv'] for x in rows(tab) if x['source_id']==sid]
        self.tr=(np.array([float(x['tcb_jd']) for x in r])-2457936.875)/DAYS
        self.v=np.array([float(x['rv_kms']) for x in r]);self.ins=np.array([x['instrument'] for x in r])
        self.err=np.array([float(x['err_kms']) for x in r])
        self.times=np.r_[t,self.tr]
        self.setup_rv()
    def setup_rv(self,off='base',skip=None,factor=1.,ng=24):
        take=np.ones(len(self.v),bool) if skip is None else ~np.asarray(skip)
        self.take=take
        self.vt=self.v[take]
        inst=self.ins[take]
        self.unique=np.unique(inst)
        off0={'APOGEE':.5,'RAVE':1.}
        fl={'GaiaRVS':.3,'APOGEE':.15,'RAVE':1.}
        self.jit=.02*500**((np.arange(ng)+.5)/ng)
        var=self.err[take]**2+np.array([(fl[x]*factor)**2 for x in inst])
        C=np.diag(var)
        self.offset_pr={}
        if off!='free':
            for name in self.unique:
                if name=='GaiaRVS':continue
                col=(inst==name).astype(float);width=off0[name]*dict(base=1.,broad=2.,tight=.5)[off]
                C+=width**2*np.outer(col,col);self.offset_pr[name]=width
        T=np.column_stack([inst==x for x in self.unique]).astype(float) if off=='free' else np.ones((len(inst),1))
        Z=C+self.jit[:,None,None]**2*np.eye(len(inst))
        inv=np.linalg.inv(Z);G=T.T@inv@T
        self.inv=inv;self.T=T;self.back=np.linalg.inv(G)@T.T@inv
        self.R=inv-inv@T@self.back
        self.rnorm=-.5*(np.linalg.slogdet(Z)[1]+np.linalg.slogdet(G)[1])-np.log(len(Z))
    def calc(self,u):
        m=massprior(u[:,0],*M0[self.star])
        i=elements(u[:,1:8],True) if self.di else None
        o=elements(u[:,-7:]) if self.do else None
        return m,i,o
    def motion(self,u):
        m,i,o=self.calc(u)
        bi=beta(i[1],self.star) if self.light=='ms' and self.di else 0.
        bo=beta(o[1],self.star) if self.light=='ms' and self.do else 0.
        args=self.times,self.n,self.cs,self.sn
        al=v=0.
        if self.di:al,v=tracks(i,m,bi/(1-np.minimum(bo,.999)),*args)
        if self.do:
            apo,vpo=tracks(o,m+(i[1] if self.di else 0.),bo,*args)
            al=al+apo;v=v+vpo
        return al,v
    def astro(self,al):
        # True distance parallax enters f + orbital displacement in AU.
        # Integral over a common wide flat parallax and log-flat scale [0.6,10].
        B=(self.f+al)@self.W;g=(B*B).sum(axis=1)
        plx=(B@self.wy)/g
        chi=np.sum((self.wy-plx[:,None]*B)**2,axis=1)
        a=.5*self.nu
        l=-a*np.log(chi)-.5*np.log(g)+np.log(np.maximum(1.e-280,gammaincc(a,chi/200)-gammaincc(a,chi/.72)))
        return l,plx,chi,1/np.sqrt(g)
    def spec(self,v):
        res=self.vt-v[:,self.take]
        return self.rnorm-.5*np.einsum('bi,gij,bj->bg',res,self.R,res,optimize=True)
    def ll(self,u):
        al,v=self.motion(u)
        l,pi,chi,se=self.astro(al)
        return l+logsumexp(self.spec(v),axis=1)
    def __call__(self,u):
        u=np.atleast_2d(u)
        m,i,o=self.calc(u)
        ok=np.ones(len(u),bool)
        if self.kind=='H':ok&=hierarchy(i,o,m)>1
        if self.light=='ms':
            for c in (i,o):
                if c is not None:ok&=(c[1]<m)
        val=np.full(len(u),-1.e12)
        if np.any(ok):val[ok]=self.ll(u[ok])
        return val
