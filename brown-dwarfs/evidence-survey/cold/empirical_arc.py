"""Physical short arcs under the independently trained empirical LSF.

The calibration, not the moving target, fixes the non-parametric line
profile. Map the sky response to displacements of component 1 and 2-1.
Use one pair of such displacements per visit. Both absolute astrometric
coordinates and calibration terms are profiled jointly. This replaces
the analytic profile likelihood, never adds to it.
"""
from state_pair import *
import psf_sky as sky
from types import SimpleNamespace
SETTINGS=dict(
    a1=('A33','field','jerk_drift_four_cell','full'),
    b1=('B33','field','arc_drift_cell','full'),
    a0=('A33','field','arc_drift_cell','full'),
    b0=('B33','field','jerk_drift_four_cell','full'),
)
for s in 'ab':
    for lab,m,train in [
        ('quiet','qfield','full'),('qcam','qcamera','full'),('cam','camera','full'),('odd','field','odd'),('even','field','even'),
        ('fov1','field','fov1'),('fov2','field','fov2'),('low','field','low'),('high','field','high')]:
        k,_,name,_=SETTINGS[s+'1']
        SETTINGS[s+lab]=(k,m,name,train)
def skyfit(code):
    key,method,model,train=SETTINGS[code];u,q=sky.prepare_data(key,method)
    tag='skyTrial'if code in ('a0','a1','b0','b1')else 'skyParts'
    if method=='camera':tag='skyCamera'
    if method.startswith('q'):tag='skyQuiet'
    target=WIN/tag/('sky_'+'_'.join(SETTINGS[code])+'.npz')
    if target.exists():
        a=sky.Absolute(u,q,model,train,True)
        with np.load(target)as h:
            assert np.array_equal(h['tid'],a.obs.tid)and list(h['tag'])==a.tag
            p=h['p'];a.residual(p)
            assert np.max(abs(h['chi']-a.chi))<1.e-4
    else:
        a=sky.Absolute(u,q,model,train)
        p=a.fit()
    return a,p
class ELocal:
    """Local linear response, keeping the detector covariance."""
    def __init__(self,a,p,sig,prior=None,extra=None):
        self.a=a;self.p=p.copy()
        self.q=q=a.obs
        a.residual(p);m=a.pdim1
        self.sig=sig;self.n=n=q.n
        self.r=a.dx*q.width
        self.s=a.sky(p)-a.r*self.r
        # Common AL and calibration perturbations include all terms
        # except the curvature of the light centre and the relative
        # orbit. These curves are replaced by the physical prediction.
        self.absolute=idx=np.r_[np.arange(6),np.arange(a.curve[1],a.nf)]
        self.par=np.r_[idx+m,np.arange(a.f,m)]
        self.original=len(self.par)
        self.extra=extra
        self.b=b=self.original+(0 if extra is None else extra[0].shape[1])
        self.u=b+2*n
        self.d=np.zeros(b);self.h=np.zeros(b)
        if prior is not None:
            for i,(center,sigma)in prior.items():
                self.d[i]=p[self.par[i]]-center;self.h[i]=1./sigma
        self.opt=len(idx)
        J=a.Jraw[:,:,self.par].copy()
        J[:,:,self.opt]+=a.Jz*(a.r*(1.-a.r)*self.r)[:,None]
        d=a.Jd+a.Jz*a.r
        if extra is not None:
            x1,x2=extra
            assert len(x1)==len(q.t)and x1.shape==x2.shape
            self.h[self.original:]=1.
            J=np.concatenate([J,a.Jz[:,:,None]*x1[:,None,:]+d[:,:,None]*(x2-x1)[:,None,:]],axis=2)
        G=np.concatenate([J,a.Jz[:,:,None],d[:,:,None]],axis=2)
        # Freeze robust weights at the independent polynomial fit.
        self.W=1./(1.+a.chi/((a.m-3.)*a.cut**2))/sig**2
        H=(G.transpose(0,2,1)@G)*self.W[:,None,None]
        g=np.einsum('ijk,ij,i->ik',G,a.raw,self.W)
        K=np.zeros((self.u,self.u));f=np.zeros(self.u)
        K[:b,:b]=H[:,:b,:b].sum(0)+np.diag(self.h**2)
        f[:b]=g[:,:b].sum(0)+self.d*self.h**2
        for i in range(2):
            ir=np.arange(n)+b+i*n
            f[ir]=np.add.reduceat(g[:,b+i],q.first,0)
            K[ir,:b]=np.add.reduceat(H[:,b+i,:b],q.first,0)
            K[:b,ir]=K[ir,:b].T
            for j in range(2):
                K[ir,np.arange(n)+b+j*n]=np.add.reduceat(H[:,b+i,b+j],q.first,0)
        self.K=K;self.f=f
        self.inv=np.linalg.inv(K[:b,:b])
        assert min(np.linalg.eigvalsh(K[:b,:b]))>0.
        self.M=self.inv@K[:b,b:]
        self.mu=-self.inv@f[:b]
        self.H=K[b:,b:]-K[b:,:b]@self.M
        self.F=f[b:]+K[b:,:b]@self.mu
        self.H=.5*(self.H+self.H.T)
        self.val0=.5*self.mu@f[:b]
        self.initial=.5*(a.chi@self.W+np.sum((self.d*self.h)**2))
        self.avg=lambda x:np.add.reduceat(x,q.first,axis=0)/np.bincount(q.i)
        self.t=self.avg(q.t);self.U=np.stack([self.avg(x)for x in q.U.T],1)
        self.R=self.avg(self.r)
        self.dt=max(abs(q.t-self.t[q.i]))*Y*86400.
        self.du=np.max(abs(q.U-self.U[q.i]))
        self.test()
    def project(self,p):
        return np.sum(p*self.U[None],2)
    def actual(self,v):
        q=self.q;a=self.a;b=self.b;n=self.n
        p=self.p.copy();p[self.par]+=v[:self.original]
        B=self.s+v[:self.opt]@a.S[:,self.absolute].T+v[b+q.i]
        D=self.r+v[b+n+q.i]
        if self.extra is not None:
            x1,x2=self.extra;nu=v[self.original:b]
            B=B+x1@nu
            D=D+(x2-x1)@nu
        _,r,w=a.parameters(p)
        pos=(B+r*D-q.ref)/q.width
        y=a.reduce(a.template(pos,D/q.width,r,w,False))[0]
        return .5*(np.sum(np.sum(y*y,axis=1)*self.W)+np.sum(((v[:b]+self.d)*self.h)**2))
    def test(self):
        z=self.f*0.
        self.err=abs(self.initial-self.actual(z))
        for i in range(6):
            s=np.sin((np.arange(self.u)+1.)*(.6+i*1.3))
            s[self.opt:self.b]*=.01
            h=.0001
            num=(self.actual(h*s)-self.actual(-h*s))/(2.*h)
            self.err=max(self.err,abs(num-s@self.f)/max(1.,abs(num)))
        assert self.err<2.e-5,self.err
class Empirical(LocalArc):
    def __init__(self,code,form='base',nj=88,external=None,extra=None):
        self.code=code;self.form=form
        if external is None:
            key=SETTINGS[code][0]
            self.k='a33' if key=='A33'else 'w33'
            self.a,p=skyfit(code)
            self.plx=20.715
            self.primary=(key=='A33')
            self.sigma=(1.6 if self.primary else 1.30)
        else:
            self.k,self.a,p,self.plx,self.sigma=external
            self.primary=self.k.startswith('a')
        CONFIG[code]=(self.k,'','')
        a=self.a
        self.p=p[a.pdim1:]
        if 'formal'in form:self.sigma=1.
        if 'large'in form:self.sigma*=1.5
        prior={4:(self.plx,.50),5:(0.,.55)}if 'tied'in form else None
        z=ELocal(a,p,self.sigma,prior,extra)
        self.c=z;self.n=z.n
        self.met=Spectrum(z,form,nj)
        self.L=a.r
        self.ref=p[:4]
        self.t=z.t;self.U=z.U
        self.Rlin=z.avg((a.A[:,:4]@self.ref)*a.scale)
        self.Rcurve=z.R-self.Rlin
        start,stop=a.curve
        self.Bcurve=z.avg(a.S[:,start:stop]@self.p[start:stop])-self.L*self.Rcurve
        self.X=np.column_stack((z.U,z.U*z.t[:,None]))
        self.err=np.max(abs(self.X@self.ref-self.Rlin))
        self.mlim=(100.,1500.)if self.primary else (40.,300.)
        if 'widemass'in form:self.mlim=(80.,2300.)if self.primary else (25.,900.)
        if 'calmass'in form:self.mlim=(350.,810.)if self.primary else (60.,220.)
        self.plim=(1.5,2000.)
    def energy(self,s):
        return self.c.initial+np.sum(s*(self.c.f+.5*s@self.c.K),axis=1)
    def diagnostics(self):
        c=self.c
        print(self.code,self.a.r,c.n,c.b,c.err,self.ref,self.err,'C',np.max(abs(self.Rcurve)),c.dt,c.du,
              self.a.chi@c.W/(len(c.W)*(self.a.m-3)),flush=True)
        print(self.p[:10],np.sqrt(np.diag(c.inv))[:9],flush=True)

