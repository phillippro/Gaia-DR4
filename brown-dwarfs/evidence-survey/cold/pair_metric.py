"""Conditional image score for perturbations of G 124-62 B and C.

Retain the full cross-information of absolute B, relative C-B and the
optical model. Integrate calibration and sky-plane nuisance parameters
using the local quadratic log likelihood. Check it against the direct
intensity model, including reoptimization where requested.
"""
from pair_pixels import Pixels,WIN
from ao_switch import *
from scipy.optimize import least_squares,minimize
from scipy.linalg import block_diag
from types import SimpleNamespace

def load_pixels(model):
    path='fitPix' if model in ('main','curve','field_strip')else 'fitExtra'
    if 'origin'in model.split('_'):path='ab02'
    a=Pixels('w02',model)
    with np.load(WIN/path/f'linear_w02_{model}.npz')as u:
        a.noise=u['noise'];a.weight=u['weight'];a.project()
        p=u['p']
        assert np.array_equal(a.q.ids,u['ids'])
        assert list(u['tags'])==a.tags
        r,J,d,_=a.system(p)
        for key,val in [('res',r),('j',J),('d',d)]:
            assert np.max(abs(val-u[key]))<1.e-7
    return a,p

class Local:
    """Compute per-strip score derivatives before summing across visits."""
    def __init__(self,a,p,noise=1.2,prior='A'):
        self.a=a;self.p=p;self.q=q=a.q
        self.s=a.S@p[:a.n0];self.r=a.R@p[:a.n0]
        n=q.n;m=len(q.i)
        self.n=n;self.sig=noise
        self.par=np.r_[np.arange(6),np.arange(a.n0,len(p))]
        assert a.n0>=10 and len(p)==len(a.tags)
        if 'locked'in a.model:self.par=self.par[self.par!=10]
        # A single-field fit has only one width intercept. Its FOV
        # contrast is an exact scalar multiple of that intercept.
        if len(np.unique(q.fov))==1 and 'wfov'in a.tags:
            self.par=self.par[self.par!=a.tags.index('wfov')]
        self.b=len(self.par)
        self.u=2*n+self.b
        P=self.par[6:];self.ps=P
        self.row=G=np.zeros((m,2+len(P),self.u))
        G[:,0,:6]=a.S[:,:6]
        G[:,2:,6:self.b]=np.eye(len(P))
        G[np.arange(m),0,self.b+q.i]=1.
        G[np.arange(m),1,self.b+n+q.i]=1.
        self.W=a.weight**2/noise**2
        self.pp=prior if isinstance(prior,dict) else (prior_a() if prior!='flat'else None)
        self.d=np.zeros(self.b);self.h=np.zeros(self.b)
        if prior!='flat':
            self.d[4]=p[4]-self.pp['parallax']
            self.h[4]=1./np.hypot(self.pp['error'],.20)
            self.d[5]=p[5]
            self.h[5]=1./.40
        # Interpolate the relative ephemeris at the actual visit time,
        # subtract the fiducial linear orbit at that same direction.
        ave=lambda x:np.add.reduceat(x,q.first,axis=0)/np.bincount(q.i)
        self.t=ave(q.t);self.U=np.stack([ave(v)for v in q.U.T]).T
        self.R=ave(self.r)
        self.dt=np.max(abs(q.t-self.t[q.i]))*Y*86400.
        self.du=np.max(abs(q.U-self.U[q.i]))
        self.initial=self.exact(np.zeros(self.u))[0]
    def gradient(self,x):
        p=self.p.copy();p[self.ps]+=x[2:]
        r,J,d,_=self.a.system(p,(self.s+x[0],self.r+x[1]))
        A=np.concatenate([d,J[:,:,self.ps]],axis=2)
        return np.einsum('ijk,ij->ik',A,r),A
    def curvature(self,gn=False):
        G=self.row;steps=np.r_[np.full(2,2.e-4),np.full(len(self.ps),2.e-6)]
        g,J=self.gradient(steps*0.)
        if gn:H=J.transpose(0,2,1)@J
        else:
            H=np.stack([(self.gradient(v)[0]-self.gradient(-v)[0])/(2.*np.max(v))for v in np.diag(steps)],axis=2)
        self.asym=np.max(abs(H-H.transpose(0,2,1)))/max(1.,np.max(abs(H)))
        H=.5*(H+H.transpose(0,2,1))
        b=self.b
        K=G.transpose(0,2,1)@(H@G)
        K=np.sum(K*self.W[:,None,None],axis=0)
        f=np.einsum('ij,ijk,i->k',g,G,self.W)
        f[:b]+=self.h**2*self.d
        K[:b,:b]+=np.diag(self.h**2)
        self.K=K;self.f=f
        self.inv=np.linalg.inv(K[:b,:b])
        assert min(np.linalg.eigvalsh(K[:b,:b]))>0.
        self.M=self.inv@K[:b,b:]
        self.mu=-self.inv@f[:b]
        self.H=K[b:,b:]-K[b:,:b]@self.M
        self.F=f[b:]+K[b:,:b]@self.mu
        self.H=.5*(self.H+self.H.T)
        self.val0=.5*self.mu@f[:b]
        return self
    def exact(self,v):
        a=self.a;p=self.p.copy();b=self.b
        p[self.par]+=v[:b]
        B=a.S@p[:a.n0]+v[b+self.q.i];D=self.r+v[b+self.n+self.q.i]
        r,J,d,_=a.system(p,(B,D))
        R=r*self.W[:,None]
        h=(self.d+v[:b])*self.h
        E=.5*(np.sum(r*R)+h@h)
        g=np.einsum('ij,ijk->k',R,J[:,:,self.par])+self.h*h
        x=np.add.reduceat(np.einsum('ij,ijk->ik',R,d),self.q.first,axis=0).T
        return E,np.r_[g,x.ravel()]
    def delta(self,x):
        return x@self.F+.5*x@self.H@x
    def nonlinear(self,x,refit=True):
        v=self.mu-self.M@x
        z=self.exact(np.r_[v,x])[0]-self.initial
        if not refit:return z,z,0.
        B=np.linalg.cholesky(self.inv)
        def func(t):
            a,h=self.exact(np.r_[v+B@t,x])
            return a-self.initial,B.T@h[:len(t)]
        s=minimize(func,v*0.,method='BFGS',jac=True,options={'gtol':1.e-5,'maxiter':30})
        assert np.max(abs(s.jac))<.02,(s.message,s.jac)
        return z,s.fun,np.max(abs(s.jac))
    def summary(self):
        vals=np.linalg.eigvalsh(self.H)
        c=self.H[:self.n,:self.n]
        e=np.linalg.eigvalsh(c)
        return dict(n=self.n,m=self.b,smin=vals.min(),smax=vals.max(),nneg=sum(vals< -1.e-7),
                bneg=sum(e< -1.e-7),bmin=min(e),maxbias=np.abs(self.F).max(),minx=np.min(self.a.weight),
                tdiff=self.dt,dpos=self.du,asym=self.asym,base=self.initial,lnlift=-self.val0)
    def reference(self):
        return self.R
    def project(self,v):
        return np.sum(v*self.U[None],axis=2)

def run(path,model):
    d=WIN/path;d.mkdir(exist_ok=True)
    a,p=load_pixels(model);out=[];fit=[]
    for gn in (False,True):
        c=Local(a,p).curvature(gn)
        info=dict(model=model,gn=int(gn),**c.summary())
        err=max(abs(c.f-c.exact(np.zeros(c.u))[1]))
        assert err<1.e-5 and c.asym<1.e-6
        info['grad']=err
        print(info,flush=True)
        out.append(info)
        rng=np.random.default_rng(32589)
        for rep in range(12):
            d0=rng.normal(size=(2,c.n))
            d0[0]-=.5*d0[1]
            for size in [0.,.5,1.,2.,4.,8.,12.]:
                if not size and rep>0:continue
                x=size*d0.ravel()
                dz=c.delta(x)+c.val0
                fitted=rep<2
                z,e,err=c.nonlinear(x,fitted)
                fit.append(dict(model=model,gn=int(gn),rep=rep,scale=size,grid=dz,taylor=z,refit=int(fitted),actual=e,
                                 discrepancy=e-dz,fiterr=err))
    save(d/f'curvature_{model}.csv',out)
    save(d/f'distance_{model}.csv',fit)
if __name__=='__main__':
    tag,models=sys.argv[1:3]
    run(tag,models.split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))])

