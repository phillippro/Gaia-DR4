"""Track two images with an independently calibrated line profile.

Analytically eliminate each CCD's level, tilt and normalization. In
the shape experiment, additionally fit an independent translation
on every CCD. All calibrated signals are predictions in the native
sample coordinates of that CCD. No Gaia centroid enters the fit.
"""
from psf_train import *
from scipy.optimize import least_squares
from math import factorial

def D(t,U,n):
    return np.column_stack([U*t[:,None]**i/factorial(i)for i in range(n)])if n else np.zeros((len(t),0))
def props(c):
    return dict(A33=(-26.,46.,-16.,-11.,.65),B33=(24.,56.,18.,6.,.95),A34=(147.,-50.,-.6,-7.,.015))[c]
def unit(U):
    a=np.radians(U)
    return np.c_[np.sin(a),np.cos(a)]
def subset(u,code):
    if isinstance(code,np.ndarray):
        assert code.dtype==bool and code.shape==u.ids.shape
        return code
    a=u.Z;ix=a[:,3];f=a[:,1]
    t=a[:,4]/Y-7.5
    k=code
    if not k or k=='full':return np.ones(len(a),bool)
    if k=='low':return ix<6
    if k=='high':return ix>=6
    if k=='fov1':return f==1
    if k=='fov2':return f==2
    v=np.unique(u.ids,return_inverse=True)[1]
    if k=='odd':return v%2==1
    if k=='even':return v%2==0
    if k.startswith('drop'):return np.minimum(3,v*4//(1+max(v)))!=int(k[-1])
    if k.startswith('skip'):return v%4!=int(k[-1])
    raise ValueError(k)

class Shape:
    def __init__(self,u,model,mask=None):
        self.u=u
        self.code=u.code
        self.model=model
        self.part=m=model.split('_')
        mask=np.ones(len(u.loc),bool)if mask is None else mask
        self.sel=mask
        self.y=u.y[mask];self.profile=u.profile[mask]
        self.Z=Z=u.Z[mask]
        self.ids=u.ids[mask]
        self.w=u.w[mask]
        self.ref=u.loc[mask]
        self.n,self.m=self.y.shape
        self.grid=u.grid
        self.T=self.Z[:,4]/Y-7.5
        self.U=unit(Z[:,5]);self.scale=Z[:,7]
        Q=np.linalg.qr(u.design[None]*self.w[:,:,None],mode='complete')[0][:,:,2:]
        self.H=Q*self.w[:,:,None]
        self.P=np.einsum('ij,ijk->ik',self.y,self.H)
        self.pdim={'single':0,'fixed':1,'linear':2,'arc':3,'jerk':4,'snap':5}
        self.order=self.pdim[m[0]]
        self.A=D(self.T,self.U,self.order)/self.scale[:,None]
        self.f=2*self.order
        x=np.ones((self.n,1))
        if 'lock'in m:x=x[:,:0]
        if 'drift'in m:x=np.c_[x,self.T/3.,(self.T/3.)**2]
        if 'det'in m:
            x=np.c_[x,Z[:,1]-1.5]
            for j in np.unique(Z[:,3])[1:]:x=np.c_[x,(Z[:,3]==j).astype(float)]
            for j in np.unique(Z[:,2])[1:]:x=np.c_[x,(Z[:,2]==j).astype(float)]
        if 'angle'in m:
            unit2=np.c_[np.cos(2.*np.radians(Z[:,5])),np.sin(2.*np.radians(Z[:,5]))]
            x=np.c_[x,D(self.T/2.,unit2,3)]
        self.X=x
        self.k=self.f+int(self.f>0)
        self.num=self.k+x.shape[1]
        self.cut={'A33':2.5,'B33':1.4,'A34':3.5}[self.code]
        if 'plain'in m:self.cut=1.e6
        p0=np.zeros(self.num)
        lo=np.full_like(p0,-.22);hi=np.full_like(p0,.22)
        if self.f:
            a,b,c,d,ratio=getattr(u,'shape_seed',props(self.code))
            p0[:min(self.f,4)]=[a,b,c,d][:min(self.f,4)]
            p0[self.f]=np.log(ratio)
            lo[:self.f]=-350.;hi[:self.f]=350.
            lo[self.f]=np.log(.002 if self.code=='A34'else .08);hi[self.f]=np.log(6.)
            if 'reverse'in m:p0[:self.f]*=-1.
            if 'twin'in m:
                lo[self.f]=-1.e-7;hi[self.f]=1.e-7;p0[self.f]=0.
            if 'far'in m:
                p0[:2]*=1.6;p0[self.f]=np.log(.20)
            if 'uscoin'in m:
                p0[:2]*=.32;p0[self.f]=np.log(.22)
                if self.f>=4:p0[2:4]=0.
        self.bounds=lo,hi;self.start=p0
        self.resets=0
    def parameters(self,p):
        if self.f:
            d=self.A@p[:self.f]
            r=1./(1.+np.exp(-p[self.f]))
        else:d=np.zeros(self.n);r=0.
        return d,r,self.X@p[self.k:]
    def template(self,pos,d,r,w,full=True):
        k=np.exp(-w[:,None])
        X=(self.grid-pos[:,None]+r*d[:,None])*k
        a,da=spline_eval(self.profile,X)
        if r:
            Y=X-d[:,None]*k;b,db=spline_eval(self.profile,Y)
            P=(1.-r)*a+r*b
            H=-((1.-r)*da+r*db)*k
            if not full:return P,H
            f=r*(1.-r)
            return P,H,f*(da-db)*k,f*(b-a-d[:,None]*H),-((1.-r)*da*X+r*db*Y)
        if not full:return a,-da*k
        return a,-da*k,a*0.,a*0.,-da*X
    def reduce(self,psi):
        H=self.H
        k=lambda a:np.einsum('ij,ijk->ik',a,H)
        X=k(psi[0])
        V=np.maximum(1.e-12,np.sum(X**2,axis=1))
        coef=np.sum(X*self.P,axis=1)/V
        y=self.P-coef[:,None]*X
        def deriv(z):
            h=k(z)
            s=np.sum((coef[:,None]*X-y)*h,axis=1)/V
            return X*s[:,None]-coef[:,None]*h
        return y,coef,V,[deriv(z)for z in psi[1:]]
    def center(self,d,r,w,maxiter=10):
        pos=self.ref.copy()
        for i in range(maxiter):
            y,c,v,(h,)=self.reduce(self.template(pos,d,r,w,False))
            step=-np.sum(y*h,axis=1)/np.maximum(np.sum(h*h,axis=1),1.e-10)
            pos=np.clip(pos+.91*np.clip(step,-.45,.45),self.ref-1.9,self.ref+1.9)
            if np.quantile(abs(step),.98)<1.e-5:break
        return pos
    def projection(self,p):
        d,r,w=self.parameters(p)
        pos=self.center(d,r,w)
        y,c,v,(h,j,g,q)=self.reduce(self.template(pos,d,r,w))
        self.pos=pos;self.dx=d;self.r=r;self.win=w
        self.raw=y;self.amp=c;self.norm=v
        a=np.maximum(np.sum(h*h,axis=1),1.e-12)
        # Gauss-Newton projection for the profiled centre.
        self.laststep=np.sum(y*h,axis=1)/a
        def project(d):return d-h*(np.sum(d*h,axis=1)/a)[:,None]
        H=project(j)[:,:,None]*self.A[:,None,:]
        if self.f:H=np.concatenate([H,project(g)[:,:,None]],axis=2)
        J=np.concatenate([H,project(q)[:,:,None]*self.X[:,None,:]],axis=2)
        return y,J
    def loss(self,y):
        v=np.sum(y*y,axis=1)
        scale=(self.m-3.)*self.cut**2
        z=v/scale
        f=np.sqrt(np.log1p(z)/np.maximum(z,1.e-15))
        return f,scale*np.log1p(z),v
    def residual(self,p):
        y,J=self.projection(p)
        a,s,v=self.loss(y)
        # One robust loss per CCD. Different CCDs from a visit are
        # always held out together for the time-split experiment.
        w=1./(1.+v/((self.m-3.)*self.cut**2))
        b=(w/np.maximum(a,1.e-12)-a)/np.maximum(v,1.e-12)
        self.Jraw=J;self.y0=y
        self.J=J*a[:,None,None]+y[:,:,None]*b[:,None,None]*np.einsum('ij,ijk->ik',y,J)[:,None,:]
        self.score=s;self.chi=v;self.fix=p
        return (a[:,None]*y).ravel()
    def jac(self,p):
        if not np.array_equal(p,self.fix):self.residual(p)
        return self.J.reshape(-1,len(p))
    def verify(self,p):
        self.residual(p)
        # Directly reproduce the profiled detector score at fixed
        # centres and shape using a three-column linear solution.
        X=self.template(self.pos,self.dx,self.r,self.win)[0]
        e=0.
        for j in range(0,self.n,max(1,self.n//7)):
            M=np.c_[self.u.design,X[j]]*self.w[j,:,None]
            y=self.y[j]*self.w[j]
            a=np.linalg.lstsq(M,y,rcond=None)[0]
            e=max(e,abs(sum((y-M@a)**2)-self.chi[j]))
        # Check the template derivatives at fixed position separately
        # from the free translations.
        err=0.
        x=[self.pos,self.dx,self.r,self.win]
        psi=self.template(*x)
        if self.f:
            for i in range(4):
                d=1. if i!=2 else self.r*(1.-self.r)
                # At the endpoints an extrapolated template is held
                # flat. A difference which straddles that kink is not
                # a derivative. Shrink the step only at an endpoint.
                for s in (1.e-6,1.e-7,1.e-8,1.e-9):
                    left=x.copy();right=x.copy()
                    left[i]=x[i]+s*d;right[i]=x[i]-s*d
                    dd=(self.template(*left)[0]-self.template(*right)[0])/(2.*s)
                    delta=abs(dd-psi[i+1])
                    if delta.max()<2.e-5:break
                    w=np.exp(-self.win[:,None]);N=self.profile.shape[1]
                    arg=(self.grid-self.pos[:,None]+self.r*self.dx[:,None])*w
                    edge=lambda t:np.minimum(abs(3.*t+N//2-1.),abs(3.*t+N//2-(N-2.-1.e-9)))
                    nearest=np.minimum(edge(arg),edge(arg-self.dx[:,None]*w))
                    affected=delta>=2.e-5
                    assert np.max(nearest[affected])<100.*s,(s,np.max(nearest[affected]),delta.max())
                    print('checking spline edge',i,s,affected.sum(),delta.max(),flush=True)
                err=max(err,delta.max())
        assert e<1.e-5 and err<2.e-5,(e,err)
        return e,err
    def fit(self,start=None):
        p=self.start if start is None else start
        if len(p):
            s=least_squares(self.residual,p,self.jac,bounds=self.bounds,ftol=2.e-8,xtol=1.e-8,
                              gtol=1.e-7,max_nfev=110,x_scale='jac')
            self.niter=s.nfev;self.status=s.status;p=s.x
        else:self.niter=0;self.status=1
        self.residual(p)
        return p
def metrics(T,p):
    info=dict(n=len(T.ids),visits=len(np.unique(T.ids)),loss=sum(T.score),chi=sum(T.chi),bad=sum(T.amp<=0.),
              score=np.sqrt(np.median(T.chi/(T.m-3.))),p95=np.quantile(abs(T.laststep),.95),fail=np.mean(abs(T.laststep)>.03))
    for name,mask in [('early',T.T<0.),('late',T.T>=0.),('first',T.Z[:,1]==1),('second',T.Z[:,1]==2)]:
        info[name]=sum(T.score[mask])
        info[name+'_n']=sum(mask)
    return info
def describe(T,p):
    out=dict(iter=T.niter,status=T.status,ratio=np.exp(p[T.f])if T.f else 0.,
        w=np.exp(p[T.k])if T.X.shape[1]else 1.,order=T.order)
    tag='E N vE vN aE aN jE jN sE sN'.split()
    for j,k in enumerate(tag):out[k]=(p[j]if j<T.f else '')
    for v,label in [(-2.4,'early'),(0.,'mid'),(2.4,'late')]:
        if T.f:
            a=sum(p[2*i:2*i+2]*v**i/factorial(i)for i in range(T.order))
            sep=np.hypot(*a);ang=np.degrees(np.arctan2(*a))%360.
        else:sep=ang=''
        out['pa_'+label]=ang;out['sep_'+label]=sep
    return out
def execute(tag,trained,key,method,mod,train):
    u=load(trained,key,method)
    use=subset(u,train)
    T=Shape(u,mod,use)
    p=T.fit()
    fit=describe(T,p)
    e,g=T.verify(p)
    lab=dict(tag=tag,source=trained,code=key,method=method,model=mod,train=train,verify=e,gradient=g,**fit)
    out=[dict(**lab,sample='fit',**metrics(T,p))]
    print(key,mod,train,fit,flush=True)
    if not use.all():
        test=Shape(u,mod,~use)
        assert test.num==T.num
        test.residual(p)
        out.append(dict(**lab,sample='test',**metrics(test,p)))
    folder=WIN/tag;folder.mkdir(exist_ok=True)
    stem=f'{key}_{method}_{mod}_{train}'
    save(folder/f'fit_{stem}.csv',out)
    if train=='full':
        np.savez_compressed(folder/f'pars_{stem}.npz',p=p,score=T.score,pos=T.pos,dx=T.dx,flux=T.amp,chi=T.chi,tid=T.ids)
if __name__=='__main__':
    tag,source,codes,methods,models,train=sys.argv[1:7]
    a=list(product(codes.split(','),methods.split(','),models.split(','),train.split(',')))
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    execute(tag,source,*a[i])

