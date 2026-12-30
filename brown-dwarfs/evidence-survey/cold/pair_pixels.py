"""Absolute two-component astrometry directly from 1D Gaia windows.

The primary's motion carries position, proper motion, common parallax
and one chromatic coefficient. The relative motion is separate. At no
point import the catalogued AL centroids into the image likelihood.
Eliminate a level and optionally slope for each CCD. Profile the
amplitude with an optional weak normal regularizer on each strip.
"""
from pair_shape import *
from scipy.optimize import least_squares
from scipy.special import digamma
def basis(q):
    return np.column_stack([q.U,q.U*q.t[:,None],q.pf,q.cf])
def rough(q,S,D):
    # Fit the centre of the window as a starting value only, then
    # locate the nearest central peak. Correct some of the light shift
    # when the separation is small. No published centroid enters.
    p=q.ref+5.5*q.width
    x=np.linalg.lstsq(S,p,rcond=None)[0]
    for i in range(4):
        g=(S@x-q.ref)/q.width
        pos=np.arange(12.)
        Y=q.y-np.median(q.y,axis=1)[:,None]
        keep=abs(pos[None,:]-g[:,None])<(4.1 if not i else 2.7)
        peak=np.argmax(np.where(keep,Y,-np.inf),axis=1)
        strength=np.maximum(0.,Y-30.)*(abs(pos[None,:]-peak[:,None])<=1)
        delta=D*np.exp(-.25*(D/51.)**2)*(.18 if q.key=='w22'else .4)
        b=(strength@pos)/np.maximum(.001,strength.sum(1))
        z=q.ref+b*q.width-delta
        x=least_squares(lambda a:S@a-z,x,loss='soft_l1',f_scale=20.).x
    return x
def profiles(x,w,b):
    z=1.+x*x/(2.*b*w*w)
    f,d=profile(x,w,b)
    dw=f*(x*x/(w*w*z)-1.)/w
    db=f*(digamma(b)-digamma(b-.5)-.5/b-np.log(z)+(z-1.)/z)
    return f,d,dw,db
class Pixels:
    def __init__(self,key,model,folder='pairFlag'):
        self.k=key;self.model=model
        q=self.input(key)
        use=q.flag==0.
        if 'single' in model:use|=q.flag==64
        if 'even'in model:use&=(q.j%2==0)
        if 'odd'in model:use&=(q.j%2==1)
        if 'omit0'in model:use&=q.ordinal>0
        if 'agis'in model:use&=q.level>=2
        if 'clean'in model:use&=q.level==3
        if 'origin'in model.split('_'):
            from window_origin import consistent
            use&=consistent(q)
        use&=self.select(q)
        self.q=q=mask(q,use)
        assert np.max(q.y)<self.max_count
        self.grid=np.arange(12)[None,:]
        self.x=basis(q)
        # E0,N0,muE,muN,parallax,chromaticity of B, then C-B,
        # with a choice of linear or curved long motions.
        self.rel=np.c_[q.U,q.U*q.t[:,None]]
        self.tags=['BE','BN','muE','muN','parallax','color','E','N','vE','vN']
        self.S=np.c_[self.x,np.zeros_like(self.rel)]
        self.R=np.c_[np.zeros_like(self.x),self.rel]
        if 'curve'in model:
            d=.5*q.U*q.t[:,None]**2
            self.S=np.c_[self.S,d,np.zeros_like(d)]
            self.R=np.c_[self.R,np.zeros_like(d),d]
            self.tags+=['baE','baN','aE','aN']
        self.n0=len(self.tags)
        # Allow the shape and flux ratio to be measured from the same
        # pixels. The optional optical skew shifts the photocentre of
        # the fitted profile, and is not used as extra data.
        self.tags+=['ratio','width','beta']
        self.shift=np.ones((len(q.i),1))
        self.shape=[np.ones(len(q.i))]
        if 'field'in model:
            self.shape.append(q.fov-1.5)
            self.tags+=['widFov']
        if 'strip'in model:
            for k in np.unique(q.j)[1:]:
                self.shape.append((q.j==k).astype(float))
                self.tags+=['wid'+str(int(k))]
        if 'skew'in model:self.tags+=['skew']
        if 'colorpair'in model:self.tags+=['widC']
        self.shape=np.array(self.shape).T
        self.bg=design('flat'not in model)
        self.noise=np.sqrt(variance(q,model))
        self.weight=np.ones(len(q.i))
        self.flux=1100.
        self.sigma=1.e6 if 'free'in model else (120. if 'tight'in model else 260.)
        if key=='w22':
            self.flux=1820.;self.sigma=1.e6 if 'free'in model else (210. if 'tight'in model else 460.)
            folder='j2Grid'
        self.init(folder)
        self.project()
    max_count=5000.
    def input(self,key):return get(key)
    def select(self,q):return np.ones(len(q.i),bool)
    def init(self,folder):
        k=self.k
        name='j2'if k=='w22'else 'main'
        tab=rd(WIN/folder/f'blind_{k}_{name}.csv')
        t=next(r for r in tab if r['sample']=='robust'and r['dim']=='4')
        rel=np.array([float(t[k])for k in ('E','N','pmE','pmN')])
        base=rough(self.q,self.x,self.rel@rel)
        self.p0=np.r_[base,rel,np.zeros(self.n0-10),.76,.77,6.,np.zeros(len(self.tags)-self.n0-3)]
        self.lo=np.r_[np.full(self.n0,-np.inf),.4,.48,1.25,np.full(len(self.tags)-self.n0-3,-.10)]
        self.hi=np.r_[np.full(self.n0,np.inf),1.20,1.12,30.,np.full(len(self.tags)-self.n0-3,.10)]
        if k=='w22':
            self.p0[self.n0]=.23;self.lo[self.n0]=.02;self.hi[self.n0]=.8
        if 'locked'in self.model:
            self.lo[self.n0]=self.p0[self.n0]-1.e-6;self.hi[self.n0]=self.p0[self.n0]+1.e-6
    def project(self):
        M=self.bg[None,:,:]/self.noise[:,:,None]
        basis=np.linalg.qr(M,mode='complete')[0][:,:,M.shape[2]:]
        self.H=basis/self.noise[:,:,None]
        y=np.einsum('njk,nj->nk',self.H,self.q.y)
        self.data=np.column_stack([y,np.full(len(y),self.flux/self.sigma)])
        self.nw=self.data.shape[1]
        self.prev=None
    def scene(self,p,override=None):
        q=self.q
        if override is None:
            B=self.S@p[:self.n0]
            D=self.R@p[:self.n0]
        else:B,D=override
        f,w,b=p[self.n0:self.n0+3]
        w0=w+self.shape[:,1:]@p[self.n0+3:self.n0+2+self.shape.shape[1]]
        w0=w0[:,None]
        w1=w0+(p[-1]if 'colorpair'in self.model else 0.)
        x=self.grid-((B-q.ref)/q.width)[:,None]
        z=x-(D/q.width)[:,None]
        y,j,h,m=profiles(x,w0,b)
        u,g,t,n=profiles(z,w1,b)
        if 'skew'in self.model:
            a=p[self.tags.index('skew')]
            t0=np.tanh(x/2.);t1=np.tanh(z/2.)
            wgt0=1.+a*t0;wgt1=1.+a*t1
            ds=y*t0+f*u*t1
            j=j*wgt0-.5*a*(1.-t0*t0)*y
            g=g*wgt1-.5*a*(1.-t1*t1)*u
            y*=wgt0;u*=wgt1;h*=wgt0;t*=wgt1;m*=wgt0;n*=wgt1
        obj=y+f*u
        der=np.stack([(j+f*g)/q.width[:,None],f*g/q.width[:,None],u,h+f*t,m+f*n],axis=-1)
        extra=[]
        if 'skew'in self.model:extra.append(ds)
        if 'colorpair'in self.model:extra.append(f*t)
        if extra:der=np.concatenate([der,np.stack(extra,axis=2)],axis=-1)
        return obj,der
    def projection(self,v):
        return np.einsum('njk,nj->nk',self.H,v)
    def system(self,p,override=None):
        obj,der=self.scene(p,override)
        A=np.column_stack([self.projection(obj),np.full(len(obj),1./self.sigma)])
        d=np.zeros((len(obj),self.nw,der.shape[-1]))
        d[:,:-1]=np.einsum('njk,nji->nki',self.H,der)
        v=np.sum(A*A,axis=1)
        f=np.sum(self.data*A,axis=1)/v
        residual=self.data-f[:,None]*A
        tmp=np.einsum('nki,nk->ni',d,self.data-2.*f[:,None]*A)/v[:,None]
        J=-f[:,None,None]*d-tmp[:,None,:]*A[:,:,None]
        full=np.concatenate([J[:,:,:1]*self.S[:,None,:]+J[:,:,1:2]*self.R[:,None,:],J[:,:,2:5],
                   J[:,:,3:4]*self.shape[:,None,1:],J[:,:,5:]],axis=2)
        assert full.shape[2]==len(self.tags)
        return residual,full,J[:,:,:2],f
    def calc(self,p):
        if self.prev is None or not np.array_equal(self.prev,p):
            r,j,d,a=self.system(p)
            self.value=(r*self.weight[:,None]).ravel()
            self.jac=(j*self.weight[:,None,None]).reshape((-1,len(p)))
            self.prev=p.copy()
        return self.value,self.jac
    def verify(self,x):
        r,j=self.calc(x)
        delta=0.
        for i in range(len(x)):
            h=1.e-5 if i<self.n0 else 2.e-6
            v=np.zeros_like(x);v[i]=h
            du=(self.calc(x+v)[0]-self.calc(x-v)[0])/(2.*h)
            delta=max(delta,np.max(np.abs(du-j[:,i]))/max(.1,np.max(abs(du))))
        assert delta<2.e-5,delta
        return delta
    def fit(self):
        q=self.q
        x0=self.p0
        for i in range(4):
            sol=least_squares(lambda p:self.calc(p)[0],x0,jac=lambda p:self.calc(p)[1],
                  bounds=(self.lo,self.hi),x_scale='jac',max_nfev=120,loss='linear'if i else 'soft_l1',
                  f_scale=3.,ftol=3.e-10)
            x0=sol.x
            if i==3:break
            r,dx,d,f=self.system(x0)
            if i==0 and 'equal'not in self.model and 'frozen'not in self.model:
                # Fix the weights from a smooth profile, avoiding the
                # downward noise bias of weighting by the measured value.
                obj,_=self.scene(x0)
                bg=np.median(q.y-obj*f[:,None],axis=1)
                self.noise=np.sqrt(25.+np.maximum(bg,0.)[:,None]+obj*np.maximum(f[:,None],0.))
                self.project()
            self.weight=np.ones(len(f))
            if 'plain'not in self.model:
                v=np.sqrt(np.sum(r*r,axis=1)/max(self.nw-1,1))
                self.weight=np.minimum(1.,1.65/np.maximum(1.e-4,v))
            self.prev=None
        assert sol.success,sol.message
        return sol.x
def execute(tag,k,model):
    dest=WIN/tag;dest.mkdir(exist_ok=True)
    a=Pixels(k,model)
    p=a.fit()
    err=a.verify(p)
    r,J,j,f=a.system(p)
    q=a.q
    raw=a.calc(p)[0];dv=a.calc(p)[1]
    matrix=dv.T@dv
    ff=np.linalg.inv(matrix)
    scores=np.add.reduceat((raw[:,None]*dv).reshape(len(q.i),a.nw,-1).sum(1),q.first,axis=0)
    V=ff@(scores.T@scores)@ff
    fit=dict(model=model,key=k,n=q.n,nccd=len(f),chi=raw@raw,nfree=len(p),
        dof=(a.nw-1)*len(f)-len(p),minweight=min(a.weight),down=sum(a.weight<.999),
        qr=err,flux=np.median(f),rms=np.sqrt(np.mean(raw*raw)),cond=np.linalg.cond(matrix))
    for i,name in enumerate(a.tags):
        fit[name]=p[i];fit['e_'+name]=np.sqrt(V[i,i]);fit['normal_'+name]=np.sqrt(ff[i,i]);fit['start_'+name]=a.p0[i]
    fit.update(sep=np.hypot(*p[6:8]),pa=np.degrees(np.arctan2(*p[6:8]))%360.)
    out=[]
    for i,t in enumerate(q.ids):
        pick=q.i==i
        m=(j[pick]*a.weight[pick,None,None]).reshape((-1,2))
        v=(r[pick]*a.weight[pick,None]).ravel()
        K=m.T@m;b=m.T@v
        sol=-np.linalg.solve(K,b);H=np.linalg.inv(K)
        center=q.first[i]
        z=dict(model=model,ordinal=int(q.ordinal[center]),tid=t,level=int(q.level[center]),n=sum(pick),
           t=q.t[pick].mean(),u=q.U[pick,0].mean(),v=q.U[pick,1].mean(),dx=sol[0],dsep=sol[1],
           ex=np.sqrt(H[0,0]),ed=np.sqrt(H[1,1]),corr=H[0,1]/np.sqrt(H[0,0]*H[1,1]),
           base=(a.S[pick]@p[:a.n0]).mean(),D=(a.R[pick]@p[:a.n0]).mean(),chi=v@v,gain=-sol@b,flux=np.median(f[pick]))
        out.append(z)
    print([(t,round(v,4),round(fit['e_'+t],3))for v,t in zip(p,a.tags)],flush=True)
    print(fit['rms'],fit['down'],fit['qr'],fit['sep'],fit['pa'],flush=True)
    save(dest/f'estimate_{k}_{model}.csv',[fit])
    save(dest/f'visitfit_{k}_{model}.csv',out)
    np.savez_compressed(dest/f'linear_{k}_{model}.npz',p=p,dS=a.S,dR=a.R,
                   noise=a.noise,weight=a.weight,ord=q.ordinal,ids=q.ids,res=r,j=J,d=j,tags=a.tags)
if __name__=='__main__':
    tag,key,models=sys.argv[1:4]
    execute(tag,key,models.split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))])
