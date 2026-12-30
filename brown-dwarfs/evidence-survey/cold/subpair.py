"""Direct tests of a rotating double versus one point of light.

The astrometric coordinates are a free midpoint and a relative vector.
For this discovery stage use powers of time and let the midpoint have
low-order curvature as well. Try different starting orientations, camera
models, detector subsets and subsets of epochs. Do not constrain against
the solution of the single-star centroid pipeline.
"""
from pair_pixels import *
from scipy.optimize import least_squares

def initial_width(key,only=None):
    a=rd(WIN/'widthMain'/f'width_{key}_field.csv')
    if only is not None:a=[r for r in a if int(r['tid'])in only]
    conv=lambda k:np.array([float(r[k])for r in a])
    t=conv('t');w=conv('width')
    Q=np.column_stack([conv('u'),conv('v')]);V=np.column_stack([Q,Q*t[:,None]])
    sigma=np.hypot(.015,conv('err'))
    def scores(y):
        a=np.atleast_2d(y)
        wp=np.sqrt(a[:,4:5]**2+.40*(a[:,:4]@V.T/59.)**2)
        return np.sum(np.log1p(((wp-w[None,:])/sigma[None,:])**2),axis=1)
    opt=differential_evolution(lambda x:scores(x.T),[(-110.,110.)]*2+[(-45.,45.)]*2+[(.72,.90)],
         vectorized=True,updating='deferred',seed=4336,tol=1.e-7,popsize=12,polish=False,maxiter=140)
    return opt.x[:4]*(1. if opt.x[1]>=0 else -1.)
def size_polynomial(model):
    return next((j for j,k in enumerate(['mono','static','line','arc','jerk','snap'])if k in model.split('_')),3)
def unit(q,model):
    step=np.unique(q.ordinal,return_inverse=True)[1]
    names=model.split('_');pick=np.ones(len(q.i),bool)
    for i in range(5):
        if ('hold'+str(i)) in names:pick&=step*5//(max(step)+1)!=i
    if 'trainA'in names:pick&=step%2==0
    if 'trainB'in names:pick&=step%2==1
    if 'first'in names:pick&=q.j<=4
    if 'last'in names:pick&=q.j>=5
    if 'fov1'in names:pick&=q.fov==1
    if 'fov2'in names:pick&=q.fov==2
    if 'clip'in names:pick&=np.max(q.y,axis=1)<4500.
    return pick
def polynomial(q,m):
    a=[];t=[]
    for i in range(m):
        a.append(q.U*(q.t**i/float([1,1,2,6,24][i]))[:,None])
        t.extend([['','v','a','j','s'][i]+k for k in ('E','N')])
    if m:return np.concatenate(a,axis=1),t
    else:return np.zeros((len(q.i),0)),[]
class Blend(Pixels):
    max_count=3.e6
    def select(self,q):
        return unit(q,self.model)
    def init(self,folder):
        q=self.q;model=self.model
        self.grid=np.arange(q.y.shape[1])[None,:]
        self.bg=np.column_stack([np.ones(q.y.shape[1]),self.grid[0]-np.mean(self.grid)])[:,:1 if 'flat'in model else 2]
        # Measure the approximate combined normalization internally.
        sky=np.median(q.y[:,[0,1,-2,-1]],axis=1)
        self.total=np.median(q.y.sum(1)-q.y.shape[1]*sky)
        assert self.total>100.
        self.sigma=1.e7
        order=size_polynomial(model);self.order=order
        m=2 if 'proper'in model else (4 if 'bjerk'in model else 3)
        self.mid=m
        A,t=polynomial(q,m)
        H=np.c_[A[:,:4],q.pf,q.cf,A[:,4:]]
        wnames=['m'+k for k in t[:4]]+['plx','color']+['m'+k for k in t[4:]]
        self.b=H.shape[1]
        D,rnames=polynomial(q,order)
        self.R=np.c_[np.zeros_like(H),D]
        self.S=np.c_[H,-.5*D]
        self.n0=self.S.shape[1]
        a=wnames+rnames+['ratio','width','beta']
        t=[np.ones(len(q.i))]
        if 'field'in model:
            t.append(q.fov-1.5);a.append('wfov')
        if 'strip'in model:
            for k in np.unique(q.j)[1:]:
                t.append((q.j==k).astype(float));a.append('wj'+str(int(k)))
        if 'cal'in model:
            for k in np.unique(q.row)[1:]:
                t.append((q.row==k).astype(float));a.append('wr'+str(int(k)))
        if 'drift'in model:
            t+=[q.t/3.,(q.t/3.)**2]
            a+=['trend','long']
        if 'aniso'in model:
            t+=[q.U[:,0]**2-q.U[:,1]**2,2.*q.U[:,0]*q.U[:,1]]
            a+=['wc','ws']
        if 'widtime'in model:
            for o in (1,2):
                t+=[(q.t/3.)**o*(q.U[:,0]**2-q.U[:,1]**2),(q.t/3.)**o*2.*q.U[:,0]*q.U[:,1]]
                a+=['wc'+str(o),'ws'+str(o)]
        if 'skew'in model:a.append('skew')
        if 'colorpair'in model:a.append('widC')
        self.shape=np.stack(t,axis=1);self.tags=a
        count=len(a)-self.n0-3
        im=rough(q,self.x,np.zeros(len(q.i))) if q.y.shape[1]==12 else self.rough(q)
        x=np.r_[im,np.zeros(self.n0-6)]
        if order:
            if self.k=='a33':
                h=np.array([-30.,36.,-16.,-12.])
            elif 'default'in model:
                h=np.array([26.,38.,15.,7.])
            elif self.k in ('w33','w15','w07') and (WIN/'widthMain'/f'width_{self.k}_field.csv').exists():
                h=initial_width(self.k,set(q.ids) if 'trainonly'in model else None)
            else:
                h=np.array([26.,38.,15.,7.])
            if order==1 and 'trainonly'not in model and self.k!='a33':
                h[:2]=[26.,38.]
            x[self.b:self.b+min(4,2*order)]=h[:2*order]
        if 'reverse'in model:x[self.b:]*=-1.
        flux=.95 if order else 0.
        self.flux=self.total/(1.+flux)
        self.p0=np.r_[x,flux,.798,6.8,np.zeros(count)]
        self.lo=np.r_[np.full(self.n0,-np.inf),.15 if order else -1.e-9,.57,1.35,np.full(count,-.105)]
        self.hi=np.r_[np.full(self.n0,np.inf),5. if order else 1.e-9,1.24,33.,np.full(count,.105)]
        if 'twin'in model:
            self.lo[self.n0]=.99999999;self.hi[self.n0]=1.00000001;self.p0[self.n0]=1.
        if 'aniso'in model:
            for name in ('wc','ws','wc1','ws1','wc2','ws2'):
                if name in a:
                    i=a.index(name);self.lo[i]=-.30;self.hi[i]=.30
        self.noise=np.sqrt(25.+np.maximum(q.y,0.))
        if self.k.startswith('a'):
            self.noise=np.hypot(self.noise,.022*q.y)
            self.model+='_frozen'
            self.lo[self.n0]=.003 if order else -1.e-9
            if order and self.k!='a33':
                self.p0[self.n0]=.30
            if order and self.k=='a33'and 'wide'in model:
                self.p0[self.b:self.b+2]=[-60.,55.]
                self.p0[self.n0]=.48
            if self.k=='a34' and order and 'usco' in model:
                self.p0[self.n0]=.025
                self.p0[self.b:self.b+2]=[140.,-54.]
    def rough(self,q):
        # Wider camera windows. The centroid is used only for initialisation.
        centre=np.arange(q.y.shape[1])
        z=np.maximum(0.,q.y-np.median(q.y,axis=1)[:,None])**2
        y=q.ref+(z@centre)/np.maximum(z.sum(1),.1)*q.width
        p0=np.linalg.lstsq(self.x,y,rcond=None)[0]
        return least_squares(lambda p:self.x@p-y,p0,loss='soft_l1',f_scale=12.).x
    def solve(self):
        p=self.fit()
        err=self.verify(p)
        return p,err
    def extract(self,p):
        order=self.order
        vec=np.zeros((5,2))
        if order:vec[:order]=p[self.b:self.n0].reshape(order,2)
        # Canonical half-plane, then always keep the ratio F(+)/F(-).
        f=p[self.n0]
        if vec[0,1]<0.:
            vec=-vec;f=1./f
        return vec,f
def estimate(a,p,err):
    r,J,d,flux=a.system(p)
    w=a.weight
    raw=a.calc(p)[0];G=a.calc(p)[1]
    inv=np.linalg.pinv(G.T@G,rcond=1.e-12)
    q=a.q
    scores=np.add.reduceat((raw[:,None]*G).reshape(len(q.i),a.nw,-1).sum(1),q.first,axis=0)
    V=inv@(scores.T@scores)@inv
    H=np.sqrt(np.maximum(0.,np.diag(V)))
    vec,f=a.extract(p)
    rec=dict(key=q.key,model=a.model,n=q.n,nccd=len(q.i),order=a.order,mid=a.mid,dof=(a.nw-1)*len(w)-len(p),
        chi=raw@raw,down=sum(w<.999),minweight=min(w),total=a.total,grad=err,ratio_NE=f,
        flux=np.median(flux),fluxratio=min(1./max(1.e-10,abs(f)),abs(f)),sep=np.hypot(*vec[0]),pa=np.degrees(np.arctan2(*vec[0]))%180.,
        area=vec[0,1]*vec[1,0]-vec[0,0]*vec[1,1],nearbound=sum((p-a.lo<1.e-5)|(a.hi-p<1.e-5)))
    for i,k in enumerate(a.tags):
        rec[k]=p[i];rec['se_'+k]=H[i]
    for nm,x in zip(('d','vel','acc','jerk','snap'),vec):rec[nm+'E'],rec[nm+'N']=x
    bands=[]
    for ti in np.arange(2014.75,2020.26,.25):
        t=ti-2017.5
        z=np.array([1.,t,t*t/2.,t**3/6.,t**4/24.])
        y=np.array([0.,1.,t,t*t/2.,t**3/6.])
        e,n=z@vec;u,v=y@vec
        bands.append(dict(model=a.model,key=q.key,year=ti,E=e,N=n,sep=np.hypot(e,n),pa=np.degrees(np.arctan2(e,n))%180.,pmE=u,pmN=v,area=n*u-e*v))
    visits=[]
    for i,tid in enumerate(q.ids):
        s=q.i==i
        B=a.S[s]@p[:a.n0];D=a.R[s]@p[:a.n0]
        h=(d[s]*w[s,None,None]).reshape(-1,2)
        u=(r[s]*w[s,None]).ravel()
        z=np.linalg.pinv(h.T@h)
        b=h.T@u;dx=-z@b
        visits.append(dict(key=q.key,model=a.model,tid=tid,t=q.t[s].mean(),u=q.U[s,0].mean(),v=q.U[s,1].mean(),n=sum(s),
            estimate=D.mean(),adjustment=dx[1],uncert=np.sqrt(z[1,1]),dx=dx[0],chi=u@u,gain=-b@dx,light=np.median(flux[s]*(1.+p[a.n0])),
            weak=sum(w[s]<.99),sky=np.median(q.sky[s])))
    return rec,bands,visits
def run(path,k,model):
    d=WIN/path;d.mkdir(exist_ok=True)
    a=Blend(k,model)
    p,err=a.solve()
    rec,trajectory,v=estimate(a,p,err)
    print(k,model,[(v,round(rec[v],4))for v in ('chi','dof','sep','pa','area','fluxratio','plx','color','dE','dN','velE','velN','accE','accN','nearbound')],flush=True)
    suffix=f'{k}_{model}'
    for name,out in [('solution',[rec]),('visit',v),('track',trajectory)]:save(d/(name+'_'+suffix+'.csv'),out)
    np.savez_compressed(d/('fit_'+suffix+'.npz'),p=p,weight=a.weight,noise=a.noise,ids=a.q.ids,tags=a.tags)
if __name__=='__main__':
    path,keys,cases=sys.argv[1:4]
    a=keys.split(',');b=cases.split(',')
    i,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(b))
    run(path,a[i],b[j])

