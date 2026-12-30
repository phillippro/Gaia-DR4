"""Joint two-source astrometry with the held-out empirical profile.

At the position of each strip use a polynomial light centre and a
separate projected angular separation. The calibration is estimated
from comparison sources. Allow additional constant AL zero points
per camera, detector strip and sensor row. No Gaia centroid is used.
Derive a local likelihood in absolute component 1 plus differential
coordinates for a later fit of a physical orbit.
"""
from psf_pair import *
from window_origin import consistent
from pair_shape import mask as restrict
import copy
def prepare_data(key,method):
    name={'A33':'a33','B33':'w33','A34':'a34'}[key]
    u=load('epQuiet',key,method[1:])if method.startswith('q')else load('epMain',key,method)
    q=get(name);ok=q.flag==0
    assert np.array_equal(u.ids,q.tid[ok])and np.max(abs(u.y-q.y[ok]))<1.e-5
    q=restrict(q,ok)
    return u,q
def center_design(q,model):
    order=4 if 'four'in model else (2 if 'two'in model else 3)
    z=D(q.t,q.U,order)
    x=np.c_[z[:,:4],q.pf,q.cf,z[:,4:]]
    name=['E0','N0','pmE','pmN','plx','color']+['paE','paN','pjE','pjN'][:2*(order-2)]
    curve=[6,x.shape[1]]
    if 'bare'not in model:
        # The absolute zero point is a detector intercept. No
        # component of sky position fits a constant AL translation.
        x=np.c_[x,np.ones(len(q.t))];name.append('zero')
        if len(np.unique(q.fov))>1:
            x=np.c_[x,q.fov-1.5];name.append('fov')
        if 'cell'in model:
            for key,lab in ((q.j,'strip'),(q.row,'row')):
                for v in np.unique(key)[1:]:
                    x=np.c_[x,(key==v).astype(float)]
                    name.append(lab+str(int(v)))
    assert len(name)==x.shape[1] and np.linalg.matrix_rank(x)==len(name)
    return x,name,curve

class Absolute(Shape):
    def __init__(self,u,raw,model,train='full',existing=None):
        ok=consistent(raw)&subset(u,train)
        assert sum(ok)>45
        q=restrict(copy.deepcopy(raw),ok)
        super().__init__(u,model,ok)
        self.key=u.code;self.obs=q
        self.T=q.t
        self.A=D(q.t,q.U,self.order)/self.scale[:,None]
        self.S,self.tag,self.curve=center_design(q,self.part)
        self.pdim1=self.num
        self.shape_start=self.start.copy()
        self.nf=self.S.shape[1]
        self.num+=self.nf
        if existing is not None:return
        # Obtain starting values exclusively from the geometry used
        # in this fit. No parameters of the rejected epochs enter.
        init=Shape(u,model,ok)
        a=init.fit()
        px=q.ref+q.width*init.pos
        fit=np.linalg.lstsq(self.S,px,rcond=None)[0]
        fit=least_squares(lambda b:self.S@b-px,fit,loss='soft_l1',f_scale=2.8).x
        self.start=np.r_[a,fit]
        self.bounds=tuple(np.r_[d,np.full(self.nf,v)]for d,v in zip(self.bounds,(-np.inf,np.inf)))
        self.initial=describe(init,a)
    def sky(self,p):
        return self.S@p[self.pdim1:]
    def parameters(self,p):
        return super().parameters(p[:self.pdim1])
    def projection(self,p):
        d,r,w=self.parameters(p)
        pos=(self.sky(p)-self.obs.ref)/self.scale
        y,c,v,(h,j,g,q)=self.reduce(self.template(pos,d,r,w))
        self.pos=pos;self.dx=d;self.r=r;self.win=w;self.raw=y
        self.amp=c;self.norm=v;self.laststep=np.zeros(len(y))
        self.Jz=h/self.scale[:,None];self.Jd=j/self.scale[:,None]
        H=j[:,:,None]*self.A[:,None,:]
        if self.f:H=np.concatenate([H,g[:,:,None]],axis=2)
        J=np.concatenate([H,q[:,:,None]*self.X[:,None,:],self.Jz[:,:,None]*self.S[:,None,:]],axis=2)
        return y,J
    def verify_absolute(self,p):
        self.residual(p);B=self.J.copy()
        v=np.cos(np.arange(len(p))*2.2)
        v[self.f:self.pdim1]*=.007
        v[:self.f]*=2.
        err=0.
        for v in (v,np.sin(np.arange(len(p))*1.23)*.001):
            h=1.e-4
            y=(self.residual(p+v*h)-self.residual(p-v*h))/(2.*h)
            ref=B.reshape(len(y),len(v))@v
            err=max(err,max(abs(ref-y))/max(1.,max(abs(ref))))
        self.residual(p)
        assert err<1.e-5,err
        return err
def describe_sky(a,p):
    n=a.pdim1
    data=dict(zip(a.tag,p[n:]))
    k=dict(**describe(a,p),**data)
    if a.f>=4:
        k['area']=p[1]*p[2]-p[0]*p[3]
        k['mass_scale']=0.
        if a.f>=6:
            r=np.hypot(*p[:2]);v=np.hypot(*p[4:6])
            inward=-(p[:2]@p[4:6])/r
            k['radial']=inward;k['orthogonal']=(p[0]*p[5]-p[1]*p[4])/r
            k['mass_scale']=inward*r*r/(4.*np.pi**2*data['plx']**3)*1047.3486
        for m in ('E','N'):
            i=int(m=='N')
            k['pm1'+m]=data['pm'+m]-a.r*p[i+2]
            k['pm2'+m]=data['pm'+m]+(1.-a.r)*p[i+2]
    h=a.jac(p)
    inv=np.linalg.pinv(h.T@h,rcond=1.e-13)
    u=np.add.reduceat(np.einsum('ijk,ij->ik',a.J,a.y0*np.sqrt(a.score/np.maximum(a.chi,1.e-10))[:,None]),a.obs.first,axis=0)
    cov=inv@(u.T@u)@inv
    labels=['E','N','vE','vN','aE','aN','jE','jN','sE','sN'][:a.f]
    if a.f:labels+=['log_ratio']
    labels+=['logstretch'+str(i)for i in range(a.pdim1-a.k)]+a.tag
    assert len(labels)==len(p)
    for i,key in enumerate(labels):k['se_'+key]=np.sqrt(max(0.,cov[i,i]))
    k.update(rank=np.linalg.matrix_rank(h),npar=len(p),nobs=len(a.obs.ids),
             f2=a.r,min_s=np.min(a.win),max_s=np.max(a.win))
    return k,cov
def run(tag,code,method,model,train):
    u,q=prepare_data(code,method)
    a=Absolute(u,q,model,train)
    p=a.fit()
    b,g=a.verify(p)
    e=a.verify_absolute(p)
    data,cov=describe_sky(a,p)
    lab=dict(tag=tag,code=code,method=method,model=model,train=train,check=b,derivative=g,numeric=e)
    d=dict(**lab,**data,**metrics(a,p))
    d.update(seed_sep=a.initial['sep_mid'],seed_pa=a.initial['pa_mid'],seed_ratio=a.initial['ratio'])
    print(code,model,train,*[d[x]for x in ('status','loss','sep_mid','pa_mid','ratio','plx','pmE','pmN','numeric')],flush=True)
    out=WIN/tag;out.mkdir(exist_ok=True)
    suffix=f'{code}_{method}_{model}_{train}'
    save(out/('joint_'+suffix+'.csv'),[d])
    np.savez_compressed(out/('sky_'+suffix+'.npz'),p=p,cov=cov,tid=a.obs.tid,tag=a.tag,weight=a.score,chi=a.chi)
if __name__=='__main__':
    tag,codes,methods,models,train=sys.argv[1:6]
    a=list(product(codes.split(','),methods.split(','),models.split(','),train.split(',')))
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    run(tag,*a[i])

