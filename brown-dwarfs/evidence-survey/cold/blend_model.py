"""Gaia RVS test of the A1+A2 image orbits with unknown spectral contrast.

Use only the image states for the kinematic prediction. The pipeline
velocities and the averaged spectrum have no likelihood here. The
positions fix both relative displacements, up to the choice of
wavelength origin. They also fix a Doppler curve, up to reflection
of the full orbit through the sky plane. Marginalize the common
systemic velocity for each draw, with identical priors in every model.
"""
from blend_library import Library,grid,P,F,S,np,rd,save,margin,logsumexp,os,sys
from mass_light import retrieve,coordinates,conditioned
from host_link import zproj,velocity,predict,ellipse
from ao_motion import qstats
import ctypes as ct
from time import monotonic
from types import SimpleNamespace
from collections import defaultdict
from functools import lru_cache
import zlib
SL=.1451
@lru_cache(1)
def speed():
    mod=ct.CDLL(str(P/'blend_sum.so'))
    fn=mod.velocities
    fn.argtypes=[ct.c_int]*5+[ct.c_double]*3+[ct.c_void_p]*11
    fn.restype=ct.c_int
    return fn
def array(x,d=np.float64):return np.ascontiguousarray(x,dtype=d)
def ptr(x):return x.ctypes.data if x is not None else None
class Engine:
    def __init__(self,lib,step=1.,lim=96.,nodes=None):
        self.lib=lib
        self.C=array(lib.C);self.H=array(lib.H);self.lab=array(lib.label,np.int32)
        self.inv=array(1./lib.scale**2)
        self.stride=int(round(step/lib.step))
        assert abs(self.stride*lib.step-step)<1.e-9
        self.grid=np.arange(-lim+.5*step,lim,step)if nodes is None else np.array(nodes)
        assert abs(np.diff(self.grid)-step).max()<1.e-7
        self.check=0.
    def raw(self,u,v,f,scatter=0.,epoch=False,prec=None):
        assert u.shape==v.shape and u.shape[1]==self.lib.n
        n,m=u.shape
        u=array(u);v=array(v);f=array(np.broadcast_to(f,(n,)))
        assert np.all(np.isfinite(u+v))and min(f)>=0 and max(f)<=1.
        iq=self.inv if prec is None else array(prec)
        assert len(iq)==m
        x,y,z=np.zeros((3,n,len(self.grid)))
        W=np.zeros_like(z)if epoch else None
        i=speed()(n,m,len(self.grid),self.lib.Q,self.stride,self.grid[0]-self.lib.V[0],self.lib.step,scatter**2,
            *[ptr(a)for a in (self.C,self.H,self.lab,iq,u,v,f,x,y,z,W)])
        if i:raise ValueError((i,u[i-1].min(),u[i-1].max(),v[i-1].min(),v[i-1].max()))
        return x,y,z,W
    def scores(self,u,v,f,scatter=0.,epoch=False,prec=None):
        b,a,c,t=self.raw(u,v,f,scatter,epoch,prec)
        d=dict(mean=c+margin(b,a))
        if epoch:d.update(epoch=t)
        return d
    def validate(self,seed=21343):
        rng=np.random.default_rng(seed)
        s=self.lib;m=s.n
        u,v=rng.uniform(-52.,52.,size=(2,4,m));f=rng.uniform(.01,.99,4)
        for scale in (0.,.25):
            x,y,z,w=self.raw(u,v,f,scale,True)
            ix=np.arange(m)[None,None,:]
            a,b=s.join(s.components(ix,u[:,None]+self.grid[None,:,None],v[:,None]+self.grid[None,:,None]),f[:,None,None])
            d=1.+scale**2*b
            e=np.stack([(a/d).sum(-1),(b/d).sum(-1),.5*(scale**2*a*a/d-np.log(d)).sum(-1),margin(a,b).sum(-1)])
            self.check=max(self.check,np.max(abs(np.stack([x,y,z,w])-e)))
        assert self.check<1.e-7,self.check
        return self.check
class Geometry:
    def __init__(self,lib):
        r=lib.rows
        self.key=lib.key
        self.t=t=lib.t/365.25-7.5
        def col(keys):return np.array([[float(w[k])for k in keys.split()]for w in r])
        self.U=U=col('U V')
        self.X=np.column_stack([U,U*t[:,None],col('pf')])
        self.ref=col('E0 N0 pmE pmN plx')[0]
        self.corr=col('correction').ravel()
        self.flags=np.array([int(w['keep'])for w in r],bool)
        assert max(abs((U*U).sum(1)-1.))<1.e-4
    def sky(self,h,par):
        return np.sum(predict(h,self.t)*self.U,2),velocity(h,par,self.t)
    def branch(self,h,p):
        # Positive z for component 2 relative to 1 at t=0 (J2017.5).
        s=ellipse(np.zeros(1),h[:,0],h[:,1],h[:,2])[:,0]
        return np.sign(np.sum(zproj(h)*s,axis=1))
    def setup(self,a,d,cal,p):
        self.light=a.L
        self.f=d['frac'][:,None]
        self.s,self.rv=self.sky(d['h'],p)
        self.rv*=self.branch(d['h'],p)[:,None]
        self.m=(cal[:,:5]-self.ref)@self.X.T
        self.a1=self.m-self.f*self.s
        self.a2=self.m+(1.-self.f)*self.s
        return self
    def predict(self,origin,node,sign,corr=0.):
        dz=np.zeros_like(self.s)
        if origin=='cat':m=self.m
        elif origin=='light':m=(self.f-self.light)*self.s
        elif origin=='one':m=self.f*self.s
        elif origin=='two':m=(self.f-1.)*self.s
        elif origin=='center':m=dz
        else:raise KeyError(origin)
        diff=node*self.rv+sign*SL*self.s
        base=corr*self.corr+sign*SL*m
        return base-self.f*diff,base+(1.-self.f)*diff
    def check(self,cal,h):
        first=self.a1+self.ref@self.X.T
        second=self.a2+self.ref@self.X.T
        err=max(np.max(abs(self.s-(second-first))),np.max(abs(cal[:,:5]@self.X.T-first-self.s*self.f)))
        assert err<1.e-7
        return err
def base(key,form,rep,n):
    a,d,m,p,ln,err=retrieve(key,form,rep,n)
    z,h,o=coordinates(key,m,d['frac'],p,a.L)
    other=dict(K=conditioned(z,h,o),wide=conditioned(z,h,o,.30))
    return SimpleNamespace(a=a,d=d,m=m,p=p,ln=ln,other=other,err=err)
def std(key):
    return [.60,.70,.80]if key=='w33'else [.20,.30,.40]
def scenarios(test='std'):
    out=[('cat',0,0,0)]
    if test=='flat':return out
    out.extend([('cat',0,j,0)for j in [-1,1]])
    for ref in ['cat','light']:
        for s in [-1,1]:
            out.extend([(ref,s,j,0)for j in [0,-1,1]])
    if test=='extra':
        for ref in ['one','two','center']:
            for s in [-1,1]:
                out.extend([(ref,s,j,0)for j in [-1,1]])
        for s in [-1,1]:
            for j in [-1,1]:
                out.extend([('cat',s,j,c)for c in [-1,1]])
    return out
def run(tag,k,form,rep,N,pair,vis,mask,recipe,scatter,mode,step,lim=96.):
    start=monotonic()
    z=base(k,form,rep,N)
    lib=Library(k,pair,mask,recipe,vis,step=min(1.,step))
    E=Engine(lib,step=step,lim=lim)
    E.validate();lib.test(N=48)
    x=Geometry(lib).setup(z.a,z.d,z.d['cal'],z.p)
    test=x.check(z.d['cal'],z.d['h'])
    labels=dict(tag=tag,**lib.table(),form=form,rep=rep,N=N,gstep=step,limit=lim,scatter=scatter,origin_err=test,
        orbit_err=z.err,engine=E.check,light=z.a.L,resid=np.median(abs(x.m+(x.light-x.f)*x.s)),
        sep=np.max(abs(x.s)),span1=np.max(abs(x.a1)),span2=np.max(abs(x.a2)),rv=np.max(abs(x.rv)),
        change=np.median(np.ptp(x.rv,axis=1)),mms=np.median(z.m))
    print(labels,flush=True)
    d0=F/tag;d0.mkdir(exist_ok=True)
    rows=[]
    for ref,s,j,c in scenarios(mode):
        u,v=x.predict(ref,j,s,c)
        for f in std(k):
            for kind,w in E.scores(u,v,f,scatter,True).items():
                score=logsumexp(w,axis=1)-np.log(w.shape[1])
                for prior,y in dict(images=0.,**z.other).items():
                    g=z.ln+y
                    if not np.isfinite(g).any():continue
                    g=g-logsumexp(g)
                    ln=logsumexp(g+score)
                    a=np.exp(g+score-ln)
                    vgrid=logsumexp(w+g[:,None],axis=0)
                    b=np.exp(vgrid-logsumexp(vgrid))
                    r=dict(**labels,kind=kind,prior=prior,ref=ref,s=s,node=j,corr=c,f=f,log=ln,ess=1./(a@a),
                        top=a.max(),ess0=1./(np.exp(2.*g).sum()),edge=b@(abs(E.grid)>lim-8.),
                        peak=E.grid[vgrid.argmax()],medRV=a@np.median(x.rv,axis=1),
                        varRV=a@np.ptp(x.rv,axis=1),dRV=a@(x.rv[:,-1]-x.rv[:,0]),reversed=a@(z.d['frac']>.5))
                    qstats(r,'v',E.grid,b);qstats(r,'mass',z.m,a);qstats(r,'F',z.d['frac'],a)
                    rows.append(r)
                    if prior=='images'and f==std(k)[1]and kind=='mean':
                        print(ref,s,j,c,round(ln,4),round(r['v50'],3),round(r['ess'],1),round(monotonic()-start,1),flush=True)
    save(d0/f"results_{k}_{form}_{rep}_{pair}_{vis}_{mask}_{recipe}_{scatter}_{step}.csv",rows)
if __name__=='__main__':
    tag,cases,n,pairs,vis,mask,wt,sdev,mode,step=sys.argv[1:11]
    from itertools import product
    seq=list(product(cases.split(','),pairs.split(','),vis.split(','),mask.split(','),wt.split(','),sdev.split(','),step.split(',')))
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(seq))
    case,num,v,m,w,g,d=seq[j];key,form=case.split('_')
    run(tag,key,form,rep,int(n),grid(key)[int(num)],v,m,w,float(g),mode,float(d))
