"""Independent conditional Ba–Bb solution from the measured phase files and
seven pairs. All angles are degrees here except tau (fraction). The support
conditions on the known prograde, 12-day branch. The RV offset is arbitrary.
"""
from phase_orbit import *
import time
from scipy.special import logsumexp
import dynesty
ll=ct.CDLL(str(D/'closure.so')).closures
ll.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_void_p]
ll.restype=None
def a(x):
    assert x.dtype==np.float64 and x.flags.c_contiguous
    return x.ctypes.data
class Phase:
    def __init__(self,kind='base',exclude=-1):
        self.kind=kind;self.shared=300. if kind=='shared' else 0.
        self.variable=(kind in ['vary','vary_shared'])
        if kind=='vary_shared':self.shared=300.
        start=(kind=='start');mode=kind
        low,high=(2.025,2.15)
        if kind=='blue':high=2.091
        if kind=='red':low=2.09
        if kind=='other':low=2.16;high=2.285
        self.rec,uv,t,e=getarray(start,mode,low,high)
        self.ns=np.array(list(map(len,self.rec)),np.int32)
        self.live=e!=exclude
        self.data=np.ascontiguousarray(np.vstack(self.rec),float)
        self.uv=np.ascontiguousarray(uv);self.t=t;self.e=e
        self.args=(len(t),self.ns.ctypes.data,a(self.data),a(self.uv))
        self.allt=np.r_[t,tr];self.nt=len(t)
        nepoch=int(1+np.max(e))
        assert np.all(np.bincount(e)>0) and 5<=nepoch<=7
        self.j_end=11+nepoch
        names=['P','e','i','w','O','tau','M','f','Kratio','rho','rvJ']+['cpJ%d'%i for i in range(nepoch)]
        bounds=[[11.95,12.30],[.001,.45],[15.,55.],[-60.,60.],[170.,250.],[-.15,.25],[45.,95.],[.30,.60],[.10,.85],[0.,.90],[30.,1000.]]+[[.05,50.]]*nepoch
        init=[*ref,.47,.04,325.,3.,3.,5.,5.,3.]+[4.]*(nepoch-5)
        if self.variable:
            bounds+=[[.10,.85]]*(nepoch-1);names+=['Kratio%d'%i for i in range(1,nepoch)];init+=[.47]*(nepoch-1)
        if kind=='independent':bounds[9]=[0.,0.]
        self.init=np.array(init)
        lo,hi=np.array(bounds).T.copy()
        self.names=names;self.dim=len(names)
        lo[2],hi[2]=np.cos(lo[2]*RAD),np.cos(hi[2]*RAD)
        lo[10:self.j_end]=np.log(lo[10:self.j_end]);hi[10:self.j_end]=np.log(hi[10:self.j_end])
        self.lo=lo;self.scale=hi-lo
    def transform(self,x):
        p=x*self.scale+self.lo
        p[2]=np.arccos(p[2])/RAD
        p[10:self.j_end]=np.exp(p[10:self.j_end])
        return p
    def cparg(self,x,xy):
        A=np.empty((self.nt,4))
        A[:,:2]=xy[:,:2]
        A[:,2]=x[8] if not self.variable else np.r_[x[8],x[self.j_end:]][self.e]
        A[:,3]=x[11+self.e]
        return A
    def cp(self,A,rho):
        out=np.empty((self.nt,2))
        ll(*self.args,a(A),rho,a(out))
        return out
    def components(self,x,xy,vel,common=0.):
        A=self.cparg(x,xy)
        cp=self.cp(A,x[9])
        rv=rv_ll(vel,x[7],x[10],common,self.shared)
        return cp,rv
    def function(self,x):
        z=orbit(x,self.allt)
        cp,rv=self.components(x,z[:self.nt],z[self.nt:,2])
        return -.5*cp[self.live].sum()+rv
def quant(x,w,q=[.16,.5,.84]):
    i=np.argsort(x);v=w[i];return np.interp(q,(np.cumsum(v)-.5*v)/v.sum(),x[i])
def test():
    rng=np.random.default_rng(112431)
    rows=[]
    for kind in ['base','vary','four','blue','red','start','other','shared','drop4']:
        p=Phase(kind)
        for scale in range(4):
            x=p.init.copy() if not scale else p.transform(rng.random(p.dim))
            z=orbit(x,p.allt)
            A=p.cparg(x,z[:p.nt]);v=p.cp(A,x[9])
            comp=[]
            for i,d in enumerate(p.rec):
                y=reference_code(d,p.uv[i],A[i,:2],A[i,2])
                comp.append(whiten(d,y,A[i,3],x[9],scale==0))
            np.testing.assert_allclose(v,comp,atol=1.e-8,rtol=1.e-10)
            rows.append(dict(mode=kind,start=int(scale==0),maxerr=np.max(abs(v-np.array(comp))),logL=p.function(x),N=sum(p.ns)))
    write('code',rows)
    print('Difference vs explicit implementation',max(r['maxerr'] for r in rows),flush=True)
    p=Phase()
    t=time.time()
    for _ in range(2400):p.function(p.transform(rng.random(p.dim)))
    print('Seconds per call',(time.time()-t)/2400.,flush=True)
def store(tag,p,x,logw,logl,info):
    w=np.exp(logw-logsumexp(logw))
    rows=[]
    for name,y in zip(p.names,x.T):
        l,h,u=quant(y,w)
        rows.append(dict(model=tag,**info,param=name,q16=l,q50=h,q84=u,mean=w@y,sd=np.sqrt(w@((y-w@y)**2)),best=y[logl.argmax()],ess=1./(w@w)))
    write('binary_'+tag,rows)
    path=D.parent/'outputs'/('binary'+SUFFIX)
    path.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(path/(tag+'.npz'),x=x,logw=logw,logl=logl,names=p.names,**info)
    print(tag,'median',np.round([r['q50'] for r in rows],5),flush=True)
def nested(task,live=600):
    kind=['base','base','base','shared','shared','vary','vary','independent','start','four','drop4','strict','other','blue','red','vary_shared','vary_shared'][task]
    seed=2188527+task
    rng=np.random.default_rng(seed)
    p=Phase(kind)
    tag=kind+'_%02d'%task
    n=0;t0=time.time()
    def prog(r,i,c,**kw):
        if i and i%1200==0:
            print(tag,i,c,round(r.loglstar,2),round(r.logz,2),round(r.delta_logz,2),round(time.time()-t0,1),flush=True)
    alg='rslice' if task in [1,4,6,16] else 'rwalk'
    s=dynesty.NestedSampler(p.function,p.transform,p.dim,nlive=live,sample=alg,bound='multi',rstate=rng,walks=44,slices=6)
    s.run_nested(dlogz=.075,print_func=prog)
    r=s.results
    info=dict(variant=kind,task=task,live=live,alg=alg,seed=seed,lnZ=r.logz[-1],lnZe=r.logzerr[-1],maxlogl=r.logl.max(),ncall=r.ncall.sum(),time=time.time()-t0)
    print(info,flush=True)
    store(tag,p,r.samples,r.logwt,r.logl,info)
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    else:nested(*map(int,sys.argv[1:]))

