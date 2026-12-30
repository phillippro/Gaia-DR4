"""Integrate velocities at the individual J1351 A spectral pixels.

For each hypothesized orbit retain the two choices of node. Sum the
per-visit likelihoods in log space at the *same* velocity offset and
template width. Integrate those nuisance dimensions afterward. Include
the alternatives from the pipeline separately, never as more spectra.
"""
import ctypes as cc
from host_link import *
from rvs_pixel import CACHE,F
from scipy.interpolate import CubicSpline
from scipy.ndimage import maximum_filter1d
import time
ND=np.ctypeslib.ndpointer(dtype=np.float64,flags=('C_CONTIGUOUS',))
def load_sky(vis):
    r=[d for d in rd(F/'w23_epochs.csv') if vis=='all' or d['keep']=='1']
    t=np.array([float(d['tRC'])for d in r])/Y-7.5
    return r,t
def convolve(v,L,sigma):
    if not sigma:return L
    lp=-.5*((v[None,:]-v[:,None])/sigma)**2
    lp-=logsumexp(lp,axis=1)[:,None]
    peak=L.max(axis=-1,keepdims=True)
    x=np.exp(L-peak)@np.exp(lp).T
    ans=peak+np.log(np.maximum(x,1.e-300))
    h,i,j=np.where(x<1.e-260)
    for a in range(0,len(i),2048):
        k=slice(a,a+2048)
        ans[h[k],i[k],j[k]]=logsumexp(L[h[k],i[k]]+lp[j[k]],axis=1)
    return ans
class Raw:
    def __init__(self,ref='gl752',mask='all',weight='main',vis='all',jitter=0.):
        self.source='_'.join([ref,mask,weight,vis]);r,self.t=load_sky(vis)
        with np.load(CACHE/f'w23_{self.source}.npz')as d:
            assert np.array_equal([int(x['tid'])for x in r],d['id'])
            self.vel=v=d['v'];L=convolve(v,d['L'],jitter);self.width=d['h']
        self.H,self.n,V=L.shape
        self.V=V-1;self.step=v[1]-v[0];self.G=240
        assert np.ptp(np.diff(v))<1.e-10 and self.step==.25
        self.start=-.5*self.step*self.G
        self.C=CubicSpline(v,L,axis=-1)
        self.c=c=np.ascontiguousarray(self.C.c[::-1].transpose(0,2,3,1)*self.step**np.arange(4)[:,None,None,None])
        # The shifted grid always lands at one fractional offset in
        # each interval, so consecutive bounds use consecutive pieces.
        d,h,a,e=c
        top=np.maximum.reduce([d,d+h/3.,d+2.*h/3.+a/3.,d+h+a+e])
        self.b=np.ascontiguousarray(maximum_filter1d(top,size=12,axis=-1,origin=-6,mode='nearest'))
        assert np.allclose(self.b[:,:,::12],top.reshape(self.H,self.n,-1,12).max(-1))
        fn=cc.CDLL(str(P/'host_pixel_sum.so')).curve_total
        fn.restype=cc.c_int
        fn.argtypes=[cc.c_int]*5+[cc.c_double]*2+[ND]*6
        self.call=fn
        self.edge=self.check=self.quad=self.ncall=self.bound=0.
        self.total=0;self.cost=0.
        self.ref=self.one(np.zeros((1,self.n)))[0]
        self.test(np.zeros((1,self.n)))
    def one(self,r,offset=.5):
        u=np.ascontiguousarray(r,dtype=float)
        n=len(u);v=np.empty(n);w=np.empty(n);q=np.zeros(1)
        assert u.shape==(n,self.n) and np.isfinite(u).all()
        self.bound=max(self.bound,max(abs(u).ravel()))
        stamp=time.perf_counter()
        a=self.call(n,self.H,self.n,self.V,self.G,(self.start-self.vel[0])/self.step+offset,1./self.step,
                         self.c,self.b,u,v,w,q)
        self.cost+=time.perf_counter()-stamp
        assert a==0,(a,self.bound)
        self.edge=max(self.edge,max(w))
        self.ncall+=n*q[0];self.total+=n
        return v
    def full(self,r,up):
        grid=self.start+(np.arange(self.G*up)+.5)*self.step/up
        # Independent high-resolution evaluation of each visit without
        # upper bounds or clipping of the velocity panels.
        s=np.zeros((self.H,len(grid)))
        for j,y in enumerate(r):
            u=CubicSpline.construct_fast(self.C.c[:,:, :,j],self.vel,axis=1)
            s+=u(grid+y)
        return logsumexp(s)-np.log(s.size)
    def test(self,r):
        a=self.one(r)
        b=np.array([self.full(x,1)for x in r])
        c=np.array([self.full(x,4)for x in r])
        self.check=max(self.check,max(abs(a-b)))
        self.quad=max(self.quad,max(abs(a-c)))
        assert self.check<1.e-6 and self.quad<.002,(self.check,self.quad)
    def score(self,r):
        return np.logaddexp(self.one(r),self.one(-r))-np.log(2.)-self.ref
    def both(self,long,fast):
        return np.logaddexp(self.score(long+fast),self.score(long-fast))-np.log(2.)
    def diag(self):
        return dict(edge=self.edge,direct=self.check,quad=self.quad,calls=self.total,share=self.ncall/self.total,
                    max_shift=self.bound,reference=self.ref,seconds=self.cost)
class Published(Doppler):
    def __init__(self,vis='all',nj=96):
        r,self.t=load_sky(vis);self.n=len(r)
        self.y=np.array([float(a['v'])for a in r]);self.y-=np.mean(self.y)
        self.linear=Linear(np.ones((self.n,1)),np.array([float(a['err'])for a in r]),.01,20.,None,nj)
        self.error=self.linear.test(self.y[None])
        self.ref=logsumexp(self.linear.terms(self.y[None])[0])
        self.fine=Linear(self.linear.A,np.array([float(a['err'])for a in r]),.01,20.,None,160)
        self.quad=0.
        if vis=='all':
            d=Doppler('w23',nj)
            assert max(abs(self.t-d.t))<1.e-8 and abs(self.ref-d.ref)<1.e-4
    def test(self,r):
        s=self.y+r
        self.quad=max(self.quad,max(abs(logsumexp(self.fine.terms(s),axis=1)-logsumexp(self.linear.terms(s),axis=1))))
    def diag(self):return dict(direct=self.error,quad=self.quad,reference=self.ref)
def verify(tag,index):
    cases=[('gl752','all','main','all',0.),('gl752','all','main','clean',0.),
           ('gl752','all','main','all',1.),('w21','all','main','clean',0.)]
    w=cases[index];start=time.perf_counter()
    a=Raw(*w);s=Published(w[3])
    rng=np.random.default_rng(2981+index)
    n=4096;t=a.t
    v=rng.uniform(-8.,8.,(n,1))+rng.normal(0.,.14,(n,1))*t
    p=np.exp(rng.uniform(np.log(.5),np.log(300.),(n,1)))
    f=rng.uniform(0.,4.,(n,1))*np.cos(T*(t*Y/p+rng.random((n,1))))
    a.test(np.r_[v[:3],(v+f)[:6],(v-f)[:6]])
    s.test(np.r_[v[:13],(v+f)[:30],(v-f)[:30]])
    z=a.both(v,f)-a.score(v)
    u=s.both(v,f)-s.score(v)
    q=a.diag();print(q,s.diag(),np.corrcoef(z,u),time.perf_counter()-start,flush=True)
    assert a.edge<1.e-6
    dest=WIN/tag;dest.mkdir(exist_ok=True)
    save(dest/f'test_{index}.csv',[dict(source=a.source,jitter=w[-1],n=n,corr=np.corrcoef(z,u)[0,1],
        pipe=s.error,pquad=s.quad,**q)])
if __name__=='__main__':verify(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
