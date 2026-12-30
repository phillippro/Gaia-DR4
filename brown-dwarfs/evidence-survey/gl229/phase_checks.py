"""Gl 229 inner binary controls. Compare velocity precisions and allow common
calibration within observing nights. Also test a notebook-like kernel projection.
The latter is a sensitivity experiment, not the primary error model, and
does not impose an external mass prior or form RV differences as data.
"""
from binary import *
extra=ct.CDLL(str(D/'extra.so')).phase_extra
extra.argtypes=ll.argtypes+[ct.c_int]
extra.restype=None
def exact():
    # Keep absolute velocities in pairs, with their own errors, rather
    # than assuming vBa and vBb-vBa to be independent.
    r=read(D/'rv_precision.csv')
    tr[:]=[float(x['mjd']) for x in r]
    if CLOCK!='native':
        marks=read(D/'clock_rv.csv')
        assert np.allclose(tr,[float(a['mjd_printed']) for a in marks],rtol=0.,atol=1.e-9)
        key='bary' if CLOCK=='bary' else 'UTC_mean_mid'
        tr[:]=[float(a[key]) for a in marks]
    for j,k in enumerate(('Ba','Bb')):
        rv_y[:,j]=[float(x[k]) for x in r]
        rv_e[:,j]=[float(x['e'+k]) for x in r]
def archive_data(good=False):
    # Independent reconstruction of the projection in OctofitterInterferometry
    # (f738ddf3e357bfd614396e76407aa9f3a312b29a). The authors propagated a
    # vector of CP scales linearly. This sensitivity test retains that choice.
    V=TRI@TRI.T
    L=np.linalg.cholesky(V+1.e-12*np.eye(4))[:,:3]
    P=L.T/np.sqrt(3.)
    np.testing.assert_allclose(P.T@P,V/3.,atol=1.e-11)
    with np.load(D/'closures.npz') as f:d=dict(f)
    records=[]
    for i,w in enumerate(d['wave']):
        use=(w>2.025e-6)&(w<2.15e-6)
        if good:use&=d['good'][i].all(0)
        z=[]
        for j in np.where(use)[0]:
            sig=(P@d['err'][i,:,j])**2
            z.append(np.r_[w[j],d['phi'][i,:,j],P.ravel(),sig,np.eye(3).ravel()])
        records.append(np.array(z))
    return records
def combine_blocks(raw,n,rho,common,T):
    # z = whitened phase residuals in three kernel coordinates. Conditional
    # covariance for each coordinate is (1-rho) I + (rho-common) HH' +
    # common 11', with H the indicator for each exposure within the night.
    # Start with independent (across channels) whitened sums.
    y=raw[:,:2].copy()
    d=1.-rho
    b=d+n*(rho-common)
    a=raw[:,2:]
    y[:,0]=(y[:,0]-(rho-common)/b*(a*a).sum(1))/d
    y[:,1]+=3.*((n-1.)*np.log(d)+np.log(b))
    denom=1.+common*(T@(n/b))
    group=T@(a/b[:,None])
    delta=np.column_stack([-common*(group*group).sum(1)/denom,3.*np.log(denom)])
    y+=T.T@(delta/T.sum(1)[:,None])
    return y
class Extra(Phase):
    def __init__(self,kind):
        super().__init__('start' if kind.startswith('archive') else ('shared' if kind=='night_shared' else 'base'))
        self.kind=kind;self.tech=1
        self.nights=kind.startswith('night')
        self.T=np.eye(1+int(self.e.max()))[self.e].T
        if kind=='precision':self.tech=0
        if self.nights:
            self.dim+=1;self.names+=['night_fraction']
            self.init=np.r_[self.init,.20];self.lo=np.r_[self.lo,0.];self.scale=np.r_[self.scale,1.]
        if kind.startswith('archive'):
            assert not SET
            self.tech=3
            self.rec=archive_data(kind=='archive_masked')
            self.ns=np.array(list(map(len,self.rec)),np.int32)
            self.data=np.ascontiguousarray(np.vstack(self.rec))
            self.args=(len(self.t),self.ns.ctypes.data,a(self.data),a(self.uv))
            self.scale[9]=0.
            self.init[9]=0.
    def transform(self,u):
        x=super().transform(u)
        if self.kind.startswith('archive'):x[11:16]=u[11:16]*180.
        return x
    def components(self,x,xy,vel,common=0.):
        A=self.cparg(x,xy)
        raw=np.empty((self.nt,5))
        rho=x[9]
        extra(*self.args,a(A),0. if self.nights else rho,a(raw),self.tech)
        cp=combine_blocks(raw,self.ns,rho,x[-1]*rho,self.T) if self.nights else raw[:,:2]
        rv=rv_ll(vel,x[7],x[10],common,self.shared)
        return cp,rv
def validate():
    exact()
    p=Extra('precision')
    q=Phase()
    rng=np.random.default_rng(21248)
    for _ in range(32):
        x=p.transform(rng.random(16))
        assert abs(p.function(x)-q.function(x))<1.e-6
    p=Extra('night')
    x=p.init.copy();x[9]=.4;x[-1]=.38
    u=orbit(x,p.allt)
    z=p.components(x,u[:p.nt],u[p.nt:,2])[0]
    A=p.cparg(x,u[:p.nt])
    raw=np.empty((p.nt,5))
    extra(*p.args,a(A),0.,a(raw),p.tech)
    raw2=combine_blocks(raw,p.ns,x[9],0.,p.T)
    extra(*p.args,a(A),x[9],a(raw),p.tech)
    np.testing.assert_allclose(raw2,raw[:,:2],rtol=1.e-9)
    # Independent dense evaluation of the night accumulation on a small
    # artificial set with unequal numbers of channels per exposure.
    n=np.array([5,3,7,4,11]);t=np.array([0,0,1,1,1]);T=np.eye(2)[t].T
    r=[rng.normal(size=(k,3)) for k in n]
    data=np.array([[np.sum(y*y),0.,*y.sum(0)] for y in r])
    a0=.4;b=.23
    c=combine_blocks(data,n,a0,b,T)
    for i in range(2):
        idx=np.repeat(np.arange(5),n);idx=idx[t[idx]==i]
        L=(1.-a0)*np.eye(len(idx))+(a0-b)*(idx[:,None]==idx)+b
        w=np.vstack([v for v,j in zip(r,t) if j==i])
        np.testing.assert_allclose(c[t==i].sum(0),[np.sum(np.linalg.solve(L,w)*w),3.*np.linalg.slogdet(L)[1]],atol=1.e-7)
    for name in ['precision','night','archive','archive_masked','fiber']:
        p=Extra(name)
        print(name,sum(p.ns),p.function(p.init),flush=True)
def fit(i,live=600):
    exact()
    name=['precision','night','night','night_shared','fiber','archive','archive_masked','archive','night_shared'][i]
    p=Extra(name)
    tag=name+'_%02d'%(i+20)
    seed=301921+i
    rng=np.random.default_rng(seed)
    t0=time.time()
    def prog(r,n,c,**kw):
        if n and n%2000==0:print(tag,n,c,round(r.logz,2),round(r.delta_logz,2),round(time.time()-t0,1),flush=True)
    alg='rwalk' if i in [2,7,8] else 'rslice'
    s=dynesty.NestedSampler(p.function,p.transform,p.dim,nlive=live,sample=alg,bound='multi',rstate=rng,walks=50,slices=6)
    s.run_nested(dlogz=.07,print_func=prog)
    r=s.results
    info=dict(variant=name,task=i+20,live=live,alg=alg,seed=seed,lnZ=r.logz[-1],lnZe=r.logzerr[-1],maxlogl=r.logl.max(),ncall=r.ncall.sum(),time=time.time()-t0)
    print(info,flush=True)
    store(tag,p,r.samples,r.logwt,r.logl,info)
if __name__=='__main__':
    if sys.argv[1]=='test':validate()
    else:fit(int(sys.argv[1]))

