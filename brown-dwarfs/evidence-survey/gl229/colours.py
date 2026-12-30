"""Does wavelength-dependent contrast change the Gliese 229 Ba/Bb mass?

Use the original unbinned phases and their existing three-coordinate
projection. Fit blue and red contrasts with an optional middle knot.
Optionally model covariance along the spectrum with AR(1), sharing a
whitened offset within each night. Fits labelled 'longcp' and 'extcp'
change the wavelength interval. Their evidences must not be compared
to those of the main selection across different data vectors.
"""
from phase_checks import *
colour=ct.CDLL(str(D/'chromatic.so')).phase_colour
colour.argtypes=[ct.c_int]+[ct.c_void_p]*5+[ct.c_double,ct.c_int,ct.c_int,ct.c_void_p]
colour.restype=None
# n knots, AR1, nightly shared term, plate half width, spectral interval
family={
    'slope':(2,0,0,0.,None),'curved':(3,0,0,0.,None),
    'colour':(3,0,1,0.,None),'colourplate':(3,0,1,.01,None),
    'lag':(1,1,1,0.,None),'lagcurve':(3,1,1,0.,None),'lagplate':(3,1,1,.01,None),
    'longcp':(3,0,1,0.,(2.05,2.18)),'extcp':(3,1,1,0.,(2.05,2.18)),
    'lagonly':(1,1,0,0.,None),'coltight':(3,0,1,.002,None),
    'lagtight':(3,1,1,.002,None),'constnight':(1,0,1,0.,None),
    'lagflat':(1,1,1,.01,None),'longflat':(1,0,1,0.,(2.05,2.18))}
keys=[c+v for c in family for v in ('','_shared')]
def accumulated(raw,ns,T,rho):
    # Covariance (1-rho)*R_file + rho*11' for each whitened
    # coordinate. raw contains statistics calculated with R_file alone.
    a=1.-rho
    out=raw[:,:2].copy()
    den=a+rho*(T@raw[:,5])
    offset=T@raw[:,2:5]
    correction=np.column_stack([-rho*(offset**2).sum(1)/den,3.*np.log(den/a)])
    out[:,1]+=3.*ns*np.log(a)
    # Distribute the correction evenly so the sum is exact.
    out+=T.T@(correction/T.sum(1)[:,None])
    out[:,0]/=a
    return out
class Spectrum(Phase):
    def __init__(self,kind):
        exact();assert SET=='all' and CLOCK=='bary'
        base=kind.removesuffix('_shared')
        super().__init__('shared' if base!=kind else 'base')
        self.kind=kind
        self.knots,self.ar,self.night,width,window=family[base]
        self.retain=None
        self.fiber=int(bool(self.night))
        low,high=window or (2.025,2.15)
        if window:
            self.rec,uv,t,e=getarray(False,'three',low,high)
            np.testing.assert_array_equal(t,self.t)
            np.testing.assert_array_equal(e,self.e)
            np.testing.assert_array_equal(uv,self.uv)
            self.ns=np.array(list(map(len,self.rec)),np.int32)
            self.data=np.ascontiguousarray(np.vstack(self.rec),float)
        self.T=np.eye(7)[self.e].T
        self.basis=[]
        for rec in self.rec:
            wavelength=rec[:,0]*1.e6
            frac=(wavelength-low)/(high-low)
            assert np.all((frac>0.)&(frac<1.))
            if self.knots==1:left=np.ones_like(frac);right=1.-left
            if self.knots==2:left=1.-frac;right=frac
            if self.knots==3:left=np.maximum(1.-2.*frac,0.);right=np.maximum(2.*frac-1.,0.)
            d=np.diff(wavelength)/.00219825
            assert min(d)>.998 and max(abs(d-np.rint(d)))<.002
            step=np.r_[0.,np.rint(d)]
            self.basis.append(np.column_stack([left,1.-left-right,right,step]))
        self.B=np.ascontiguousarray(np.vstack(self.basis),float)
        self.args=(len(self.t),self.ns.ctypes.data,a(self.data),a(self.uv))
        def new(k,l,h,init):
            i=self.dim
            self.lo=np.r_[self.lo,l];self.scale=np.r_[self.scale,h-l];self.init=np.r_[self.init,init]
            self.names.append(k);self.dim+=1
            return i
        if self.knots>1:self.names[8]='Kblue'
        self.mid=new('Kmid',.1,.85,.47) if self.knots==3 else 8
        self.red=new('Kred',.1,.85,.47) if self.knots>=2 else 8
        self.plate=new('scale',1.-width,1.+width,1.) if width else None
        if self.night:self.np=new('night_AR' if self.ar else 'night_fraction',0.,.90 if self.ar else 1.,.20)
    def cparg(self,x,xy):
        A=np.empty((self.nt,6))
        A[:,:2]=xy[:,:2]/(x[self.plate] if self.plate else 1.)
        A[:,2]=x[8];A[:,3]=x[11+self.e];A[:,4]=x[self.mid];A[:,5]=x[self.red]
        return A
    def cp(self,A,rho,common=0.):
        assert A.flags.c_contiguous and A.shape==(self.nt,6)
        raw=np.empty((self.nt,6))
        colour(*self.args,a(A),a(self.B),rho,self.ar,self.fiber,a(raw))
        if self.ar:return accumulated(raw,self.ns,self.T,common)
        return combine_blocks(raw[:,:5],self.ns,rho,rho*common,self.T)
    def components(self,x,xy,vel,common=0.):
        cp=self.cp(self.cparg(x,xy),x[9],x[self.np] if self.night else 0.)
        return cp,rv_ll(vel,x[7],x[10],common,self.shared)
def dense_check(p,x,subset):
    # Independent projected spectral covariance, including the instrumental
    # fibre throughput computed by numerical integration (not the C++ series).
    from scipy.special import j0
    from numpy.polynomial.legendre import leggauss
    u,w=leggauss(64);u=2.*(u+1.)
    w*=u*np.exp(-.5*(u/2.56)**2);w/=w.sum()
    z=orbit(x,p.allt);A=p.cparg(x,z[:p.nt])
    common=x[p.np] if p.night else 0.
    fast=p.cp(A,x[9],common)
    result=[]
    for e in subset:
        files=np.flatnonzero(p.e==e)
        data=[];L=[];Rs=[]
        for k in files:
            d=p.rec[k];B=p.basis[k]
            ratio=B[:,:3]@A[k,[2,4,5]]
            if p.fiber:
                s=ratio/(1.+ratio)*np.linalg.norm(A[k,:2])
                ratio=ratio*(j0(np.outer(2.*np.pi*MAS*s/d[:,0],u))@w)**2
            data.append(reference_code(d,p.uv[k],A[k,:2],ratio[:,None]))
            V=d[:,20:29].reshape(-1,3,3)
            L.extend((V*np.sqrt(d[:,None,17:20]+A[k,3]**2))@V.swapaxes(1,2))
            if p.ar:
                pix=np.cumsum(B[:,3])
                Rs.append(x[9]**abs(pix[:,None]-pix))
            else:
                rho=x[9];j=rho*common
                Rs.append(np.eye(len(B))*(1.-rho)+rho-j)
        f=block_diag(*L)
        R=block_diag(*Rs)
        cov=((1.-common)*R+common) if p.ar else (R+common*x[9])
        H=f@np.kron(cov,np.eye(3))@f.T
        y=np.vstack(data).ravel()
        Q=np.linalg.cholesky(H)
        b=np.linalg.solve(Q,y)
        v=np.r_[b@b,2.*np.log(Q.diagonal()).sum()]
        np.testing.assert_allclose(v,fast[files].sum(0),atol=2.e-6,rtol=2.e-9)
        result.append(np.max(abs(v-fast[files].sum(0))))
    return max(result)
def validate():
    rows=[];rng=np.random.default_rng(4409401)
    for kind in keys:
        p=Spectrum(kind)
        x=p.init.copy();t=p.function(x)
        if not family[kind.removesuffix('_shared')][-1] and not p.ar:
            q=Extra('night_shared' if p.shared else 'night') if p.night else Phase('shared' if p.shared else 'base')
            np.testing.assert_allclose(t,q.function(q.init),atol=1.e-7,rtol=1.e-11)
        for k in range(2):
            x=p.transform(rng.uniform(.20,.80,p.dim)) if k else p.init.copy()
            x[9]=.75 if k else .32
            if p.night:x[p.np]=.24
            if p.knots>1:x[p.red]=.395
            # Include two multi-exposure epochs and one with many gaps.
            subset=(4,2) if k else (3,4)
            err=dense_check(p,x,subset)
            rows.append(dict(kind=kind,draw=k,d=p.dim,n=p.nt,channels=sum(p.ns),test_err=err,lnL=p.function(x)))
    write('colour_validation',rows);print(len(rows),max(r['test_err'] for r in rows))
def run(kind,r,live):
    model=Spectrum(kind);seed=2703204+keys.index(kind)*100+r
    algo='rwalk' if r%2==0 else 'rslice'
    now=time.time()
    def progress(z,n,c,**kwargs):
        if n%3000==0:print(n,c,z.logz,z.delta_logz,time.time()-now,flush=True)
    s=dynesty.NestedSampler(model.function,model.transform,model.dim,nlive=live,sample=algo,
           bound='multi',walks=54,slices=6,rstate=np.random.default_rng(seed))
    s.run_nested(dlogz=.075,print_func=progress)
    z=s.results
    params=dict(variant=kind,task=r,live=live,alg=algo,seed=seed,lnZ=z.logz[-1],lnZe=z.logzerr[-1],
                maxlogl=z.logl.max(),ncall=z.ncall.sum(),time=time.time()-now,
                files=model.nt,epochs=len(set(model.e)),channels=sum(model.ns))
    store(kind+'_%02d'%r,model,z.samples,z.logwt,z.logl,params)
if __name__=='__main__':
    if sys.argv[1]=='check':validate()
    else:
        opts=[c+v for c in sys.argv[1].split(',') for v in ('','_shared')]
        run(opts[int(sys.argv[2])%len(opts)],int(sys.argv[2])//len(opts),int(sys.argv[3]))

