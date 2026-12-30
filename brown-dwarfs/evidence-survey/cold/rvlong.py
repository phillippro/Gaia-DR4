"""Field-star period and velocity inference, including alternate reductions.
Normalized conditional evidences and independent randomized integrations.
"""
from rvfield import *
def wrap(x):return (x+np.pi)%T-np.pi
class Orb:
    def __init__(self,d):
        self.d=d;self.key=d.name
        # P center and width are proposal scales only. Integrals include
        # the specified ranges in log P, log K and eccentricity vector.
        self.sig=.25;self.cap=.85;self.epoch=2458500.
        self.plim=(1900.,5500.);self.klim=(1.,200.)
        self.seed=np.array([3250.,.04,2454994.,np.radians(245.),35.1])
        self.step=np.array([.02,.05,.04,.04,.06])
        if d.name!='w14':
            from rvhosts import limits
            limits(self)
        self.p,self.e,self.t,self.w,self.k=self.seed
        self.lam=wrap(self.w+T*(self.epoch-self.t)/self.p)
        self.lo=np.array([np.log(self.plim[0]/self.p),-np.pi,-self.cap,-self.cap,np.log(self.klim[0]/self.k)])
        self.hi=np.array([np.log(self.plim[1]/self.p),np.pi,self.cap,self.cap,np.log(self.klim[1]/self.k)])
        ep=1.-np.exp(-.5*(self.cap/self.sig)**2)
        self.z0=-np.log((self.hi[0]-self.lo[0])*(self.hi[4]-self.lo[4])*T*T*self.sig**2*ep)+np.log(self.step).sum()
    def coords(self,x):
        p,e,t,w,k=x
        return np.array([np.log(p/self.p),wrap(w+T*(self.epoch-t)/p-self.lam),e*np.cos(w),e*np.sin(w),np.log(k/self.k)])/self.step
    def decode(self,z):
        dp,mu,a,b,dk=(z*self.step).T
        w=np.arctan2(b,a);e=np.hypot(a,b)
        p=self.p*np.exp(dp);k=self.k*np.exp(dk)
        t=self.epoch-wrap(self.lam+mu-w)*p/T
        return np.column_stack([p,e,t,w,k])
    def logp(self,z):
        a=z*self.step
        e2=np.sum(a[:,2:4]**2,axis=1)
        return np.where((e2<self.cap**2)&(a>=self.lo).all(1)&(a<=self.hi).all(1),self.z0-.5*e2/self.sig**2,-np.inf)
    def batch(self,z,u=None):
        P=self.logp(z)
        a=np.flatnonzero(np.isfinite(P))
        ll=np.full(len(z),-np.inf)
        jit=np.zeros((len(z),self.d.nj))
        for s in chunks(a):
            i=a[s]
            pred=rv(self.d.t,self.decode(z[i]))
            res=self.d.v[None,:]-pred
            if u is not None:ll[i],jit[i]=self.d.loglike(res,u[i])
            else:ll[i]=self.d.loglike(res)
        if u is not None:return P,ll,jit
        return P+ll
    def f(self,z):
        x=self.batch(z[None,:])[0]
        if np.isfinite(x):return -x
        return 1.e8+z@z
    def mode(self):
        x=self.coords(self.seed)
        if 'cold'in self.d.tags:x[2:4]=0.
        b=list(zip(self.lo/self.step,self.hi/self.step))
        opt=minimize(self.f,x,bounds=b,method='L-BFGS-B',options=dict(maxiter=340,ftol=1e-12,eps=1.e-6))
        a=opt.x
        opt=minimize(self.f,a,method='BFGS',options=dict(maxiter=160,gtol=1.e-5,eps=2e-6))
        h=.002
        z=opt.x
        H=np.empty((5,5));I=np.eye(5)*h
        for i in range(5):
            for j in range(i+1):
                r=I[i];s=I[j]
                x=np.stack([z+r+s,z-r-s,z-r+s,z+r-s])
                e=-self.batch(x)
                H[i,j]=H[j,i]=(e[0]+e[1]-e[2]-e[3])/(4*h*h)
        cov=np.linalg.inv(H);Q=np.linalg.cholesky(cov)
        assert np.isfinite(Q).all()
        return z,Q
def proposal(g,u):
    if g.key=='w03':
        # The RVS-only posterior is broad, so use direct prior sampling.
        a=u[:,:5]
        w=(a[:,2]-.5)*T
        u0=1.-np.exp(-.5*(g.cap/g.sig)**2)
        ecc=g.sig*np.sqrt(-2.*np.log(1.-u0*a[:,3]))
        z=g.lo+(g.hi-g.lo)*a
        z[:,2]=ecc*np.cos(w);z[:,3]=ecc*np.sin(w)
        z/=g.step
        return z,g.logp(z),g.coords(g.seed),np.eye(5)
    z0,Q=g.mode()
    ell=.60
    factors=np.array([.94,1.68,3.4])
    weights=np.array([ell,.34,.06])
    df=9.
    d=ndtri(u[:,:5])
    q=np.sum(d*d,axis=1)
    scale=factors[np.searchsorted(weights.cumsum(),u[:,6])]*np.sqrt(.5*df/gammaincinv(.5*df,u[:,5]))
    d*=scale[:,None];q*=scale**2
    s=gammaln((df+5.)*.5)-gammaln(df*.5)-2.5*np.log(df*np.pi)-np.log(np.diag(Q)).sum()
    logq=s+logsumexp(np.log(weights)[None,:]-5.*np.log(factors)[None,:]
            -.5*(df+5.)*np.log1p(q[:,None]/(df*factors[None,:]**2)),axis=1)
    z=z0+d@Q.T
    return z,logq,z0,Q
def calc(key,case,rep,power,tag):
    start=time.time()
    d=dataset(key,case);g=Orb(d)
    seed=nums('Rv_long_v1_'+key+'_'+case+str(rep))
    rg=np.random.default_rng(seed)
    u=qmc.Sobol(7+d.nj+1,seed=seed).random_base2(power)
    z,logq,z0,Q=proposal(g,u)
    P,ll,jit=g.batch(z,u[:,7:7+d.nj])
    p=P+ll-logq
    wt=norm(p)
    best=g.decode(z0[None,:])[0];L0,err0,r0=d.loglike(d.v[None,:],check=True)
    valid=np.isfinite(p)
    Z=logmean(p);jhi=np.argmax(p)
    x=g.decode(z[valid]);w=wt[valid]
    high=g.decode(z[[jhi]])
    mres=d.v[None,:]-rv(d.t,np.vstack([best,high,x[:15]]))
    _,err,r1=d.loglike(mres,check=True)
    if key!='w14' and r0>.0001:
        chk1=sum(g.reference(d.v[None,g.sl],256)[0]for g in d.groups)
        chk2=sum(g.reference(d.v[None,g.sl],384)[0]for g in d.groups)
        r0=abs(chk2-chk1);L0[0]=chk2
    assert np.isfinite(Z)
    v=max(abs(standard(d.t,a)-b).max()for a,b in zip(x[:3],rv(d.t,x[:3])))
    assert v<1.e-6
    mass=.75 if key=='w14'else float(next(a['fiducial_A_solar']for a in rd(P0/'targets.csv')if a['key']==key))
    f=dict(key=key,model=case,rep=rep,n=d.n,nj=d.nj,sites=' '.join(str(b.n)+b.name for b in d.groups),period_lo=g.plim[0],period_hi=g.plim[1],
        K_lo=g.klim[0],K_hi=g.klim[1],sigma_e=g.sig,e_max=g.cap,seed=seed,N=len(p),admit=valid.sum(),ess=1./(w@w),peak=w.max(),
        logZ=Z,zero=L0[0],difference=Z-L0[0],logbest=-g.f(z0),peakP=best[0],halves=abs(logmean(p[:len(p)//2])-logmean(p[len(p)//2:])),
        qr=max(err,err0),rule=max(r0,r1),velocity=v,mass_ref=mass)
    m,a=mphys(x[:,0],x[:,1],x[:,4],mass)
    for k,q in zip('P e Tperi omega K mmin asin'.split(),list(x.T)+[m,a]):qstats(f,k,q,w)
    for b,r in zip(d.groups,jit[valid].T):qstats(f,'sig_'+b.name,r,w)
    # A reproducible resampling of the joint orbital and jitter posterior.
    take=32768 if power>=16 else 4096
    ii=np.searchsorted(w.cumsum(),(np.arange(take)+rg.random())/take)
    ii=np.minimum(ii,len(w)-1);rg.shuffle(ii)
    folder=STORE/tag;folder.mkdir(exist_ok=True,parents=True)
    fn=f'{key}_{case}_{rep}'
    np.savez_compressed(folder/(fn+'.npz'),x=x[ii],jit=jit[valid][ii],idx=ii,sites=np.array(d.sites),z0=z0,Q=Q)
    f['sec']=time.time()-start
    return f
P0=P
def main():
    key,tag,models,power=sys.argv[1:5]
    ii=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    c=models.split(',');r,j=divmod(ii,len(c));case=c[j]
    if len(sys.argv)>5:r+=int(sys.argv[5])
    f=calc(key,case,r,int(power),tag)
    dest=OUT/tag;dest.mkdir(exist_ok=True,parents=True);save(dest/f'{key}_{case}_{r}.csv',[f])
    print(key,case,f['n'],f['sites'],*[round(f[k],6)for k in ('P50','e50','K50','mmin50','difference','ess','peak','rule','sec')],flush=True)
if __name__=='__main__':main()
