"""Score residual orbital motion after the nonlinear two-body fit.

Construct a local four-column projected circular orbit on each source.
Integrate common pointing shifts, random changes in profile width and
contrast visit by visit. Refit by projection all global parameters
including the physical outer orbit and absolute trajectory. Evaluate
the largest power across time scales with cluster sign resampling of
the null score. These are diagnostics, not fixed-frequency probabilities.
"""
from direct_arc import *
from scipy.special import gammaincc
from scipy.optimize import minimize_scalar

def baseline(code):
    d=Detector(code,"common")
    with np.load(WIN/'directTrial'/f'solution_{code}_base_0.6_1.npz')as h:
        p=h['p']
        d.loss(p)
        assert max(abs(h['score']-d.L))<1.e-5
    return d,p

def fixed_weights(d):
    a=d.a
    return 1./(1.+d.chi/((a.m-3.)*a.cut**2))/d.arc.sigma**2

def specification(code,name):
    common=.33 if code.startswith('a')else .12
    return dict(fixed=(common,0.,0.),narrow=(common,.003,.01),
        optical=(common,.010,.025),wide=(common,.03,.06),
        width=(common,.015,0.),variable=(common,0.,.04),pointing=(1.,0.,0.))[name]

def precision(H,tol=1.e-10):
    z=1./np.sqrt(np.maximum(np.diag(H),1.e-20))
    h=H*z[:,None]*z
    l,q=np.linalg.eigh(h);keep=l>max(l)*tol
    w=q[:,keep]*z[:,None]/np.sqrt(l[keep])
    return w@w.T,sum(keep)
def G(X,j):
    # Each row is an independent transit. Regroup and eliminate
    # any local parameters with unit-variance Gaussian priors.
    n=X.shape[-1]-j
    if not j:return X
    C=X[:,n:,n:]+np.eye(j)
    h=X[:,:n,n:]
    return X[:,:n,:n]-h@np.linalg.solve(C,h.transpose(0,2,1))
def harmonic(t,U,f):
    a=T*np.atleast_1d(f)[:,None]*t
    return np.concatenate([np.cos(a)[:,:,None]*U,np.sin(a)[:,:,None]*U],axis=2)
class Residual:
    def __init__(self,d,case):
        self.a=d;self.case=case
        j,w,t=specification(d.arc.code,case)
        n=self.n=d.c.n
        self.t=d.arc.t*Y
        self.U=d.arc.U
        self.set=(j,w,t)
        self.m=d.H.shape[-1]
        self.weight=fixed_weights(d)
        self.first=d.q.first
        self.all=lambda h:np.add.reduceat(h,self.first,0)
        self.opt=d.H[:,:,8+d.index+1]
        self.frac=d.H[:,:,8+d.index]
        # Last two unpenalized columns are the shifts of the two
        # visible sources, leaving the other one fixed.
        a=np.concatenate([d.y[:,:,None],d.H,(d.db-d.dd)[:,:,None],d.dd[:,:,None],
            d.db[:,:,None]*j,self.opt[:,:,None]*w,self.frac[:,:,None]*t],2)
        self.Z=a
        C=self.all((a.transpose(0,2,1)@a)*self.weight[:,None,None])
        H=G(C,3)
        self.H=H
        m=self.m
        F=H[:,1:m+1,1:m+1].sum(0)
        inv,self.rank=precision(F)
        self.inv=inv
        self.cal=-inv@H[:,1:m+1,0].sum(0)
        self.y=H[:,0,0]+2.*H[:,0,1:m+1]@self.cal+np.einsum('ijk,j,k->i',H[:,1:m+1,1:m+1],self.cal,self.cal)
        self.b=[]
        for k in (0,1):
            s=m+1+k
            V=H[:,s,1:m+1]
            g=H[:,s,0]+V@self.cal
            D=H[:,s,s]
            K=np.diag(D)-V@inv@V.T
            self.b.append((g,K,V,D))
        self.beta=H[:,1:m+1,0]+H[:,1:m+1,1:m+1]@self.cal
    def evaluate(self,k,f):
        g,K,V,D=self.b[k]
        A=harmonic(self.t,self.U,f)
        u=(A.transpose(0,2,1)@K)@A
        b=np.einsum('ijk,j->ik',A,g)
        x=-np.linalg.solve(u,b[:,:,None])[:,:,0]
        power=-np.sum(x*b,axis=1)
        return power,x,u
    def check(self,k,f):
        # Independent QR/SVD solution on original weighted intensities
        # including the 3n local prior rows, not the normal equations.
        d=self.a
        n=self.n;m=self.m;l=len(d.y);a=d.y.shape[1]
        y=self.Z[:,:,:1+m]
        z=harmonic(self.t,self.U,f)[0][d.q.i,None,:]*self.Z[:,:,1+m+k,None]
        p=np.c_[y.reshape(l*a,m+1),z.reshape(l*a,4)]
        X=np.zeros((l*a,3*n));L=np.arange(l*a)
        X[L[:,None],3*np.repeat(d.q.i,a)[:,None]+np.arange(3)]=self.Z[:,:,-3:].reshape(-1,3)
        M=np.column_stack((p,X))*np.sqrt(np.repeat(self.weight,a))[:,None]
        M=np.vstack((M,np.c_[np.zeros((n*3,5+m)),np.eye(n*3)]))
        def value(A):
            y=A[:,0];B=A[:,1:]
            return sum((y-B@np.linalg.lstsq(B,y,rcond=1.e-9)[0])**2)
        base=value(np.delete(M,np.s_[m+1:m+5],axis=1))
        score=value(M)
        p=self.evaluate(k,f)[0][0]
        e=max(abs(p-(base-score)),abs(sum(self.y)-base))
        assert e<2.e-4,(e,p,base,score)
        return e
    def blind(self,k,freq,reps,seed,group):
        # Wild sign scores of the null residuals, including the global
        # fit projection. Preserve complete temporal blocks. Report the
        # tail across the full search grid, without a local frequency
        # refinement in the test or in its resamples.
        rng=np.random.default_rng(seed)
        z=np.unique(np.floor(self.t/group).astype(int),return_inverse=True)[1]
        flip=rng.choice([-1.,1.],size=(max(z)+1,reps))[z]
        g,K,V,D=self.b[k]
        h=g[:,None]*flip-V@self.inv@(self.beta.T@flip)
        high=np.zeros(reps);allP=[]
        for i in range(0,len(freq),192):
            f=freq[i:i+192]
            X=harmonic(self.t,self.U,f)
            Y=X.transpose(0,2,1)
            F=(Y@K)@X
            L=np.linalg.cholesky(F)
            # Use an explicit small inverse for the repeated solves.
            A=(np.linalg.inv(L)@Y).reshape(-1,self.n)
            v=A@g;test=np.sum(v.reshape(-1,4)**2,axis=1)
            r=A@h
            q=np.sum(r.reshape(-1,4,reps)**2,axis=1)
            high=np.maximum(high,q.max(0))
            allP.extend(test)
        P=np.array(allP)
        return P,high,len(set(z))
def near(y,f,power,k,npeak=12):
    out=[]
    Tspan=np.ptp(y.t)
    for j in np.argsort(-power):
        if any(abs(z['freq']-f[j])*Tspan<1.5 for z in out):continue
        h=.5*(f[1]-f[0])
        fit=minimize_scalar(lambda r:-y.evaluate(k,r)[0][0],bounds=(max(f[0],f[j]-h),min(f[-1],f[j]+h)),method='bounded',options={'xatol':1.e-12})
        p,x,K=y.evaluate(k,fit.x)
        sv=np.linalg.svd(x[0].reshape(2,2),compute_uv=False)
        d=y.a
        M=d.mass*(d.p[6]if k else 1.-d.p[6])
        a=(M/J/(fit.x*Y)**2)**(1./3.)
        outer=(d.mass/J*d.orbit[0]**2)**(1./3.)*(1.-d.orbit[1])
        mp=sv[0]*M/(a*d.arc.plx)
        v=harmonic(y.t,y.U,fit.x)[0]@x[0]
        g,H,V,D=y.b[k]
        gain=-2.*g*v-D*v*v+v*(D*v-H@v)
        assert abs(sum(gain)-p[0])<1.e-5
        out.append(dict(rank=len(out)+1,grid=f[j],test=power[j],freq=fit.x,P=1./fit.x,fit=p[0],local=gammaincc(2.,.5*p[0]),
                   major=sv[0],minor=sv[1],nominal_mass=mp,host=M,hierarchy=outer/a,peak_visit=max(gain),
                   **{'x'+str(i):v0 for i,v0 in enumerate(x[0])}))
        if len(out)>=npeak:break
    return out
def run_scan(tag,code,name,df,reps):
    d,p=baseline(code)
    r=Residual(d,name)
    f=np.linspace(1./300.,2.,int(np.ptp(r.t)*(2.-1./300.)*df)+1)
    check=r.check(0,1./19.357)
    path=WIN/tag;path.mkdir(exist_ok=True)
    lab=dict(tag=tag,code=code,model=name,jitter=r.set[0],width=r.set[1],contrast=r.set[2],visits=r.n,
             dof=r.m,rank_full=r.rank,gridlen=len(f),reps=reps,verify=check,null=sum(r.y))
    rows=[];peaks=[]
    for k in (0,1):
        for group in [1.,3.]:
            seed=zlib.crc32(f'search_{tag}_{code}_{name}_{k}_{group}'.encode())
            power,high,ng=r.blind(k,f,reps,seed,group)
            q=dict(**lab,side=k+1,group=group,ng=ng,seed=seed)
            best=near(r,f,power,k)
            p0=max(power)
            raw=np.quantile(high,[.5,.95,.99])
            rows.append(dict(**q,maximum=p0,period=best[0]['P'],mass=best[0]['nominal_mass'],hierarchy=best[0]['hierarchy'],
                        null50=raw[0],null95=raw[1],null99=raw[2],exceed=sum(high>=p0),tail=(1.+sum(high>=p0))/(1.+reps)))
            print(code,name,k+1,group,*[round(rows[-1][c],6)for c in ('maximum','period','mass','hierarchy','null50','tail')],flush=True)
            if group==1.:
                peaks.extend(dict(**q,**h)for h in best)
                np.savez_compressed(path/f'grid_{code}_{name}_{k}.npz',f=f,power=power)
    save(path/f'top_{code}_{name}.csv',peaks)
    save(path/f'global_{code}_{name}.csv',rows)
if __name__=='__main__':
    tag,codes,names,df,reps=sys.argv[1:6]
    jobs=list(product(codes.split(','),names.split(',')))
    run_scan(tag,*jobs[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],int(df),int(reps))
