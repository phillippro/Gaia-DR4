"""Independent proposal for nonlinear calibration in the pair tests.

Fit a quadratic regression of the log detector correction on white
calibration coordinates in a *pilot* sample. Use that approximation to
construct a mixture proposal for calibration at fixed sky orbit only.
Discard the pilot and compute all final weights with the original
likelihood and the full normalized mixture proposal. The approximation
does not enter the final density.
"""
from pixel_signal import *
from scipy.special import ndtr

class Tilt(Series):
    def setup(self):
        self.code='j2'if self.plx==33.063477912 else 'other'
        self.I=I=VisitIntegral(self.m)
        m=self.m;c=self.c
        self.nx=c.b+1
        self.cdfs=np.cumsum(np.exp(m.terms(self.X)-self.z[:,None]),axis=1)
        self.cdfs[:,-1]=1.
        self.Bcov=[]
        err=0.
        # Conditional covariance after marginalizing the two types
        # of jitter. Verify against a direct inverse at selected scales.
        D=c.M@m.V
        for i,j in enumerate(m.j):
            C=c.inv+(D*m.inv[:,i])@D.T
            if i%16==0:
                T=c.K.copy();b=c.b
                T[b:,b:]+=np.linalg.inv(m.L@m.L.T)/j**2
                err=max(err,max(abs(np.linalg.inv(T)[:b,:b]-C).ravel()))
            self.Bcov.append(np.linalg.cholesky(C))
        assert err<1.e-6,err
        self.ver=err;self.Bcov=np.array(self.Bcov)
    def real(self,loc,Z):
        i=np.minimum(np.sum(ndtr(Z[:,0,None])>self.cdfs[loc],1),len(self.m.j)-1)
        j=self.m.j[i]
        mu,l=self.I.center(self.X[loc],j)
        off=np.einsum('nij,nj->ni',self.Bcov[i],Z[:,1:])
        return j,l,mu,off
    def pilot(self,rng,nrun):
        p=self.nx
        n=len(self.X)
        Z=rng.standard_normal((nrun,p))
        loc=rng.choice(n,size=nrun,replace=(n<nrun))
        j,l,mu,off=self.real(loc,Z)
        E,e=self.I.solve2(mu+off,self.X[loc],j,3)
        use=np.flatnonzero(np.isfinite(E))
        assert len(use)>.45*nrun
        ix=loc[use]
        self.ver=max(self.ver,e)
        # Map image-plane deviations onto the leading independent
        # coordinates of the long-orbit posterior.
        S=self.X-self.X.mean(0)
        val,V=np.linalg.eigh(S.T@S/n)
        C=S@V[:,-7:]/np.sqrt(np.maximum(val[-7:],.001))[None]
        W=np.minimum(np.maximum(C,-4.),4.)
        u=Z[use];v=W[ix];N=len(u)
        a,b=np.triu_indices(p)
        c,d=np.triu_indices(v.shape[1])
        X=np.c_[np.ones(N),u,u[:,a]*u[:,b],(u[:,:,None]*v[:,None,:]).reshape(N,-1),v,v[:,c]*v[:,d]]
        # Mild ridge and limited influence of distant particles, used
        # solely for proposal construction.
        h=E[use]
        w=np.ones(N)
        for _ in range(3):
            Y=X*w[:,None]
            A=np.linalg.solve(Y.T@X+np.eye(X.shape[1])*max(5.,.004*N),Y.T@h)
            loss=h-X@A
            w=1./np.hypot(1.,loss/2.)
        Q=np.zeros((p,p))
        Q[a,b]=A[1+p:1+p+len(b)]
        K=np.eye(p)-Q-Q.T
        u0=A[1:1+p]+W@A[1+p+len(b):1+p+len(b)+p*v.shape[1]].reshape(p,-1).T
        s,U=np.linalg.eigh(K)
        inv=(U/np.clip(s,.50,2.5))@U.T
        mean=u0@inv
        mag=np.sqrt(np.sum(mean**2,axis=1))
        mean/=np.maximum(1.,mag/4.7)[:,None]
        cov=inv*1.05
        info=dict(pilot=nrun,usable=N,scatter=np.std(h),rmse=np.std(loss),linear_mu=np.median(mag),largest=max(mag),
                  min_pre=min(s),max_pre=max(s))
        return mean,cov,info
    def prepare2(self,seed,rule,nrun):
        r=np.random.default_rng(seed)
        self.setup()
        mean,cov,diag=self.pilot(r,nrun)
        g=np.linalg.cholesky(cov)
        z=r.standard_normal(mean.shape)
        # Eleven percent defensive sampling from the original Gaussian.
        use=r.random(len(z))>.11
        z[use]=mean[use]+z[use]@g.T
        if self.code=='j2':
            # The Moffat shape is close to a hard upper bound for
            # J1347. Condition the tilted component on its allowed
            # range at fixed first variate (the jitter draw).
            c=self.c;I=self.I
            pt=I.idx;p=c.par[pt];b0=c.p[p]
            lo=b0*(1.-b0/c.a.lo[p]);hi=b0*(1.-b0/c.a.hi[p])
            jj=np.minimum(np.sum(ndtr(z[:,0,None])>self.cdfs,axis=1),len(self.m.j)-1)
            mu,_=I.center(self.X,self.m.j[jj])
            d=cov[1:,0]/cov[0,0];C=cov[1:,1:]-np.outer(d,cov[0,1:])
            b=mean[:,1:]+(z[:,0]-mean[:,0])[:,None]*d
            L=self.Bcov[jj,pt,:]
            center=mu[:,pt]+np.sum(b*L,axis=1)
            v=L@C
            scale=np.sqrt(np.sum(v*L,axis=1))
            x=ndtr((lo-center)/scale)
            w=ndtr((hi-center)/scale)
            prop=w-x
            assert min(prop)>1.e-12
            u=ndtri(x+r.random(len(z))*prop)
            old=np.sum((z[:,1:]-b)*L,axis=1)/scale
            z[use,1:]+=((u-old)/scale)[use,None]*v[use]
            test=mu[:,pt]+np.sum(z[:,1:]*L,axis=1)
            accept=(test>lo)&(test<hi)
            assert np.all(accept[use])
            fix=np.where(accept,-np.log(prop),-np.inf)
            diag.update(median_truncation=np.median(prop),min_truncation=np.min(prop))
        else:fix=np.zeros(len(z))
        normal=lambda a:-.5*np.sum(a*a,axis=1)
        l0=normal(z)
        l1=normal(np.linalg.solve(g,(z-mean).T).T)-sum(np.log(np.diag(g)))+fix
        self.logdensity=l0-np.logaddexp(l0+np.log(.11),l1+np.log(.89))
        assert max(self.logdensity)<-np.log(.11)+1.e-9
        self.q=rule
        self.j,self.l,self.mu,off=self.real(np.arange(len(z)),z)
        self.B=self.mu+off
        y,e=self.I.solve2(self.B,self.X,self.j,self.q)
        self.delta=y
        self.ver=max(self.ver,e)
        diag.update(changed=use.mean(),meanweight=np.exp(self.logdensity).mean(),
                   essdensity=np.exp(2*logsumexp(self.logdensity)-logsumexp(2*self.logdensity)))
        return diag
def run2(tag,code,count,rule,pilot,laws,rep):
    a=Tilt('stateMain'if code not in ('bc','vc')else 'hold',code,'base',rep,count)
    seed=zlib.crc32(f'tilt_{tag}_{code}_{rep}_{rule}'.encode())
    seed1=(seed+33991)%2**32
    diag=a.prepare2(seed1,rule,pilot)
    print(diag,flush=True)
    n=a.n;c=a.c;d=a.data
    z=a.delta+a.logdensity
    diag.update(code=code,tag=tag,rep=rep,seed=seed,rule=rule)
    summary=details(diag,z,dict(m=d['mass'],P=d['h'][:,0],F=d['frac'],j=a.j,plx=a.B[:,4]+c.p[4]))
    print('base',*[round(summary[k],5)for k in ('logmean','ess','peak','half','m50','F50','j50')],flush=True)
    u=qmc.Sobol(7,seed=seed).random_base2(int(np.log2(count)))
    assert len(u)==count
    rows=[];bins=[]
    for law in laws.split(','):
        if law=='none':continue
        scenes,x=a.scenes(u,law)
        L=a.evaluate(scenes,True)
        for k in L['detector']:L['detector'][k]=L['detector'][k]+a.logdensity
        label=dict(tag=tag,code=code,form='base',rep=rep,seed=seed,law=law,count=count,repeat=1,rule=rule,match=a.err,
                   verify=a.ver,stored=a.chk,nvisit=n,plx=a.plx)
        report(label,L,x,rows,bins)
    path=WIN/tag;path.mkdir(exist_ok=True)
    save(path/f'pilot_{code}_{rep}.csv',[summary])
    if rows:
        save(path/f'trial_{code}_{rep}.csv',rows)
        save(path/f'bands_{code}_{rep}.csv',bins)
if __name__=='__main__':
    tag,codes,count,rule,pilot,laws=sys.argv[1:7]
    a=codes.split(',');r,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    run2(tag,a[i],int(count),int(rule),int(pilot),laws,r)

