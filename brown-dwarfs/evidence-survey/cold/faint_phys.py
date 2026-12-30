"""Physical vs unconstrained amplitudes in the stand-alone search on B.

The star provides the distance scale but no velocity or sky residual is
available to the fit. A common prior and the same visit mask are used
for the jitter of every model. A fixed clock is an explicitly selected
diagnostic. The blind interval has a log-uniform period prior.
"""
from faint_scan import *
from scipy.special import roots_legendre
class Test:
    def __init__(self,key,mode,harm):
        d,drop=epochs(key,mode)
        t,u,v,y,s,A,z=readout(d,mode,harm)
        Q,b=np.linalg.qr(A,mode='complete')
        B=Q[:,A.shape[1]:]
        val,R=np.linalg.eigh((B.T*s**2)@B)
        assert val.min()>0.
        self.val=val;self.R=R.T@B.T;self.y=self.R@y
        self.t=t;self.u=u;self.v=v;self.init=(A,y,s)
        self.PI=float(systems[key]['plx_A'])
        self.key=key;self.mask=mode;self.harm=harm
        self.mode=mode
        self.epoch=1./float(CAT[systems['w27']['b_id']]['astro_circ_freq'])
        self.info=dict(key=key,mode=mode,harm=harm,pi=self.PI,span=np.ptp(t),n=len(t),dof=len(val),selected=self.epoch)
        self.bank={}
    def grid(self,k):
        if k not in self.bank:
            x,g=roots_legendre(k)
            j=.006*np.exp(4.5*(x+1.))
            C=self.val[None,:]+j[:,None]**2
            V=1./C
            Z=np.log(.5*g)-.5*(np.log(C)+V*self.y**2).sum(axis=1)
            self.bank[k]=j,V,Z-logsumexp(Z)
        return self.bank[k]
    def change(self,a,k):
        j,V,Z=self.grid(k)
        x=a@self.R.T
        return logsumexp((x*(self.y-.5*x))@V.T+Z[None,:],axis=1)
    def compare(self,q,k):
        X,y,s=self.init;j,V,Z=self.grid(k)
        error=0.
        for i in [1,k//6,k//2,k-2]:
            l,W,_=projector(X,y,s,j[i])
            c=np.sum((q@W.T)**2,axis=1)-2.*((q@W.T)@(W@y))
            a=q@self.R.T
            b=(a*(a-2*self.y))@V[i]
            error=max(error,np.max(abs(b-c)))
        return error
    def gaussian(self,F,scale,k):
        # A wide Gaussian prior for each unrestricted angular coefficient
        # provides an angular-only comparison. It need not be physical.
        j,V,Z=self.grid(k)
        out=[];err=0.
        for i in range(0,len(F),96):
            D=plane(F[i:i+96],self.t,self.u,self.v)
            G=self.R@D
            R=np.einsum('sj,ijk->isk',V*self.y[None,:],G,optimize=True)
            H=np.einsum('sj,ijk,ijl->iskl',V,G,G,optimize=True)
            M=np.eye(4)+H*scale**2
            W=np.linalg.solve(M,R[:,:,:,None])[:,:,:,0]
            l=.5*(scale**2*(R*W).sum(axis=2)-np.linalg.slogdet(M)[1])
            if i==0:
                for t0 in [0,k//3,k//2]:
                    A,y,s=self.init
                    base,Q,_=projector(A,y,s,j[t0])
                    g=Q@D[0]
                    X=np.eye(len(Q))+scale**2*(g@g.T)
                    delta=-.5*(np.linalg.slogdet(X)[1]+(Q@y)@(np.linalg.solve(X,Q@y)-Q@y))
                    err=max(err,abs(delta-l[0,t0]))
            out.append(logsumexp(l+Z,axis=1))
        return np.concatenate(out),err
def compare_freq(obj,tag):
    tab=[]
    for scale in [.25,1.,2.]:
        v=[]
        for n,k in [(16,128),(32,192)]:
            nl=int(n*np.ptp(obj.t)*(.1-1./300.))+1
            F=np.linspace(1./300.,.1,nl)
            w=1./F;w[[0,-1]]*=.5;w/=w.sum()
            f,err=obj.gaussian(np.r_[1./obj.epoch,F],scale,k)
            near=abs(F-1./obj.epoch)<1./np.ptp(obj.t)
            full=logsumexp(f[1:]+np.log(w))
            v.append(np.r_[f[0],full])
        tab.append(dict(**obj.info,scale=scale,log_fixed=f[0],log_scan=full,log_max=max(f[1:]),best=1./F[np.argmax(f[1:])],
                        near=vf.norm(f[1:]+np.log(w))[near].sum(),num_err=max(abs(v[1]-v[0])),test=err,nfreq=nl))
        assert err<1.e-6
    path=vf.OUT/tag;path.mkdir(exist_ok=True)
    vf.save(path/f'gauss_{obj.key}_{obj.mode}_{obj.harm}.csv',tab)
def kepler(obj,p,e,phase):
    m=T*((obj.t[None,:]/p[:,None]+phase[:,None]+.5)%1.-.5)
    a=e[:,None];z=m+np.copysign(.85*a,m)
    for j in range(12):
        dx=(z-a*np.sin(z)-m)/(1.-a*np.cos(z));z-=dx
        if np.max(abs(dx))<1.e-12:break
    assert np.max(abs(z-a*np.sin(z)-m))<1.e-9
    return np.cos(z)-a,np.sqrt(1.-a*a)*np.sin(z)
def physical(obj,tag,rep,power):
    seed=vf.nums(f'motionB_{obj.key}_{obj.mask}_{obj.harm}_{tag}_{rep}')
    n=1<<power
    u=qmc.Sobol(7,seed=seed).random_base2(power)
    info=dict(**obj.info,seed=seed,rep=rep,N=n)
    out=[]
    priors=[(50.,'ratio'),(50.,'heavy'),(50.,'edge'),(30.,'edge'),(80.,'edge'),(80.,'ratio'),(80.,'heavy')]
    for period in ['fixed','wide']:
        p=10.*30.**u[:,0] if period=='wide'else np.full(n,obj.epoch)
        for m,law in priors:
            mass=.001*m*100.**u[:,1] if law=='ratio' else (13.**u[:,1]if law=='heavy'else np.full(n,13.))
            axis=amplitude(p,mass,m,obj.PI)
            rel=np.cbrt((m+mass)/J*(p/Y)**2)
            e=u[:,2]*np.clip(1.-3.*.000477895/rel,.001,.7)
            f=u[:,3]-.5;ci=2.*u[:,4]-1.;node=T*u[:,5];w=T*u[:,6]
            X=np.c_[p,e,f,axis,ci,node,w]
            vals=np.empty(n);diff=0.;test=0.;poserr=0.
            for sl in vf.chunks(u,768):
                x,y=shapes(obj.t,X[sl]);a=x*obj.u+y*obj.v
                v=obj.change(a,96);vv=obj.change(a,144)
                diff=max(diff,np.max(abs(v-vv)))
                vals[sl]=vv
                if sl.start==0:
                    test=obj.compare(a[:6],96)
                    for j in range(6):
                        xy=check.orbit(obj.t,*X[j,:3])[0]@check.matrix(X[j]).T
                        poserr=max(poserr,abs(xy[:,:2]-np.c_[x[j],y[j]]).max())
            assert max(test,poserr)<1.e-6,(test,poserr)
            wt=vf.norm(vals)
            r=dict(**info,period=period,MB=m,law=law,logz=vf.logmean(vals),maximum=max(vals),ess=1./(wt@wt),peak=max(wt),
                 near=wt[abs(1./p-1./obj.epoch)*np.ptp(obj.t)<1.].sum(),rule=diff,test=test,check=poserr)
            vf.qstats(r,'mass',mass,wt);vf.qstats(r,'axis',axis,wt);vf.qstats(r,'e',e,wt)
            out.append(r)
    path=vf.OUT/tag;path.mkdir(exist_ok=True)
    vf.save(path/f'phys_{obj.key}_{obj.mask}_{obj.harm}_{rep}.csv',out)
    print(obj.mask,obj.harm,max(r['rule']for r in out),[(r['MB'],r['law'],round(r['logz'],4))for r in out],flush=True)
if __name__=='__main__':
    tag,configs,n=sys.argv[1:4];cases=configs.split(',')
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(cases));mode,harm=cases[j].split('/')
    g=Test('w27',mode,int(harm))
    if int(n)>0:physical(g,tag,rep,int(n))
    else:compare_freq(g,tag)
