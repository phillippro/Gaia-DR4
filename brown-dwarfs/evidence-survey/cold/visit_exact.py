"""Integrate image-model corrections over each visit's jitter.

Use the conditional Gaussian from the linearized likelihood as the
proposal for the actual profile score. Conditional on the sky motion
and the PSF parameters, jitters in different visits are independent.
Integrate the two jitter directions for each visit with Gauss-Hermite
rules. Repeat the comparison with common calibration draws.
"""
from particle_pixels import *
from scipy.special import roots_hermitenorm

class VisitIntegral(Exact):
    def __init__(self,met):
        super().__init__(met.C)
        c=self.c;b=c.b;self.met=met;n=c.n
        # Independent, isotropic jitter in the two centres. The variables
        # in the image Jacobian are B and C-B.
        L=np.array([[1.,0.],[-1.,1.]])
        assert np.allclose(met.L,np.kron(L,np.eye(n)))
        self.order=np.c_[np.arange(n),n+np.arange(n)]
        self.j0=np.linalg.inv(L@L.T)
        self.H=c.K[b:,b:][self.order[:,:,None],self.order[:,None,:]]
        H0=np.zeros((2*n,2*n))
        H0[self.order[:,:,None],self.order[:,None,:]]=self.H
        assert np.max(abs(c.K[b:,b:]-H0))<1.e-9
        self.idx=np.flatnonzero(c.par==(c.a.n0+2))[0]
        assert c.a.tags[c.par[self.idx]]=='beta'
    def center(self,X,v):
        m=self.met;c=self.c
        t=(X@m.K+m.g)@m.V
        A=v[:,None]**2
        k=A/(1.+m.e*A)
        # Relative likelihood given the same jitter scale v. This is
        # conditional on v, before integrating over its prior.
        L=-np.sum((m.g+.5*X@m.K)*X,axis=1)+.5*np.sum(t*t*k,axis=1)
        b=c.mu-(X-(k*t)@m.V.T)@c.M.T
        return b,L
    def latent(self,B,X,j):
        c=self.c
        # Draw in residual units at the reference point.
        T0=np.c_[B,X];f=c.f;u=T0@c.K
        score=c.initial+T0@f+.5*np.sum(T0*u,axis=1)
        score-=.5*np.sum(((B+c.d)*c.h)**2,axis=1)
        g=(u[:,c.b:]+f[c.b:])[:,self.order]
        Q=self.H[None]+self.j0/j[:,None,None,None]**2
        h=Q[:,:,0,0];k=Q[:,:,1,1];d=Q[:,:,0,1]
        den=h*k-d**2
        assert min(den.ravel())>0.
        R=Q.copy()
        R[:,:,0,0]=k/den;R[:,:,1,1]=h/den
        R[:,:,0,1]=R[:,:,1,0]=-d/den
        C=np.linalg.cholesky(R)
        mu=-np.einsum('nijk,nik->nij',R,g)
        return score,g,mu,C
    def transformed(self,B,mapping='inverse'):
        c=self.c;p=c.p[c.par]
        T0=B.copy()
        jac=np.zeros(len(B))
        if mapping!='plain':
            t=self.idx
            # Use a linear coordinate in inverse Moffat shape. The
            # original measure is retained by the explicit Jacobian.
            b0=p[t]
            den=1.-B[:,t]/b0
            T0[:,t]=b0/np.maximum(den,1.e-9)-b0
            jac=-2.*np.log(np.maximum(den,1.e-9))
        ok=np.all(((T0+p)>c.a.lo[c.par])&((T0+p)<c.a.hi[c.par]),axis=1)
        T0[~ok]=0.
        return T0,np.where(ok,jac,-np.inf)
    def kernel(self,B,X,j,q,mapping='inverse',verify=False):
        c=self.c
        score,g,mu,C=self.latent(B,X,j)
        bp,logjac=self.transformed(B,mapping)
        a,w=roots_hermitenorm(q)
        wt=np.log(w)-.5*np.log(T)
        x=np.array([(u,v)for u in a for v in a])
        t=np.array([u+v for u in wt for v in wt])
        r=np.full(g.shape[:2],-np.inf)
        err=0.
        for z,u in zip(x,t):
            h=mu+np.einsum('uijk,k->uij',C,z)
            delta=h.transpose(0,2,1).reshape(len(j),-1)
            actual=np.c_[bp,X+delta]
            value=self.direct(actual,True)
            d=np.sum(h*(g+.5*np.einsum('ijk,aik->aij',self.H,h)),axis=2)
            # Caution, at the base point 'score' is sufficient to add
            # the constant once. Only the jitter term is visit-specific.
            r=np.logaddexp(r,d-value+u)
            if verify:
                z0=np.r_[B[0],(X+delta)[0]]
                e0=c.initial+z0@c.f+.5*z0@c.K@z0
                e0-=.5*np.sum(((B[0]+c.d)*c.h)**2)
                err=max(err,abs(e0-score[0]-np.sum(d[0])))
                e1=c.exact(actual[0])[0]-.5*np.sum(((bp[0]+c.d)*c.h)**2)
                err=max(err,abs(e1-value[0].sum()))
                verify=False
        assert err<2.e-6,err
        return score+r.sum(1)+logjac,err
    def solve2(self,B,X,j,q=5,mapping='inverse'):
        out=[];error=0.
        for i in range(0,len(B),32):
            s=slice(i,i+32)
            x,e=self.kernel(B[s],X[s],j[s],q,mapping,not i)
            out.append(x);error=max(error,e)
        return np.concatenate(out),error
def load_state(source,code,form,count,rep):
    if source=='hold':
        m=make('field_strip_origin'if code=='vc'else 'field_strip',form,88);c=m.C
        seed=zlib.crc32(f'W02_reference_{source}_{form}_{rep}'.encode())
        H,M,W=base_arrays('hold',rep,seed)
        u=qmc.Sobol(2,seed=seed).random_base2(17)
        jj=sample(W,u[:,0]);frac=.5+.045*ndtri(u[:,1]);p=H[jj];l=[]
        for start in range(0,len(p),2048):
            s=slice(start,start+2048)
            sky=c.project(predict(p[s],c.t))
            x=distance(sky-c.R,None,'B',frac[s])
            l.append(m.solve(x))
        l=np.concatenate(l)
        w=np.exp(l-logsumexp(l));r=np.random.default_rng(seed)
        ix=sample(w,(r.random()+np.arange(count))/count);r.shuffle(ix)
        d=dict(h=p[ix],mass=M[jj[ix]],frac=frac[ix],ln=l[ix])
        sky=c.project(predict(d['h'],c.t))
        X=distance(sky-c.R,None,'B',d['frac'])
        return m,X,d,pi
    if code.startswith('v')and source=='stateMain':source='absState'
    arc=LocalArc(code,form,88)
    with np.load(BASE/'state'/f'{source}_{code}_{form}_{rep}.npz')as a:
        d={k:a[k][:count]for k in ['h','mass','frac','ln']}
    sky=arc.c.project(predict(d['h'],arc.t))
    X=arc.vector(sky,d['frac'])
    return arc.met,X,d,arc.plx
def details(labels,wvec,d):
    L=logsumexp(wvec);w=np.exp(wvec-L)
    assert np.isfinite(L)
    h=dict(**labels,n=len(wvec),nuse=np.isfinite(wvec).sum(),logmean=L-np.log(len(w)),ess=1./(w@w),peak=max(w),
           half=abs(logsumexp(wvec[:len(w)//2])-logsumexp(wvec[len(w)//2:])))
    good=w>1.e-15
    for k,x in d.items():qstats(h,k,x[good],w[good]/sum(w[good]))
    return h
def check(tag,source,code,form,count,rep,grids,modes):
    seed=zlib.crc32(f'pixel_integrals_{tag}_{source}_{code}_{form}_{rep}'.encode())
    met,X,d,plx=load_state(source,code,form,count,rep)
    I=VisitIntegral(met)
    B,Z,v=conditional(met,X,seed)
    chk=max(abs(met.solve(X)-d['ln']));assert chk<1.e-5
    labels=dict(tag=tag,source=source,code=code,form=form,rep=rep,seed=seed,stored=chk)
    derived=dict(m=d['mass'],P=d['h'][:,0],F=d['frac'],j=v)
    out=[];keep={};checks=[]
    for mode in modes.split(','):
        for q in map(int,grids.split(',')):
            u,e=I.solve2(B,X,v,q,mode)
            z=details(dict(**labels,mode=mode,q=q,check=e),u,derived)
            out.append(z);keep[mode,q]=u
            print(code,mode,q,*[round(z[k],6)for k in ('logmean','peak','ess','m50','half')],flush=True)
        fine=keep[mode,q]
        for (a,level),u in keep.items():
            if a!=mode or q==level:continue
            g=np.isfinite(fine)
            y=abs(u[g]-fine[g])
            checks.append(dict(**labels,mode=a,q=level,fine=q,delta=meanlog(u)-meanlog(fine),
                    maximum=max(y),p95=np.quantile(y,.95),p50=np.median(y)))
    path=WIN/tag;path.mkdir(exist_ok=True)
    save(path/f'validate_{code}_{rep}.csv',out)
    if checks:save(path/f'rules_{code}_{rep}.csv',checks)
if __name__=='__main__':
    tag,codes,form,count,grid,modes=sys.argv[1:7]
    a=codes.split(',');rep,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    check(tag,'hold'if a[i]in ('bc','vc')else 'stateMain',a[i],form,int(count),rep,grid,modes)

