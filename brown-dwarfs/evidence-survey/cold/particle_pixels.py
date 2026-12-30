"""Audit linearization on samples from the orbit and nuisance posterior.

Return to each original strip. Re-evaluate the PSF, the independent sky
solutions and the profiled intensity after drawing an orbit, visit
jitter, global shape and 5-parameter astrometry with colour. Use the
same weights and normalization in each comparison. This is a check of
the conditional intensity score, not an independent detection.
"""
from state_pair import *
from scipy.special import gammaln
def batch_profile(x,w,b):
    c=gammaln(b)-gammaln(b-.5)-.5*np.log(T*b)
    return np.exp(c-b*np.log1p(x*x/(2.*b*w*w)))/w

class Exact:
    def __init__(self,c):
        self.c=c;self.a=a=c.a;self.b=c.b
        self.y=np.sum(a.data*a.data,axis=1)
        self.s=a.shape.shape[1]
        self.glow=a.flux/a.sigma**2
        self.gw=1./a.sigma**2
        self.B=c.s
        self.scale=c.W
        self.i=a.q.i
        y=c.p.copy()
        self.u=c.u
    def direct(self,t,per_visit=False):
        c=self.c;a=self.a
        ind=self.i;n=c.n
        p=np.tile(c.p,(len(t),1));p[:,c.par]+=t[:,:self.b]
        base=p[:,:a.n0]@a.S.T
        d=c.r[None]+t[:,self.b+n+ind]
        b=base+t[:,self.b+ind]
        f,w,beta=p[:,a.n0:a.n0+3].T
        w0=w[:,None]+p[:,a.n0+3:a.n0+2+self.s]@a.shape[:,1:].T
        w1=w0+p[:,-1,None]if 'colorpair'in a.model else w0
        q=a.q
        x=a.grid[None,:,:]-((b-q.ref)/q.width)[:,:,None]
        z=x-(d/q.width)[:,:,None]
        assert np.min(beta)>.51 and min(w0.min(),w1.min())>.20
        h=batch_profile(x,w0[:,:,None],beta[:,None,None])
        g=batch_profile(z,w1[:,:,None],beta[:,None,None])
        if 'skew'in a.model:
            delta=p[:,a.tags.index('skew'),None,None]
            h*=1.+delta*np.tanh(.5*x);g*=1.+delta*np.tanh(.5*z)
        A=h+f[:,None,None]*g
        M=np.einsum('bij,ijk->bik',A,a.H)
        y=np.einsum('bij,ij->bi',M,a.data[:,:-1])+self.glow
        v=np.einsum('bij,bij->bi',M,M)+self.gw
        if per_visit:return .5*np.add.reduceat((self.y-y*y/v)*self.scale,q.first,axis=1)
        res=.5*((self.y-y*y/v)@self.scale)
        return res+.5*np.sum(((t[:,:self.b]+c.d)*c.h)**2,axis=1)
    def solve(self,B,X,check=False):
        t=np.c_[B,X]
        x=np.concatenate([self.direct(t[i:i+32])for i in range(0,len(t),32)])
        err=0.
        if check:
            err=max(abs(x[i]-self.c.exact(a)[0])for i,a in enumerate(t[:5]))
            assert err<2.e-7,err
        approx=self.c.initial+t@self.c.f+.5*np.sum(t*(t@self.c.K),axis=1)
        return approx-x,err
def conditional(met,S,seed,draw=True):
    c=met.C;n=len(S)
    r=np.random.default_rng(seed)
    ll=met.terms(S);w=np.exp(ll-logsumexp(ll,axis=1)[:,None])
    j=np.sum(np.cumsum(w,axis=1)<r.random((n,1)),axis=1)
    v=met.j[j]
    u=(S@met.K+met.g)@met.V
    inv=1./(1.+met.e*v[:,None]**2)
    y=-v[:,None]*u*inv
    if draw:y+=np.sqrt(inv)*r.standard_normal(u.shape)
    X=S+(v[:,None]*y)@met.V.T
    B=c.mu-X@c.M.T
    if draw:B+=r.standard_normal(B.shape)@np.linalg.cholesky(c.inv).T
    return B,X,v
def validate_corrections(met,S,t,seed,labels,rows):
    c=met.C
    a=Exact(c)
    base,err=a.solve(np.zeros((1,c.b)),np.zeros((1,2*c.n)),True)
    assert max(abs(base))<1.e-6
    for kind in ('orbit','optimal','sample'):
        if kind=='orbit':X=S;B=c.mu-X@c.M.T;v=np.zeros(len(S))
        else:B,X,v=conditional(met,S,seed,kind=='sample')
        z,e=a.solve(B,X,True)
        assert np.isfinite(z).all()
        w=np.exp(z-logsumexp(z))
        info=dict(**labels,method=kind,n=len(z),verify=max(err,e),mean=np.mean(z),sd=np.std(z),maxabs=max(abs(z)),
             ln=meanlog(z),ess=1./(w@w),peak=max(w),half=abs(logsumexp(z[:len(z)//2])-logsumexp(z[len(z)//2:])))
        unit=np.full(len(z),1./len(z))
        qstats(info,'correction',z,unit);qstats(info,'j',v,unit)
        for k,x in t.items():
            qstats(info,k,x,unit);qstats(info,k+'Weighted',x,w)
        rows.append(info)
        print(labels['code'],labels['site'],kind,*[round(info[k],5)for k in ('ln','sd','correction50','ess','peak','half')],flush=True)
def state(tag,source,code,form,rep,count):
    arc=LocalArc(code,form,88)
    with np.load(BASE/'state'/f'{source}_{code}_{form}_{rep}.npz')as a:
        p=a['h'][:count];m=a['mass'][:count];F=a['frac'][:count];l=a['ln'][:count]
    t=arc.c
    sky=t.project(predict(p,t.t));s=arc.vector(sky,F)
    assert max(abs(l-arc.met.solve(s)))<1.e-6
    X=predict(p,np.zeros(1))[:,0]
    data=dict(M=m,F=F,period=p[:,0],sep=norm(X))
    rows=[]
    seed=zlib.crc32(f'intensity_{source}_{code}_{form}_{rep}'.encode())
    lab=dict(tag=tag,source=source,code=code,form=form,rep=rep,seed=seed,site='0')
    validate_corrections(arc.met,s,data,seed,lab,rows)
    dest=WIN/tag;dest.mkdir(exist_ok=True)
    save(dest/f'test_{source}_{code}_{form}_{rep}.csv',rows)
def bc(tag,code,form,rep,count):
    met=make(code,form,88);c=met.C
    seed=zlib.crc32(f'windowsBC_{rep}_{code}_{form}'.encode())
    H,M,W=base_arrays('hold',rep,seed)
    p=17
    u=qmc.Sobol(12,seed=seed).random_base2(p);r=np.random.default_rng(seed)
    i=sample(W,u[:,0]);F=.5+.045*ndtri(u[:,1])
    t,Z,C=prepare('hold')
    times=np.r_[c.t,t];n=c.n
    A=defaultdict(list)
    for j in range(0,len(i),2048):
        s=slice(j,j+2048)
        sky=predict(H[i[s]],times)
        x=c.project(sky[:,:n])-c.R
        o=Z[None]-sky[:,n:]
        for site in ('0','B','C'):
            if site=='0':
                A[site].append(met.solve(distance(x,None,'B',F[s])))
            else:
                tr,h=draw(H[i[s]],M[i[s]],F[s],u[s],site,'high')
                d=predict(tr,times)
                dx=d[:,n:]*(1. if site=='C'else -1.)
                val=met.solve(distance(x,c.project(d[:,:n]),site,F[s]))+adjustment(o,np.linalg.inv(C),dx)
                A[site].append(np.where(h['guard']>=5.,val,-np.inf))
    rows=[]
    for site,z in A.items():
        L=np.concatenate(z);w=np.exp(L-logsumexp(L))
        s=sample(w,(np.arange(count)+r.uniform())/count);r.shuffle(s)
        h=H[i[s]];m=M[i[s]];f=F[s]
        x=c.project(predict(h,c.t))-c.R
        data=dict(M=m,F=f,period=h[:,0])
        if site=='0':S=distance(x,None,'B',f)
        else:
            par,b=draw(h,m,f,u[s],site,'high')
            S=distance(x,c.project(predict(par,c.t)),site,f)
            data.update(amp=b['alpha'],short=b['period'])
        lab=dict(tag=tag,source='hold',code=code,form=form,rep=rep,seed=seed,site=site)
        validate_corrections(met,S,data,seed,lab,rows)
    dest=WIN/tag;dest.mkdir(exist_ok=True)
    save(dest/f'test_hold_{code}_{form}_{rep}.csv',rows,list(dict.fromkeys(k for r in rows for k in r)))
if __name__=='__main__':
    tag,source,codes,form,count=sys.argv[1:6]
    a=codes.split(',');r,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    if source=='hold':bc(tag,a[j],form,r,int(count))
    else:state(tag,source,a[j],form,r,int(count))

