"""Combine astrometric windows with HST+Keck in signed B/C trials.

The primary basis uses independent isotropic jitter for the two light
sources. Also try a shared across-scene pointing error, very different
variance, no A information and a relative-only likelihood. The latter
removes the motion of the common centre at every transit, showing the
cost of dropping the absolute astrometry.
"""
from pair_metric import *
from ao_short import inner,adjustment,normalize
from numpy.polynomial.legendre import leggauss
from itertools import product

class Spectrum:
    def __init__(self,c,form,nj=40):
        n=c.n
        K=c.H;g=c.F
        if 'rel'in form:
            # Eliminate free common translations. Four extremely small
            # directions are changes of the fitted (x,y,mu_x,mu_y).
            # They are numerically redundant at a single time per visit.
            Y=np.linalg.pinv(K[:n,:n],rcond=2.e-7)
            g=g[n:]-K[n:,:n]@Y@g[:n]
            K=K[n:,n:]-K[n:,:n]@Y@K[:n,n:]
            K=.5*(K+K.T)
            K=block_diag(np.zeros((n,n)),K)
            g=np.r_[np.zeros(n),g]
        self.K=K;self.g=g
        self.C=c
        L=np.array([[1.,0.],[-1.,1.]])
        if 'common'in form:L=np.array([[1.],[0.]])
        if 'diff'in form:L=np.array([[-.5],[1.]])
        if 'mix'in form:L=np.array([[1.,0.,1.],[-1.,1.,0.]])/np.sqrt(2.)
        self.L=L=np.kron(L,np.eye(n))
        e,U=np.linalg.eigh(L.T@K@L)
        self.e=e
        self.V=L@U
        s,w=leggauss(nj)
        low=.05;high=8. if 'curv'in form else 25.
        self.j=low*(high/low)**((s+1.)*.5)
        self.w=np.log(.5*w)
        if 'none'in form:self.j=np.array([0.]);self.w=np.zeros(1)
        p=1.+np.outer(e,self.j**2)
        assert np.min(p)>.20,np.min(p)
        self.inv=self.j**2/p
        self.norm=self.w-.5*np.sum(np.log(p),axis=0)
    def factors(self,x):
        x=np.atleast_2d(x)
        h=x@self.K
        A=(h+self.g)@self.V
        left=-np.sum((self.g+.5*h)*x,axis=1)
        return A,left
    def terms(self,x):
        A,left=self.factors(x)
        return self.norm+.5*(A*A)@self.inv+left[:,None]
    def solve(self,x):
        return logsumexp(self.terms(x),axis=1)
    def test(self,x):
        T=self.terms(x)
        e=0.
        for j in range(0,len(self.j),max(1,len(self.j)//6)):
            L=self.L*self.j[j]
            A=np.eye(L.shape[1])+L.T@self.K@L
            G=np.linalg.cholesky(A)
            t=-np.linalg.solve(A,L.T@(self.K@x.T+self.g[:,None]))
            w=x.T+L@t
            r=-.5*np.sum(t*t,axis=0)-np.sum((self.g[:,None]+.5*self.K@w)*w,axis=0)-np.log(np.diag(G)).sum()+self.w[j]
            e=max(e,max(abs(T[:,j]-r)))
        assert e<2.e-6,e
        return e
def make(model,form,nj=40):
    a,p=load_pixels(model)
    noise=(1. if 'formal'in form else (1.65 if 'large'in form else 1.2))
    prior='flat'if 'noprior'in form else 'A'
    c=Local(a,p,noise,prior).curvature('curv'not in form)
    return Spectrum(c,form,nj)
def base_arrays(source,rep,seed):
    # One independent importance ensemble per replicate. Keep every
    # weight until the final systematic resampling.
    tag='BCmain'if source=='hold'else 'BCtest'
    file=BASE/f'{tag}_{source}_log_{rep%(8 if tag=="BCmain"else 4)}.npz'
    with np.load(file)as f:
        h=f['pars'];m=f['mass'];q=f['q']
    assert (m>=50.).all() and (m<=300.).all()
    v=np.exp(q-logsumexp(q))
    return h,m,v
def sample(v,z):
    return np.searchsorted(np.cumsum(v)/np.cumsum(v)[-1],z)
def distance(par,shift,site,F):
    u=0. if shift is None else shift
    return np.column_stack([-F[:,None]*par+(u if site=='B'else 0.),par+(-u if site=='B'else u)])
def records(g):
    return {k:np.concatenate(v)for k,v in g.items()}
def support(w,ix):
    t=np.bincount(ix,weights=w)
    return dict(ess=1./(w@w),peak=max(w),outer_ess=1./(t@t),outer_peak=max(t))
def meanlog(v):return logsumexp(v)-np.log(len(v))
def draw(h,m,F,z,site,law,frac=None):
    low,high=(10.,300.)if law=='slow'else (.5,300.)
    P=low*(high/low)**z[:,6]
    host=m*(F if site=='C'else 1.-F)
    if frac is None:
        q=.001*100.**z[:,5]
        f=(13.**z[:,5]/host if law=='high'else q/(1.+q))
    else:f=frac
    # The wide mass-fraction prior has tails where a proposed body
    # could outweigh its entire subsystem. Zero that draw on both
    # sides of the matched comparison. Never renormalize its mass
    # into the allowed region. The finite dummy orbit cannot enter
    # either integral. The original cuts are unchanged elsewhere.
    ok=(f>0.)&(f<.99)
    par,mp,guard,alpha=inner(h,m,F,P,np.where(ok,f,.1),site,z[:,7:12])
    return par,dict(mass=host*f,alpha=alpha,period=P,guard=np.where(ok,guard,0.))
def trial(tag,src,model,form,power,rep,labels,nj=40):
    met=make(model,form,nj)
    c=met.C
    assert 'hold'in src
    t,Z,V=prepare(src)
    C=np.linalg.inv(V)
    times=np.r_[c.t,t];n=c.n;N=1<<power
    seed=zlib.crc32(f'pixel_signed_{tag}_{src}_{rep}_{power}'.encode())
    u=qmc.Sobol(12,seed=seed).random_base2(power)
    H,M,W=base_arrays(src,rep,seed)
    ix=sample(W,u[:,0]);h=H[ix];mass=M[ix]
    F=.50+(.09 if 'wideM'in form else .045)*ndtri(u[:,1])
    assert min(F)>.03 and max(F)<.97
    options=[('base','-')]+list(product(labels.split(','),('B','C')))
    store={k:defaultdict(list)for k in options}
    noise=[];err=0.;chk=0.
    fine=Spectrum(c,form,100)
    for a in range(0,N,2048):
        s=slice(a,a+2048)
        sky=predict(h[s],times)
        par=c.project(sky[:,:n])-c.reference()
        obs=Z[None]-sky[:,n:]
        base=distance(par,None,'B',F[s])
        t0=met.terms(base)
        noise.append(logsumexp(t0,axis=0))
        b0=logsumexp(t0,axis=1)
        if not a:
            err=max(err,met.test(base[:7]))
            chk=max(chk,max(abs(fine.solve(base[:128])-b0[:128])))
        for law,label in options:
            g=store[law,label]
            if law=='base':
                g['ln'].append(b0)
                continue
            ctx,data=draw(h[s],mass[s],F[s],u[s],label,law)
            if "sub"in form:
                data["guard"]=np.where(2.*data["mass"]>=mass[s]*(F[s] if label=="C" else 1.-F[s]),0.,data["guard"])
            y=predict(ctx,times)
            r=c.project(y[:,:n])
            ds=distance(par,r,label,F[s])
            dx=y[:,n:]*(1. if label=='C'else -1.)
            adj=adjustment(obs,C,dx)
            for k,val in data.items():g[k].append(val)
            ln=met.solve(ds)
            g['ln'].append(ln+adj)
            g['image'].append(adj)
            g['sky'].append(ln)
            if not a:
                err=max(err,met.test(ds[:7]))
                chk=max(chk,max(abs(fine.solve(ds[:128])-ln[:128])))
                norm=lambda y:np.sum(y*(C@y),axis=(1,2))
                err=max(err,max(abs(.5*(norm(obs)-norm(obs-dx))-adj)))
                # Mirroring a B signal on C preserves C-B and imaging.
                mir=distance(par,-r,'C'if label=='B'else 'B',F[s])
                assert np.allclose(ds[:,n:],mir[:,n:])
                if 'rel'in form:assert np.max(abs(met.solve(mir[:10])-ln[:10]))<1.e-6
    assert err<2.e-6
    wn=logsumexp(noise,axis=0);wn=np.exp(wn-logsumexp(wn))
    b0=records(store['base','-'])['ln']
    out=[];bands=[]
    for law,site in options:
        d=records(store[law,site])
        m=law!='base'
        ok=d['guard']>=5. if m else np.ones(N,bool)
        L=np.where(ok,d['ln'],-np.inf)
        w=np.exp(L-logsumexp(L))
        s=dict(key='w02',tag=tag,source=src,model=model,form=form,rep=rep,seed=seed,n=N,law=law,site=site,
               nobs=n,noise=c.sig,verify=err,quad=chk,nj=len(met.j),prior_outer=1./(W@W),pass5=np.mean(ok),
               q_min=np.min(met.e),ln=meanlog(L),base=meanlog(b0),same=meanlog(np.where(ok,b0,-np.inf)),
               rejected=int(np.sum(d['guard']==0.))if m else 0,
               lift=meanlog(np.where(d['guard']>0.,d['ln'],-np.inf))if m else meanlog(b0),half=abs(logsumexp(L[:N//2])-logsumexp(L[N//2:])),**support(w,ix))
        qstats(s,'jbase',met.j,wn)
        s['jedge']=sum(wn[met.j>.85*max(met.j)])
        qstats(s,'periodBC',h[:,0],w);qstats(s,'massBC',mass,w)
        qstats(s,'F',F,w)
        if m:
            s['L8']=meanlog(np.where(d['guard']>=8.,d['ln'],-np.inf))
            s['image']=meanlog(np.where(ok,b0+d['image'],-np.inf))
            s['without']=meanlog(np.where(ok,d['sky'],-np.inf))
            for k in ('mass','period','alpha','guard'):qstats(s,k,d[k],w)
            for p1,p2 in ((.5,3.),(3.,10.),(10.,40.),(40.,100.),(100.,300.)):
                for m1,m2 in ((0.,1.),(1.,5.),(5.,13.01)):
                    b=(d['period']>=p1)&(d['period']<p2)&(d['mass']>=m1)&(d['mass']<m2)&ok
                    if not b.any():continue
                    x=L[b];y=b0[b]
                    w1=np.exp(x-logsumexp(x));w0=np.exp(y-logsumexp(y))
                    bands.append(dict(tag=tag,source=src,model=model,form=form,law=law,site=site,
                       rep=rep,lo=p1,hi=p2,mlo=m1,mhi=m2,n=sum(b),ln=meanlog(x),base=meanlog(y),
                       ess0=1./(w0@w0),ess1=1./(w1@w1),peak=max(w1)))
        else:
            # At 2017.5. No Gaia environment condition.
            pos=predict(H,np.zeros(1))[:,0];vel=predict(H,np.zeros(1),True)[:,0]
            w0=np.bincount(ix,weights=w,minlength=len(H))
            for k,a in {'E':pos[:,0],'N':pos[:,1],'pmE':vel[:,0],'pmN':vel[:,1],'sep':np.linalg.norm(pos,axis=1),
                     'pa':angular(pos),'area':pos[:,1]*vel[:,0]-pos[:,0]*vel[:,1],'ecc':H[:,1]}.items():
                qstats(s,k,a[w0>0.],w0[w0>0.])
        out.append(s)
        print(model,form,law,site,*[round(s[k],5)for k in ('ln','base','jbase50','ess','outer_ess','peak','quad')],flush=True)
    dest=WIN/tag;dest.mkdir(exist_ok=True)
    suffix='_'.join([src,model,form,str(rep)])+'.csv'
    save(dest/('score_'+suffix),out,list(dict.fromkeys(k for v in out for k in v)))
    save(dest/('bands_'+suffix),bands)
if __name__=='__main__':
    tag,source,models,forms,power,labels,nj=sys.argv[1:8]
    pairs=list(product(source.split(','),models.split(','),forms.split(',')))
    r,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(pairs))
    trial(tag,*pairs[i],int(power),r,labels,int(nj))

