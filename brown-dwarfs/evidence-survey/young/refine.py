"""Paired robustness analyses for five additional hosts.
Learn the error-scale proposal from the earlier complete baseline runs. Every
draw uses the normalized mixture density on the original cube. The continuum
noise and conditional nets are independent of the training integrations.
Use common random numbers for pairwise changes, including sign tests.
"""
from scan import *
from scipy.special import logit,expit
from functools import lru_cache
def plan():
    a=[(k,'base') for k in range(5)]
    a+=[(k,c) for c in ['flat','tight','noRV','noAL'] for k in range(5)]
    a+=[(1,'noC'),(4,'noC'),(0,'noCross')]
    m=Short(keys[0])
    a+=[(0,'skiprv%d'%j) for j in np.unique(m.d['rv_days'][m.dv])]
    a+=[(0,'skipim%d'%j) for j in range(8,12)]
    return a
@lru_cache(None)
def learn(i):
    r=[]
    for j in range(5):
        for rep in range(3):
            file=O/('adapt_base_%03d.npz'%(i+5*j+rep*25))
            with np.load(file) as p:r.append(p['a'][::4])
    return np.vstack(r)
def nuisance(i,m,rng,r,prior=False):
    n=m.nnoise
    U=qmc.Sobol(n+1,scramble=True,seed=rng).random_base2(r)
    z=U[:,:n].copy()
    if prior:return np.exp(m.lo+m.span*z),np.zeros(len(z))
    used=np.array([len(m.jB),len(m.jC),len(m.ag),len(m.ra)+sum(m.dv),len(m.ag)][:n])>0
    # Integrate absent nuisance parameters against their proper priors.
    if m.case=='tight':used[0]=False
    x=learn(i)
    s=(np.log(x)-m.lo)/m.span
    y=logit(np.clip(s[:,used],.0001,.9999))
    mean=np.mean(y,0)
    C=np.atleast_2d(np.cov(y.T))
    C=.9*C+.1*np.diag(np.diag(C))
    count=used.sum()
    ld=np.full(len(U),np.log(.20))
    comps=[]
    step=.2
    minscale=np.array([.25,.30,.20,.06,.16][:n])[used]**2
    for p,k in [(.58,1.05),(.22,3.)]:
        L=np.linalg.cholesky(k*(C+np.diag(minscale)))
        comps.append((p,L))
        sel=(U[:,n]>=step)&(U[:,n]<step+p)
        z[np.ix_(sel,used)]=expit(mean+ndtri(z[np.ix_(sel,used)])@L.T)
        step+=p
    assert np.all((z>0.)&(z<1.))
    z0=z[:,used]
    for p,L in comps:
        u=solve_triangular(L,(logit(z0)-mean).T,lower=True)
        d=np.log(p)-np.log(np.diag(L)).sum()-.5*np.sum(u*u,axis=0)-count*.5*np.log(TAU)
        ld=np.logaddexp(ld,d-np.log(z0*(1.-z0)).sum(1))
    return np.exp(m.lo+m.span*z),ld
def condition(m,a,H,U,vary_plx=False):
    """Rebuild the projected Gaussian proposal for each noise vector.
    When both absolute instruments are removed, draw parallax directly
    from its full uniform law. It cannot be localized by a catalogue prior.
    """
    C=m.covariance(a)
    P,ld=proj(C,m.H)
    assert np.isfinite(ld)
    dim=4 if vary_plx else 5
    J=P@m.T[:,:dim]
    G=J.T@J+np.eye(dim)*1.e-10
    L=np.linalg.cholesky(np.linalg.inv(G))
    right=((J.T@P).T)@(L@L.T)
    def draw(h,u):
        x,log=m.sample(u,h)
        if vary_plx:
            x[:,8]=2.+23.*u[:,-1];log+=np.log(23.)
        rough=m.evaluate(x,h,1)[0]
        center=m.guess[:dim]-(rough-m.y)@right
        g=ndtri(u[:,-5:][:,:dim])
        scale=np.where(u[:,-6]>.12,1.08,2.70)
        step=g*scale[:,None]
        norm=np.sum(step*step,axis=1)
        density=np.logaddexp(-.5*norm/1.08**2+np.log(.88)-dim*np.log(1.08),
                              -.5*norm/2.7**2+np.log(.12)-dim*np.log(2.7))
        log+=np.log(np.diag(L)).sum()+dim*.5*np.log(TAU)-density
        x[:,m.coord[:dim]]=center+step@L.T
        z,v,w=m.evaluate(x,h)
        valid=w>-1.e50
        e=(z[valid]-m.y)@P.T
        w[valid]+=log[valid]-ld-.5*(e*e).sum(1)
        return x,v,w
    return [draw(h,u) for h,u in zip(H,U)]
def ordered(u,m,h):
    # Share outer orbit, sky proposal and B perturbation when it exists.
    start=4+m.zaxis
    left=u[:,:start]
    if h=='AB':p=u[:,start:start+14]
    elif h=='AA':p=np.column_stack([u[:,start:start+7],u[:,start+14:start+21]])
    elif h=='A':p=u[:,start:start+7]
    elif h=='B':p=u[:,start+7:start+14]
    else:p=u[:,start:start]
    return np.column_stack([left,p,u[:,-6:]])
def validate():
    rng=np.random.default_rng(706753)
    table=[]
    for i,case in plan():
        m=Short(keys[i],case);m.cauchy=True
        assert np.linalg.matrix_rank(m.H)==m.H.shape[1]
        H=hosts
        A=np.exp(m.lo+rng.uniform(.35,.80,m.nnoise)*m.span)
        u=rng.random((300,31+m.zaxis))
        U=[ordered(u,m,h) for h in H]
        a=condition(m,A,H,U,case=='noAL')
        for h,t,x in zip(hosts,U,a):
            if case=='noAL':
                assert np.all((x[0][:,8]>=2.)&(x[0][:,8]<=25.))
                err=np.nan
            else:
                b=m.draw(A,t,h)
                np.testing.assert_allclose(x[0],b[0],atol=1.e-9)
                err=max(abs(x[2]-b[2]))
                np.testing.assert_allclose(x[2],b[2],rtol=1.e-9,atol=1.e-7)
            assert np.isfinite(x[2]).all()
            table.append(dict(i=i,case=case,h=h,rank=m.H.shape[1],n=len(m.y),error=err,valid=int(sum(x[2]>-1.e50))))
    write('paired_check',table)
    print(len(table),'integrands verified',flush=True)
class Batch:
    def __init__(self,h):
        self.h=h;self.blocks=[];self.peak=-np.inf
    def push(self,l,x,v,w):
        self.peak=max(self.peak,w.max())
        ok=w>self.peak-32.
        if ok.any():self.blocks.append((x[ok],v[ok],w[ok],np.full(sum(ok),l,int)))
    def collect(self,a,card,rng):
        X,V,w,ix=[np.concatenate(z) for z in zip(*self.blocks)]
        sub=w>self.peak-32.
        X,V,w,ix=[t[sub] for t in [X,V,w,ix]]
        ln=logsumexp(w)
        p=np.exp(w-ln)
        q=np.bincount(ix,weights=p,minlength=len(a))
        out=dict(lnZ=ln-np.log(card),eff=1./(p@p),noise=1./(q@q),maxweight=p.max(),peak_noise=q.max())
        # Equal-weight subsample for the summary percentiles only.
        choose=np.searchsorted(np.cumsum(p)/p.sum(),(np.arange(8192)+rng.random())/8192.)
        return out,q,X[choose],V[choose],a[ix[choose]]
def estimate(task,rep,r=10,b=8,prior=0,sets=None):
    i,case=plan()[task];tic=time.time()
    if sets is None:sets=[0,1,2,3,4] if case=='base' else ([0,2] if case.startswith('skip') else [0,1,2,3])
    kinds=[hosts[j] for j in sets]
    m=Short(keys[i],case)
    m.cauchy=(prior==0)
    seed=3602501+200*task+int(rep)+100000*prior
    rng=np.random.default_rng(seed)
    a,ld=nuisance(i,m,rng,r,prior)
    accum=[Batch(h) for h in kinds]
    n=len(a);best=np.full(len(kinds),-np.inf)
    # Limit memory by combining independent strata with exact log totals.
    pieces=[];groups=8
    for l,nuis in enumerate(a):
        u=qmc.Sobol(31+m.zaxis,scramble=True,seed=rng).random_base2(b)
        samples=condition(m,nuis,kinds,[ordered(u,m,h) for h in kinds],case=='noAL')
        for g,(x,v,w) in zip(accum,samples):g.push(l,x,v,w-ld[l])
        if (l+1)%(n//groups)==0:
            pieces.append([g.collect(a,n*2**b//groups,rng) for g in accum])
            accum=[Batch(h) for h in kinds]
    results=[]
    for n0,(j,h) in enumerate(zip(sets,kinds)):
        item=[t[n0] for t in pieces]
        z=np.array([t[0]['lnZ'] for t in item])
        ln=logsumexp(z)
        w=np.exp(z-ln)
        q=sum(p[1]*wi for wi,p in zip(w,item))
        X,V,S=[np.vstack([v[l] for v in item]) for l in [2,3,4]]
        prob=np.repeat(w/8192.,8192)
        vals=stats(m,h,X,V,S,prob)
        ess=1./sum(wi*wi/p[0]['eff'] for wi,p in zip(w,item))
        row=dict(index=i,target=m.k,case=case,task=task,rep=rep,j=j,prior=prior,N=n*2**b,seed=seed,
          lnZ=ln-np.log(groups),ess=ess,noise_eff=1./(q@q),peak_stratum=w.max(),peak_noise=q.max(),
          maxweight=max(wi*p[0]['maxweight'] for wi,p in zip(w,item)),sec=time.time()-tic,**vals)
        results.append(row)
    for v in results:v['delta']=v['lnZ']-results[0]['lnZ']
    write('refine_%02d_%d_%d'%(task,rep,prior),results)
    print(task,rep,r,b,[(t['j'],round(t['delta'],4),round(t['ess']),round(t['noise_eff'])) for t in results],time.time()-tic,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':validate()
    else:
        j=int(sys.argv[1]);count=int(sys.argv[2])
        i,k=plan()[j]
        for rep in range(count):
            r,b=(12,9) if (k=='base' and i==0) else ((11,8) if i==0 or k=='base' else (10,8))
            estimate(j,rep,r,b)

