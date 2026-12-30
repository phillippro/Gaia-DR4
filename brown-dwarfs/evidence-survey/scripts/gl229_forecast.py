"""Velocity predictions and robustness tests using seven *published* RV pairs only.
The two October dates are set by the public observation log. No spectra are read.
The common velocity derived by projection is relative to an unknown constant.
See also gl229_rv for the same calculation integrated over the wide companion orbit.
"""
from gl229_rv import *
from scipy.stats import qmc
teval=np.array([60584.38254057,60587.34674342])
sets={'all':[],**{'remove%d'%i:[i] for i in range(7)},'feb':[0,1],'mar':[3,4],'apr':[5,6]}
def drop(p,omit):
    if not omit:return p
    t,f,j,Q,s,c,y,V,null=p
    keep=np.ones(len(t));keep[omit]=0
    w=1./V;W=w*keep
    r=W[:,:,None]*np.eye(len(t))-W[:,:,None]*W[:,None,:]/W.sum(1)[:,None,None]
    S=np.einsum('nij,nj->ni',r,y)
    chi=(S*y).sum(1)
    C=c+.5*(null-chi+np.log(V[:,omit]).sum(1)+np.log(w.sum(1)/W.sum(1)))
    return t,f,j,r,S,C,y,V,chi
def fitline(p,sigma=20.):
    # Normal slope prior, in m/s/d. Marginalized offset and slope.
    t,f,j,Q,s,c,*_=p
    dt=t-np.mean(t)
    T=1./(np.einsum('i,kij,j->k',dt,Q,dt)+sigma**-2)
    mu=(s@dt)*T
    l=c+.5*(mu**2/T+np.log(T/sigma**2))
    w=probability(l)
    return dict(slope_mean=w@mu,slope_sigma=np.sqrt(w@(T+mu**2)-(w@mu)**2),ln_trend=logsumexp(l)-logsumexp(c))
def integrate(v,p,rng=None):
    t,f,j,Q,s,c,y,V,_=p
    def iterator():
        for a in range(0,len(v),384):
            z=likelihood(v[a:a+384,:7],p)
            l=logsumexp(z,axis=1)
            if rng is not None:
                jx=(np.cumsum(np.exp(z-l[:,None]),axis=1)<rng.uniform(size=(len(z),1))).sum(axis=1)
            else:jx=None
            yield l,jx
    a,b=zip(*iterator())
    L=np.concatenate(a)-logsumexp(c)
    if rng is None:return L
    ix=np.concatenate(b)
    w=1./V[ix]
    gamma=((y[ix]-v[:,:7])*w).sum(1)/w.sum(1)+rng.normal(size=len(ix))/np.sqrt(w.sum(1))
    u=gamma[:,None]+v[:,7:]
    return L,dict(first=u[:,0],second=u[:,1],difference=u[:,1]-u[:,0],
                  common=.5*(u[:,0]+u[:,1]),frac=f[ix],jitter=j[ix])
def stats(q,log,pars):
    w=probability(log)
    q.update(ln_average=logsumexp(log)-np.log(len(log)),ess=ess(w),largest=max(w))
    for name,v in pars.items():
        for tag,y in zip(['025','16','50','84','975'],quant(v,w)):q[name+tag]=y
    return q
def quick(idx,logn=15):
    key=list(modes)[idx]
    rng=np.random.default_rng(96201+idx)
    times=np.r_[readpair()[0],teval]
    # Same phase and projected-mass prior as circumbinary_*.csv, with
    # an explicit normalized log-P prior 65--1000 d. Include a log-m option.
    U=qmc.Sobol(3,scramble=True,seed=96201+idx).random_base2(logn)
    phase=2*np.pi*U[:,0]
    ans=[];fore=[]
    for l in ['uniform','log','P100','null']:
        period=65.*(1000./65.)**U[:,1] if l!='P100' else np.full(len(U),100.)
        mass=.071*100.**U[:,2] if l=='log' else U[:,2]*7.1
        if l=='null':mass[:]=0.
        amp=2.*np.pi*((71./MJ)*(period/YR)**2)**(1./3.)*AU/(86400.*period)*mass/71.
        v=amp[:,None]*np.sin(2.*np.pi/period[:,None]*(times-times[0])+phase[:,None])
        p=setup(**modes[key])
        log,z=integrate(v,p,rng)
        z.update(period=period,mass=mass)
        r=stats(dict(error=key,variant=l,N=len(U)),log,z)
        r['check_half']=logsumexp(log[:len(U)//2])-np.log(.5*len(U))-r['ln_average']
        fore.append(r)
        if l=='null':assert max(abs(log))<1.e-10
        if l in ['null','P100'] or (idx not in [0,1,4] and l=='log'):continue
        for label,o in sets.items():
            a=drop(p,o)
            z=integrate(v,a) if o else log
            r=stats(dict(error=key,variant=l,leave=label,**fitline(a)),z,dict(mass=mass,period=period))
            ans.append(r)
    write('october_local_%d'%idx,fore);write('gl_leave_%d'%idx,ans)
    print(fore[0])
def wide(idx,n=16384):
    # Posterior predictive *latent* common velocity, not an observed RV.
    rep,j=divmod(idx,5);m=Model(K);h=HOSTS[j]
    seed=152214+idx;rng=np.random.default_rng(seed)
    path,info=list(list_results(K,j,['added']))[rep]
    with np.load(path) as a:
        xw=probability(a['lw']);u=resamp(xw,n,rng);x=a['x'][u];meta=a['meta'][u]
    t=np.r_[readpair()[0],teval]
    v=np.vstack([predict(m,x[i:i+1024],h,t)[2][:,:,2] for i in range(0,n,1024)])
    v-=v[:,:7].mean(axis=1,keepdims=True)
    rows=[]
    for label in ['variable','reported','shared_300','independent323']:
        p=setup(**modes[label])
        l,out=integrate(v,p,rng)
        if 'B' in h:
            out.update(period=meta[:,8+3*h.index('B')],mass=meta[:,9+3*h.index('B')])
        q=stats(dict(error=label,model='M%d'%j,rep=rep,seed=seed,input=info['seed'],logz=info['logz']),l,out)
        rows.append(q)
    write('october_wide_%02d'%idx,rows)
    print(rows[0])
if __name__=='__main__':
    (quick if sys.argv[1]=='quick' else wide)(int(sys.argv[2]))

