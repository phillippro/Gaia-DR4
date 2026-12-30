"""Posterior velocity draws for resolved CD−35 2722 B. Use the previous
combined-followup priors, to isolate the effect of new astrometry.
"""
from evidence import *
AU=149597870700.;MJ=1047.35;YR=365.25
MODELS=['null','C','E','CC','EC']
T,V,S=np.loadtxt(D/'published.dat').T
F=D.parent/'outputs'/'cd_joint'
def writep(path,**arrays):
    tmp=path.with_suffix('.tmp')
    with open(tmp,'wb') as f:np.savez_compressed(f,**arrays)
    tmp.replace(path)
def rvdesign(t,p,kind):
    z=[]
    if kind!='null':z+=[250.*orbit(t,p[:,0],p[:,2],p[:,3])]
    if len(kind)==2:z+=[120.*orbit(t,p[:,1],p[:,1]*0.,p[:,1]*0.)]
    return np.concatenate(z,axis=-1) if z else np.zeros((len(p),len(t),0))
def path(model,rep):return F/f'{model}_{rep}.npz'
def run(i,power=20,n=131072):
    kind=MODELS[i%5];rep=i//5;F.mkdir(exist_ok=True,parents=True)
    if kind=='null':power=15
    rng=np.random.default_rng(760140+i)
    u=qmc.Sobol(5,scramble=True,seed=230118+i).random_base2(power)
    a,lj=proposal(u[:,0],[150.,164.,180.,200.],[.1,.8,.1])
    b=60.*2**u[:,1];j=200.*u[:,4]**2
    if kind=='null':a[:]=0.;lj[:]=0.
    if len(kind)!=2:b[:]=0.
    ecc=u[:,2]*.6 if kind[0]=='E' else a*0.
    phase=u[:,3] if kind[0]=='E' else a*0.
    p=np.c_[a,b,ecc,phase,j]
    W=np.empty(len(p));lw=lj+np.log(2.*u[:,4])
    for st in range(0,len(p),4096):
        sl=slice(st,st+4096)
        Z=rvdesign(T-T[0],p[sl],kind)
        W[sl]=like(V,S,j[sl],Z)+lw[sl]
    logz=logsumexp(W);w=np.exp(W-logz)
    hit=rng.choice(len(p),p=w,size=n)
    x=p[hit]
    g=np.zeros((n,4))
    for st in range(0,n,4096):
        sl=slice(st,st+4096)
        X=rvdesign(T-T[0],x[sl],kind)
        _,C,c,_,_,_=like(V,S,x[sl,4],X,True)
        if C.shape[1]:
            v=np.linalg.solve(C.transpose(0,2,1),(c+rng.normal(size=c.shape))[...,None])[...,0]
            g[sl,:c.shape[1]]=v*np.array([250.,250.,120.,120.])[:c.shape[1]]
    writep(path(kind,rep),x=x,g=g)
    summary=dict(kind=kind,rep=rep,seed=230118+i,n=len(p),draws=n,lnz=logz-np.log(len(p)),ess=1./(w@w),largest=w.max(),
                 p50=np.median(x[:,0]),K50=np.median(np.linalg.norm(g[:,:2],axis=1)),e50=np.median(x[:,2]),j50=np.median(x[:,4]))
    save('rv_draws_%02d.csv'%i,[summary]);print(summary,flush=True)
def motion(t,x,g,co,om,kind,vel=False):
    """Return projected displacement in AU or line-of-sight velocity in m/s.
    The orientation is shared for both orbits of CC and EC, as before.
    """
    n=len(x);p,q,e,phase,j=x.T
    r=np.zeros((n,len(t))) if vel else np.zeros((n,len(t),2))
    if kind=='null':return r
    cO,sO=np.cos(om)[:,None],np.sin(om)[:,None]
    for a in range(len(kind)):
        P,ec,m=(p,e,phase) if a==0 else (q,q*0.,q*0.)
        if vel:
            r+=np.einsum('ijk,ik->ij',orbit(t,P,ec,m),g[:,a*2:a*2+2]);continue
        u=TAU*(t[None,:]/P[:,None]+m[:,None])
        E=u+.85*ec[:,None]*np.sign(np.sin(u))
        for _ in range(10):
            z=(E-ec[:,None]*np.sin(E)-u)/(1.-ec[:,None]*np.cos(E))
            E-=z
            if abs(z).max()<1.e-11:break
        fac=(P*86400./(TAU*AU)*np.sqrt((1.-ec*ec)/np.maximum(1.e-15,1.-co*co)))[:,None]
        X=(np.cos(E)-ec[:,None])*fac;Y=np.sin(E)*np.sqrt(1.-ec**2)[:,None]*fac
        w=g[:,a*2,None];v=g[:,a*2+1,None]
        A=w*X+v*Y;B=(-v*X+w*Y)*co[:,None]
        r[:,:,0]+=sO*A+cO*B;r[:,:,1]+=cO*A-sO*B
    return r
if __name__=='__main__':run(*[int(x) for x in sys.argv[1:]])

