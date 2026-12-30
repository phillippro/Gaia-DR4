"""Search the complete frequency grid for a physically sized circle.

For a projected circular orbit the maximum singular value is its
angular semimajor axis. Optimize over this ball with an explicit
upper bound for each excluded grid point and a duality-gap check.
Refit both the outer Keplerian and all global calibration parameters.
"""
from arc_search import *
def lengths(x):
    return (.5*np.hypot(x[...,0]+x[...,3],x[...,1]-x[...,2]),
            .5*np.hypot(x[...,0]-x[...,3],x[...,1]+x[...,2]))
def project(x,limit):
    r,s=lengths(x)
    drop=.5*np.maximum(0.,r+s-limit)
    a=np.minimum(np.maximum(r-drop,0.),limit)/np.maximum(r,1.e-20)
    b=np.minimum(np.maximum(s-drop,0.),limit)/np.maximum(s,1.e-20)
    # Orthogonal conformal and anti-conformal pieces of a 2x2 map.
    y=x[...,[3,2,1,0]]*np.array([1.,-1.,-1.,1.])
    return .5*((a+b)[...,None]*x+(a-b)[...,None]*y)
def verify_projection():
    rng=np.random.default_rng(7413)
    X=rng.normal(size=(6000,4));v=rng.random(len(X))*3.
    u,s,t=np.linalg.svd(X.reshape(-1,2,2))
    p=project(X,v)
    z=((u*np.minimum(v[:,None],s)[:,None,:])@t).reshape(-1,4)
    r,g=lengths(X)
    e=max(abs(p-z).max(),abs(s[:,0]-(r+g)).max(),abs(s.sum(1)-2.*np.maximum(r,g)).max())
    assert e<1.e-10,e
    return e
def capped(H,b,limit):
    fn=lambda x,y:np.sum(x*y,axis=1)
    prod=lambda y:np.einsum('ijk,ik->ij',H,y)
    eig=np.linalg.eigvalsh(H)
    assert min(eig[:,0])>0.
    gamma=1./eig[:,-1]
    c=np.sqrt(eig[:,-1]/eig[:,0])
    mu=(c-1.)/(c+1.)
    free=np.linalg.solve(H,b[:,:,None])[:,:,0]
    v=project(free,limit);x=v.copy()
    for it in range(500):
        y=project(x+gamma[:,None]*(b-prod(x)),limit)
        g=b-prod(y)
        p=fn(y,b+g)
        h,t=lengths(g)
        gap=2.*(limit*2.*np.maximum(h,t)-fn(y,g))
        if max(gap)<1.e-6:break
        x=y+mu[:,None]*(y-v);v=y
    assert min(gap)>-1.e-7 and max(gap)<1.e-6 and min(p)>-1.e-7
    assert np.max(sum(lengths(y))-limit)<1.e-6
    return p,y,np.maximum(0.,gap),it+1
def upper(b,p,lam,lim):
    r,s=lengths(b);h=np.maximum(1.e-20,lam)
    # Lower-bound the objective's quadratic penalty by its smallest
    # eigenvalue. In the singular basis of the score matrix the
    # surrogate decouples into two clipped singular values.
    def term(x):
        a=np.minimum(lim,x/h)
        return a*(2.*x-h*a)
    return np.minimum(p,term(r+s)+term(abs(r-s)))
def maximize(H,b,cap,hi):
    # hi is grid x replicas. Only calculate frequencies for which a
    # certified upper bound can improve on the best solution so far.
    n=hi.shape[1];k=np.arange(n);ix=np.argmax(hi,axis=0)
    v,x,err,it=capped(H[ix],b[ix,k],cap[ix])
    hi[ix,k]=v
    i,r=np.nonzero(hi>v[None]+1.e-6)
    step=len(i)
    for offset in range(0,len(i),4096):
        u=i[offset:offset+4096];g=r[offset:offset+4096]
        ns=hi[u,g]>v[g]+1.e-6
        if not ns.any():continue
        u=u[ns];g=g[ns]
        a,coef,e,nt=capped(H[u],b[u,g],cap[u])
        hi[u,g]=a
        np.maximum.at(err,g,e)
        for j in np.unique(g):
            l=np.flatnonzero(g==j);p=l[np.argmax(a[l])]
            if a[p]>v[j]:ix[j]=u[p];v[j]=a[p];x[j]=coef[p]
    assert np.max(hi-v[None])<1.1e-6
    return v,ix,x,max(err),step
def basis(y,k,grid):
    g,K,V,D=y.b[k]
    F=[];A=[]
    for i in range(0,len(grid),256):
        T0=harmonic(y.t,y.U,grid[i:i+256])
        Z=T0.transpose(0,2,1)
        F.append((Z@K)@T0);A.append(Z)
    H=np.concatenate(F);M=np.concatenate(A)
    return H,M
def constrained(y,k,grid,mass,limit,guard,group,rep,seed):
    d=y.a;g,K,V,D=y.b[k]
    P=1./grid
    size=(mass/J*(P/Y)**2)**(1./3.)
    cal=(d.mass/J*d.orbit[0]**2)**(1./3.)*(1.-d.orbit[1])
    ok=cal/size>=guard
    freq=grid[ok];cap=limit/mass*size[ok]*d.arc.plx
    H,M=basis(y,k,freq)
    lam=np.linalg.eigvalsh(H)[:,0]
    U=np.linalg.inv(np.linalg.cholesky(H))
    rng=np.random.default_rng(seed)
    z=np.unique(np.floor(y.t/group).astype(int),return_inverse=True)[1]
    flip=rng.choice([-1.,1.],size=(max(z)+1,rep))[z]
    h=g[:,None]*flip-V@y.inv@(y.beta.T@flip)
    a=np.column_stack([g,h])
    maxvals=[];periods=[]
    err=0.;n=0;peak=None
    for i in range(0,rep+1,32):
        B=(M.reshape(-1,y.n)@a[:,i:i+32]).reshape(len(M),4,-1)
        rhs=-B.transpose(0,2,1)
        power=np.sum((U@B)**2,axis=1)
        hi=upper(rhs,power,lam[:,None],cap[:,None])
        v,ix,x,e,count=maximize(H,rhs,cap,hi)
        err=max(err,e);n+=count
        maxvals.extend(v);periods.extend(1./freq[ix])
        if i==0:
            score,sol,gap,it=capped(H,rhs[:,0],cap)
            assert abs(v[0]-max(score))<1.2e-6
            err=max(err,max(gap))
            j=ix[0];r=np.linalg.svd(x[0].reshape(2,2),compute_uv=False)
            massref=r[0]*limit/cap[j]
            jj=np.argmax(power[:,0])
            peak=dict(P=1./freq[j],power=v[0],free=power[j,0],cap=cap[j],axis=r[0],minor=r[1],mass=massref,
                free_max=power[jj,0],free_P=1./freq[jj],free_capped=score[jj],iterations=it,
                **{'x'+str(i):u0 for i,u0 in enumerate(x[0])})
    b=np.array(maxvals[1:]);m=maxvals[0];q=np.quantile(b,[.5,.95,.99])
    return dict(host=mass,maxmass=limit,nfreq=len(freq),guard=guard,group=group,null50=q[0],null95=q[1],null99=q[2],
                 tail=(1.+sum(b>=m))/(1.+len(b)),exceed=sum(b>=m),reps=rep,seed=seed,maxgap=err,nextra=n,**peak)
def run_cap(tag,code,case,k,group,size,rep,nominal):
    d,p=baseline(code);r=Residual(d,case)
    N=int(np.ptp(r.t)*(2.-1./300.)*size)+1
    grid=np.linspace(1./300.,2.,N)
    if nominal==0.:
        m=d.mass*(d.p[6]if k==2 else 1.-d.p[6])
    else:m=nominal
    trial=[]
    verify=verify_projection()
    for limit in (min(13.,.49*m),min(5.,.49*m)):
        seed=zlib.crc32(f'cap_{tag}_{code}_{case}_{k}_{group}'.encode())
        z=constrained(r,k-1,grid,m,limit,5.,group,rep,seed)
        trial.append(dict(code=code,tag=tag,model=case,side=k,rank=r.rank,columns=r.m,verify=verify,**z))
        print(code,case,k,group,m,*[round(z[s],6)for s in ('maxmass','P','power','free_max','free_capped','mass','maxgap','tail')],flush=True)
    out=WIN/tag;out.mkdir(exist_ok=True)
    save(out/f'limit_{code}_{case}_{k}_{group}_{nominal}.csv',trial)
if __name__=='__main__':
    tag,codes,cases,groups,step,rep,host=sys.argv[1:8]
    jobs=list(product(codes.split(','),cases.split(','),(1,2),map(float,groups.split(',')),map(float,host.split(','))))
    code,case,k,g,m=jobs[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    run_cap(tag,code,case,k,g,int(step),int(rep),m)
