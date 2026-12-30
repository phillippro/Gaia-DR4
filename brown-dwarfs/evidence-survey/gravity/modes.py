"""Carry competing GRAVITY fringe solutions into a second orbit analysis.

The profile gain maximizes a positive amplitude per file. Here instead
integrate that amplitude with a proper half-normal prior. For whitened
residuals and template, N=y'h and B=h'h are sufficient after removing the
two quadratures of stellar leakage. Compare with the zero-amplitude model.
A common noise variance, if rescaled, is frozen for each comparison. Only
within-night sky weights are used, not absolute spectroscopic Bayes factors.

All calibrations refer to the same photons. We keep all significantly
weighted fringes, evaluate a local Laplace approximation, and compute the
response to bracketing references, resampled files and integrations.
"""
from raw_bootstrap import *
from scipy.special import log_ndtr,logsumexp
from scipy.integrate import quad
def logbf(N,B,a,v):
    # N and B have file as the first axis and astronomical coordinates as the rest.
    z=N/np.sqrt(v*(B+v/a**2))
    return (.5*z*z+log_ndtr(z)+np.log(2.)-.5*np.log1p(a**2*B/v)).sum(0)
def check(N,B,a,v):
    worst=0.
    for j in range(len(N)):
        # Quadrature centered at the unconstrained Gaussian amplitude maximum.
        peak=N[j]/(B[j]+v/a**2);sig=np.sqrt(v/(B[j]+v/a**2))
        t=logbf(N[j:j+1],B[j:j+1],a,v)
        x=max(0.,peak)
        def f(u):
            b=x+sig*u
            return np.sqrt(2./np.pi)*sig/a*np.exp(b*N[j]/v-.5*(b*b)*(B[j]/v+1./a**2)-t)
        result=quad(f,max(-x/sig,-12.),12.,epsabs=1.e-10)[0]
        worst=max(worst,abs(result-1.))
    assert worst<1.e-6,worst
    return worst
def spec(hd,v):
    # Scale in the flux normalization of getdata() (science/fringe tracker).
    a=.0005 if hd!='cd' else .005
    return [('main',a,v),('quoted',a,1.),('hot',a,4.*v),('narrow',.2*a,v),('wide',4.*a,v)]
def totals(s,xy):
    return s.totals(xy)
def grid(s,choices,step=.30):
    m=int(np.ceil(s.radius/step))
    axis=np.linspace(-s.radius,s.radius,2*m+1)
    x=np.stack(np.meshgrid(axis,axis),-1).reshape(-1,2)+s.origin
    z=np.empty((len(choices),len(x)))
    for j in range(0,len(x),640):
        N,B=totals(s,x[j:j+640])
        assert np.isfinite(N).all() and (B>0.).all()
        for i,(_,a,v) in enumerate(choices):z[i,j:j+640]=logbf(N,B,a,v)
    return x,z.reshape(len(choices),len(axis),-1),axis
def best(gridxy,z,n):
    mask=(z==maximum_filter(z,size=5,mode='nearest'))
    idx=np.flatnonzero(mask)
    i=idx[np.argsort(-z.ravel()[idx])]
    assert len(i)>1
    return gridxy[i[:n]]
def stencil():
    return .003*np.array([[0.,0.],[1,0],[0,1],[-1,0],[0,-1],[1,1],[-1,1],[-1,-1],[1,-1]])
def geometry(v):
    y,p,q,m,n,a,b,c,d=np.moveaxis(v,-1,0)
    g=np.stack([p-m,q-n],-1)/.006
    u=(2*y-p-m)/.003**2
    h=(2*y-q-n)/.003**2
    k=(b+d-a-c)/.006**2
    H=np.stack([u,k,k,h],axis=-1).reshape(y.shape+(2,2))
    return y,g,H
def refine(s,starts,a,v,n=9):
    pos=starts.copy();off=stencil()
    for iteration in range(n+1):
        coords=pos[:,None,:]+off
        N,B=totals(s,coords.reshape(-1,2))
        ll=logbf(N,B,a,v).reshape(len(pos),9)
        y,g,H=geometry(ll)
        eig=np.linalg.eigvalsh(H)
        if iteration==n:break
        soft=np.maximum(1.e-6,.04*eig[:,-1]) if iteration<3 else np.full(len(y),1.e-6)
        ridge=np.maximum(soft-eig[:,0],0.)
        dp=np.linalg.solve(H+np.eye(2)*ridge[:,None,None],g[...,None])[...,0]
        step=dp/np.maximum(1.,norm(dp,axis=-1,keepdims=True)/.2)
        pos=np.clip(pos+step,starts-.7,starts+.7)
        pos=np.clip(pos,s.origin-s.radius,s.origin+s.radius)
        if np.max(abs(step))<1.e-8 and iteration<n-1:n=iteration+1
    valid=(eig[:,0]>0.)&(np.max(abs(pos-starts),axis=1)<.689)&(np.max(abs(pos-s.origin),axis=1)<s.radius-.01)
    C=np.linalg.inv(H+np.eye(2)*(~valid)[:,None,None]*1.e8)
    return pos,y,C,valid
def modes(s,x,z,a,v,n=60):
    starts=best(x,z,n)
    pos,y,C,valid=refine(s,starts,a,v)
    sel=[]
    for i in np.argsort(-y):
        if valid[i] and all(norm(pos[j]-pos[i])>.15 for j in sel):sel.append(i)
    assert sel
    X,Y,V=pos[sel],y[sel],C[sel]
    l=Y+np.log(2.*np.pi)+.5*np.linalg.slogdet(V)[1]
    # Evaluate how much coarse-grid mass the retained local modes miss.
    # It is a diagnostic only. When very narrow peaks fall between grid
    # nodes we normalize using the continuously refined solutions above.
    from scipy.spatial import cKDTree
    d,id0=cKDTree(X).query(x)
    missed=np.exp(logsumexp(z.ravel()[d>1.2])-logsumexp(z))
    return X,Y,V,np.exp(l-logsumexp(l)),missed
def bootstrap(s,X,count,seed):
    # The first-order score response approximates the conditional covariance
    # of a fringe solution. The global re-search in raw_bootstrap.py remains
    # the diagnostic for moving between different fringe solutions.
    from raw_bootstrap import weights
    rng=np.random.default_rng(seed)
    W=weights(s,rng,'nested',count)
    off=stencil()
    arr=s.terms((X[:,None,:]+off).reshape(-1,2))
    out=np.zeros((count+1,arr.shape[-1]))
    for g in np.unique(s.groups):
        use=s.groups==g
        A=np.vstack((np.ones(use.sum()),W[:,use]))
        N=A@arr[use,0];B=A@arr[use,1]
        out+=np.maximum(N,0.)**2/np.maximum(B,1.e-30)
    score,grad,H=geometry(.5*out.reshape(count+1,len(X),9))
    cov=np.linalg.pinv(H[0],rcond=1.e-10)
    dx=np.einsum('pij,bpj->bpi',cov,grad[1:]-grad[:1])
    return np.stack([np.cov(t.T) for t in np.moveaxis(dx,1,0)]),np.mean(norm(dx,axis=-1)>.65,axis=0)
def ellipse(C,prefix=''):
    r=np.sqrt(C[0,0]);s=np.sqrt(C[1,1])
    return {prefix+'eE':r,prefix+'eN':s,prefix+'rho':C[0,1]/r/s}
def summarize(hd,night,idx,n=512):
    start=time.time();label,s=model(hd,night,idx)
    file=lambda sub:OUT/('%s_%s_%s.csv'%(sub,night,label))
    info=read(file('solutions'))[0];xy=location(info).astype(float)
    assert len(s.r)==int(info['nrow'])
    dof=2*sum(r.n-r.Q.shape[1]//2 for r in s.r)-len(s.labels)-2
    var=max(1.,(s.total-float(info['gain']))/dof)
    choices=spec(hd,var)
    N,B=totals(s,xy)
    amp=N/B
    err=check(N,B,*choices[0][1:])
    print(hd,night,label,s.origin,len(s.r),dof,var,amp,err,flush=True)
    X,Z,axis=grid(s,choices)
    res=[];out=[];refs=[]
    if idx==0:refs=[model(hd,night,i)[1] for i in (5,6)]
    bs=read(OUT/('draws_%s_%s_nested.csv'%(night,label)))[1:] if idx in (0,1) else []
    boot=np.array([location(u) for u in bs],float)
    for (name,a,v),z in zip(choices,Z):
        x,y,C,w,lost=modes(s,X,z,a,v)
        h=norm(x-xy,axis=1);match=np.argmin(h)
        u=0 if h[match]>1. else w[match]
        close=(norm(x[:,None,:]-boot[None,:,:],axis=2)<1.).mean(1) if bs else np.zeros(len(x))
        head=dict(hd=hd,night=night,variant=label,prior=name,ntime=len(np.unique(s.stamps)),nrow=len(s.r),
           variance=v,scale=a,error_quad=err,dof=dof,amplitude=np.median(amp),active=np.count_nonzero(w>.001),
           loss=lost,mjd=info['avg_epoch'],bestL=y[0],bestw=w[0],weight_profile=u,best_boot=close[0],
           mass2=w[:2].sum(),mass5=w[:5].sum(),nmode=len(x))
        logdet=np.log(2.*np.pi)+.5*np.linalg.slogdet(C)[1]
        head.update(uniform_sky=logsumexp(y+logdet)-2.*np.log(2.*s.radius))
        res.append(head)
        # Marginal likelihood peaks and within-mode calibration variations.
        l=min(14,len(x));extra=name=='main'
        if extra:
            V,ld=bootstrap(s,x[:l],n,220014+int(night[:5]))
            sens=[refine(t,x[:l],a,v) for t in refs]
        for j,(pt,t,c,g) in enumerate(zip(x,y,C,w)):
            row=dict(hd=hd,night=night,variant=label,prior=name,rank=j+1,east=pt[0],north=pt[1],ln=t,drop=y[0]-t,
                     weight=g,bootstrap=close[j],profile_offset=h[j],**ellipse(c))
            if extra and j<l:
                m=V[j];d=np.zeros(2);ok=0
                if refs:
                    d=sens[0][0][j]-sens[1][0][j];ok=int(sens[0][3][j] and sens[1][3][j])
                    row.update(dE=d[0],dN=d[1],ref_east1=sens[0][0][j,0],ref_north1=sens[0][0][j,1],
                               ref_east2=sens[1][0][j,0],ref_north2=sens[1][0][j,1])
                # A positive semidefinite inflation accounting for overdispersion.
                # The bootstrap already includes photon noise, hence take a
                # maximum in the formal covariance metric, not the sum.
                H=np.linalg.cholesky(c);J=np.linalg.inv(H)
                e,T=np.linalg.eigh(J@m@J.T)
                t1=(H@T*np.sqrt(np.maximum(1.,e)))
                cv=t1@t1.T+.25*np.outer(d,d)
                row.update(near_break=ld[j],bracket=norm(d),valid=ok,**ellipse(m,'boot_'),**ellipse(cv,'local_'))
            out.append(row)
        print(name,len(y),lost,w[:3],x[:2],time.time()-start,flush=True)
    save('mixture_%s_%s'%(night,label),out)
    save('mode_stats_%s_%s'%(night,label),res)
if __name__=='__main__':summarize(sys.argv[1],sys.argv[2],*map(int,sys.argv[3:]))
