"""Independent measure for the physical light model.

The old Thiele-Innes (TI) analysis is a proposal. At each proposed clock
and noise pair we keep the orientation, analytically integrate the scale
and radial direction of that proposal, and replace the TI measure by the
physical one. All individual priors are normalized. No catalogue orbit is
needed. Compare against direct nested sampling in photo.py.
"""
from photo import *
from scipy.special import ndtri,ndtr
from scipy.integrate import quad
from scipy.stats import qmc
from functools import lru_cache
RAWQ=FULL.parent/'radial'
OUTQ=HERE/'radial'
# Orientation prior dcos(i) dOmega domega, with one node branch.
LOG_ANGLE=-2.*math.log(T)
def matrix(a,c,n,w):
    x,y,u,v=np.cos(n),np.sin(n),np.cos(w),np.sin(w)
    return a[...,None]*np.stack([x*u-c*y*v,-x*v-c*y*u,y*u+c*x*v,-y*v+c*x*u],axis=-1)
def angles(ti):
    e,f,n,g=ti.T
    p,q=np.arctan2(n-f,e+g),np.arctan2(n+f,e-g)
    node=(.5*(p+q))%math.pi;w=(p-node)%T
    s=np.hypot(n-f,e+g);t=np.hypot(n+f,e-g)
    a=(s+t)*.5;c=(s-t)/(s+t)
    assert np.max(abs(ti-matrix(a,c,node,w)))<1.e-9
    return a,c,node,w
def jac(a,c,node,w):
    # d^4 T = a^3 (1 - c^2) da dc dOmega domega.
    u=np.array([a,c,node,w])
    E=np.eye(4)*1.e-25
    A=np.array([np.imag(matrix(*(u+1j*e)))/1.e-25 for e in E])
    return np.abs(abs(np.linalg.det(A))/(a**3*(1-c*c))-1.)
def reference(h,c,mean,cov):
    # Direct QR of the complete whitened problem. Implied TI covariance
    # includes correlations with the parallax and the two proper motions.
    D,y,C=h.design(c);B=solve_triangular(np.linalg.cholesky(C),np.c_[D,y],lower=True)
    V=np.zeros((h.extra,B.shape[1]));V[:,:h.extra]=np.eye(h.extra)
    B=np.vstack((B,V))
    Q,R=np.linalg.qr(B[:,:-1])
    K=solve_triangular(R,np.eye(len(R)))
    a=K@(Q.T@B[:,-1]);s=h.Z[7]
    sl=slice(h.start,h.start+4)
    q=K[sl]*s
    return max(np.max(abs(s*a[sl]-mean)),np.max(abs(cov-q@q.T)))
def prepare(h,U,L):
    # Only need perturbations of the last four Gaussian columns and the
    # unconstrained/common columns following them in the Cholesky system.
    h.u[30:30+h.K]=0.;h.u[60:]=0.
    start=62+h.start
    z=h.o[start:start+4]
    keys=list(range(30,30+h.K))+list(range(60+h.start,60+h.start+4))
    A=np.empty((len(U),4));C=np.empty((len(U),4,4))
    K=np.zeros((len(keys),4))
    err=[0.];s=np.empty(len(U))
    for i,c in enumerate(U):
        ell=h.eval(c);s[i]=h.Z[7]
        if abs(ell-L[i])>1.e-6:raise ValueError((ell,L[i]))
        A[i]=z*s[i]
        for j,k in enumerate(keys):
            h.u[k]=1.;h.eval(c);K[j]=z;h.u[k]=0.
        W=K*s[i]-A[i];C[i]=W.T@W
        if i<4 or i%1807==0:err.append(reference(h,c,A[i],C[i]))
    assert max(err)<1.e-5,max(err)
    return A,C,s,max(err)
def moment(t):
    # E[X_+^3] when X is a unit normal with mean t.
    r=(t**3+3.*t)*ndtr(t)+(t*t+2.)*np.exp(-.5*t*t)/np.sqrt(T)
    assert min(r.ravel())>0.
    return r
@lru_cache(None)
def nodes(n,lo,hi):
    x,w=np.polynomial.legendre.leggauss(n)
    return lo*(hi/lo)**((x+1.)*.5),w*.5
def radial(c,R,s,mean,cov,logs,limits,n):
    # Joint marginalized likelihood times p(c,Omega,omega). Compute
    # the same quantity for every s in the log-uniform scale integral
    # from a *single* conditional Gaussian at s0 by a change of measure.
    Q=np.linalg.inv(cov)
    logN=logs-2.*np.log(T)-.5*np.linalg.slogdet(cov)[1]+np.log1p(-c*c)
    u=np.einsum('ij,ijk,ik->i',mean,Q,mean)
    p=np.einsum('ij,ijk,ik->i',mean,Q,R)
    v=np.einsum('ij,ijk,ik->i',R,Q,R)
    x,w=nodes(n,*limits)
    D=v[:,None]+(1.+c[:,None]**2)*(x[None,:]**-2-s[:,None]**-2)
    assert D.min()>0.
    t=p[:,None]/np.sqrt(D)
    W=np.log(w)+4.*np.log(s[:,None]/x[None,:])-2.*np.log(D)+.5*(t*t-u[:,None])+np.log(moment(t)*np.sqrt(T))
    return logN+logsumexp(W,axis=1)
def numerical(ti,s,mu,C,l,limits):
    # Independent quadrature directly over the TI radius. The scale
    # integrates to a difference of incomplete gamma functions. Use
    # a finite interval that extends at least 20 sigma above the peak.
    a,c,n,w=(k[0]for k in angles(ti[None,:]))
    R=ti/a
    q=np.linalg.inv(C)
    h=R@q@R-(R@R)/s**2;j=R@q@mu
    assert h>0.
    lo,hi=limits
    t=max(0.,j/h);width=1./np.sqrt(h)
    def kernel(r):
        if r<=0.:return 0.
        Q=.5*(R@R)*r**2
        X,Y=Q/lo**2,Q/hi**2
        integral=((1.+Y)*np.exp(-Y)-(1.+X)*np.exp(-X))/(2.*Q**2*math.log(hi/lo))
        return r**3*s**4*integral*np.exp(-.5*(r-t)*(h*(r+t)-2.*j))
    end=t+20.*width
    pts=sorted({r for r in (lo*.01,lo*.1,lo,lo*2.,t-10*width,t-3*width,t-width,t,t+width,t+3*width)if 0.<r<end})
    value,error=quad(kernel,0.,end,points=pts,epsabs=1.e-16,epsrel=1.e-8,limit=120)
    assert value>0. and error/value<1.e-5
    return (l+np.log1p(-c*c)-2.*np.log(T)-.5*np.linalg.slogdet(C)[1]-.5*mu@q@mu+
            t*(j-.5*h*t)+np.log(value)),jac(a,c,n,w)
def cube(k,source,power,r,seed,dimension=6):
    # Generate the clock, reference orientation and exact denominator once.
    src=main_names[k]
    if source=='span':src+='-span-diffuse'
    if source=='noPS':src=k+'-fine-deltaPi'
    h=Test(src,2)
    t=time.time()
    i=r%2
    v=qmc.Sobol(dimension,seed=seed).random_base2(power)
    with np.load(base(src,2,i)) as f:
        U,L,Z,w=f['U'],f['ll'],float(f['logz']),f['w']
    u=w.cumsum();idx=np.searchsorted(u/u[-1],v[:,0])
    unique,inverse=np.unique(idx,return_inverse=True)
    print(k,source,r,len(U),len(unique),Z,flush=True)
    mset,cset,sset,check=prepare(h,U[unique],L[unique])
    u=U[idx];P=h.period0[0]*np.exp(h.step*u[:,2]);mean=mset[inverse];cov=cset[inverse]
    ss=sset[inverse];logs=L[idx]
    chol=np.linalg.cholesky(cov)
    ti=mean+np.einsum('ijk,ik->ij',chol,ndtri(v[:,1:5]))
    a,c,node,w=angles(ti)
    R=ti/a[:,None]
    ref=np.zeros(len(v));err=[]
    for j in range(0,len(v),4096):
        sl=slice(j,j+4096)
        args=c[sl],R[sl],ss[sl],mean[sl],cov[sl],logs[sl],h.shape
        ref[sl]=radial(*args,80)
        err.append(np.max(abs(ref[sl]-radial(*args,48))))
    test=[];det=[]
    for j in range(14):
        x,y=numerical(ti[j],ss[j],mean[j],cov[j],logs[j],h.shape)
        test.append(abs(x-ref[j]));det.append(y)
    assert max(test)<1.e-6 and max(det)<1.e-7 and max(err)<.002,(max(test),max(det),max(err))
    pars=np.c_[u[:,:4],u[:,4]-.5,(1.+c)*.5,node/np.pi,w/T]
    info=dict(key=k,source=source,rep=r,origin=i,base=src,n=len(idx),refZ=Z,seed=seed,distinct=len(unique),
              covariance=check,quadrature=max(test),jacobian=max(det),mesh=max(err),delivery=time.time()-t)
    return dict(it=idx,pars=pars,ref=ref,P=P,a=a,choice=v[:,5],L0=logs,s=ss,free=v[:,6:]),info
def photopool(obj,seed,power):
    scene=obj.scene
    x=qmc.Sobol(5,seed=seed).random_base2(power)
    valid=[];ell=[];distance=[]
    for i,c in enumerate(x):
        r=scene.point(c)
        if r is None:continue
        f=r[3]-(0. if obj.dark else r[11])
        valid.append(i);ell.append(scene.lphot(r));distance.append(f*(r[1]+r[2])**(1./3.))
    l=logsumexp(ell);W=np.exp(ell-l)
    return x[valid],W,np.asarray(distance),l-np.log(len(x))
def pair(obj,d,x,probs,dist):
    # Stratify the light-only sample by apparent physical amplitude.
    # Proposal probabilities are corrected exactly, including the floor.
    est=d['a']/float(systems[obj.key]['plx_A'])*(J*(Y/d['P'])**2)**(1./3.)
    D=np.minimum(4.,np.abs(dist));bins=np.arange(0.,4.01,.025)
    fit=np.rint(D/.025).astype(int);target=np.rint(np.minimum(4.,est)/.025).astype(int)
    i=np.argsort(fit)
    a=np.r_[0.,np.cumsum(probs[i])];a/=a[-1]
    b=np.searchsorted(fit[i],np.arange(len(bins)+1))
    c=a[b];np.testing.assert_allclose(c[-1],1.,atol=1.e-10)
    scale=np.maximum(.06,(.17 if obj.key=='w04'else .11)*bins)
    V=np.exp(-.5*((bins[None,:]-bins[:,None])/scale[:,None])**2)
    density=.2+.8*V/np.maximum((V@np.diff(c))[:,None],1.e-200)
    # If the local conditional component is negligible, retain the
    # uniform light-only component and normalize the actual proposal.
    density/=np.sum(density*np.diff(c),axis=1)[:,None]
    draw=np.empty(len(target),int)
    for j in np.unique(target):
        use=target==j
        C=np.r_[0.,np.cumsum(density[j]*np.diff(c))]
        z=d['choice'][use]
        chosen=np.minimum(np.searchsorted(C,z,side='right')-1,len(bins)-1)
        mass=c[chosen]+(z-C[chosen])/density[j,chosen]
        draw[use]=i[np.clip(np.searchsorted(a,mass,side='right')-1,0,len(i)-1)]
    correction=np.log(density[target,fit[draw]])
    return x[draw],correction,dist[draw]<0.
def replace(obj,d,seed,power):
    x,prob,dist,lp=photopool(obj,seed,power)
    m,adjust,reverse=pair(obj,d,x,prob,dist)
    # Fold the azimuth by pi if the optical photocentre is inverted.
    # Transform the sampled mean anomaly back to mean longitude.
    c=d['pars'].copy();c[:,7]=(c[:,7]+.5*reverse)%1.;c[:,4]=(c[:,4]+c[:,7])%1.
    U=np.c_[c,m]
    Y=np.empty(len(U));light=Y.copy()
    for i,u in enumerate(U):
        assert obj.decode(u)
        Y[i]=obj.calc();light[i]=obj.light
    w=Y+LOG_ANGLE-d['ref']-adjust
    return U,w,Y+light,lp
def save_draw(k,s,r,power,seed,info,d):
    start=time.time()
    obj=Photo(k,s)
    U,lr,L,lp=replace(obj,d,seed,power)
    ell=logsumexp(lr);wt=np.exp(lr-ell);ln=ell-np.log(len(wt))
    check=max(obj.inspect(U[j])for j in wt.argsort()[-6:])
    q=dict(**info,mode=s,seed2=seed,phot=lp,delta=ln,condZ=ln+info['refZ'],light_power=power,ess=1./(wt@wt),
      peak=wt.max(),fraction=np.mean(lr>ell-25.),outer=1./np.sum(np.bincount(d['it'],weights=wt)**2),
      half=abs(logsumexp(lr[::2])-logsumexp(lr[1::2])),first=abs(logsumexp(lr[:len(lr)//2])-logsumexp(lr[len(lr)//2:])),qr=check)
    sample,idx=posterior(obj,U,wt,np.random.default_rng(seed+1),8192)
    assert np.max(abs(sample['log_astro']+sample['log_light']-L[idx]))<1.e-6
    path=filename(k,s,r)
    RAWQ.mkdir(exist_ok=True)
    if s=='std' or k=='w12' or (k=='w21' and s in ('noPS','span')):
        np.savez_compressed(RAWQ/(path+'.npz'),U=U,w=wt,LL=L,logz=q['condZ']+lp,idx=idx,**sample)
    sample.pop('coeff');W=np.ones(len(idx))/len(idx)
    for nm,vec in sample.items():
        if nm in ('bound2','outside','below','edge','cold','pin','beyond'):q[nm]=vec.mean()
        else:qstats(q,nm,W,vec)
    q['seconds']=time.time()-start
    print(path,'dZ',ln,'condZ',q['condZ'],'effective',q['ess'],'rate',q['peak'],'s',q['seconds'],q['m150'],q['m250'],q['period50'],flush=True)
    name=OUTQ/f'iso_{path}.csv'
    if name.is_file():
        old=read(name)[0]
        for prop in ('condZ','ess','phot','m150','m250','period50'):
            assert np.allclose(float(old[prop]),q[prop],rtol=1.e-8,atol=1.e-6)
    else:write(name,[q])
def main():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    keys,sources,recipes,power,size,offset=sys.argv[1:7]
    groups=list(product(keys.split(','),sources.split(',')))
    r,j=divmod(idx,len(groups));k,c=groups[j]
    r+=int(offset);N=int(power);M=int(size)
    seed=nam(f'sphere_{k}_{c}_{N}_{r}')
    OUTQ.mkdir(exist_ok=True)
    d,info=cube(k,c,N,r,seed)
    print(info,flush=True)
    for s in recipes.split(','):
        v=c if s=='std'else c+'_'+s if c!='std'else s
        save_draw(k,v,r,M,nam(f'adopt_{k}_{v}_{N}_{r}'),info,d)
if __name__=='__main__':main()
