"""Photocentre marginalization and direct velocity jackknifes for Gl 229.

For a given pair orbit, integrate a single flux ratio for each unknown
passband, uniform in Bb/Ba. The first six HST positions share a ratio and
both NIRC2 epochs in the early 2020s share another. The last image uses
the K-band ratio from the inner fit. Camera covariances are retained.
Time uncertainty is uniform within the UT date. Fresh random shifts of
a low-discrepancy sequence avoid a common phase error in all outer draws.

Condition on the actual velocities vBa, vBb with a free common zero point.
Retain normalization including when integrating over extra calibration
terms. Variant comparisons always use a common subset of observations.
"""
from bridge_pair import *
from scipy.special import roots_legendre
from functools import lru_cache
@lru_cache(None)
def quadrature(n):
    x,w=roots_legendre(n)
    x=.5*(x+1.)
    return x/(1.+x),np.log(w*.5)
def image_average(C,d,delta,theta,nquad=16,return_samples=False):
    """delta is D_obs-by-time-draw-by-10-by-2 in mas (Bb relative to Ba).
    d is prediction less raw measurement for the pair barycentre.
    It can be an array on all time draws or independent of time draw.
    """
    n,r,m,_=delta.shape
    if d.ndim==2:d=d[:,None,:]
    d=np.broadcast_to(d,(n,r,2*m)).copy()
    f=theta[:,7]
    u=theta[:,8]
    d[:,:,-2:]+=(u/(1.+u)-f)[:,None,None]*delta[:,:,-1]
    root=np.linalg.cholesky(C)
    h=np.linalg.inv(root)
    a=(h@d.transpose(0,2,1)).transpose(0,2,1)
    base=-.5*(a*a).sum(2)-np.sum(np.log(np.diagonal(root,axis1=1,axis2=2)),1)[:,None]
    x,w=quadrature(nquad)
    for start,end in [(0,6),(6,7),(7,9)]:
        s=slice(2*start,2*end)
        u=delta[:,:,start:end].reshape(n,r,-1)
        z=(h[:,:,s]@u.transpose(0,2,1)).transpose(0,2,1)
        # Distinct bands here have independent cameras. The final K point
        # may correlate with the previous two and is already included in a.
        aa=(z*z).sum(2)
        bb=(z*a).sum(2)
        g=x[None,None,:]-f[:,None,None]
        ell=(-.5*aa[:,:,None]*g-bb[:,:,None])*g
        base+=logsumexp(ell+w,axis=2)
    return base if return_samples else logsumexp(base,axis=1)-np.log(r)
def integrated(C,d,pos,theta,nquad=16):
    return image_average(C,d,pos,theta,nquad)
def inner(theta,plx,t):
    # Vectorization of phase_orbit.orbit. Sky only. Times shape (n,draw,obs).
    p,e,i,w,O,tau,m,f=theta[:,:8].T[:,:,None,None]
    i=i*RAD;w=w*RAD;O=O*RAD
    M=TAU*((t-T0)/p-tau)
    E=M+e*np.sin(M)
    for _ in range(7):E-=((E-e*np.sin(E))-M)/(1.-e*np.cos(E))
    A=(m/MJ*(p/YR)**2)**(1./3.)*np.asarray(plx)[:,None,None]
    x=A*(np.cos(E)-e);y=A*np.sqrt(1.-e*e)*np.sin(E)
    U=np.cos(w)*x-np.sin(w)*y;V=np.cos(w)*y+np.sin(w)*x
    return np.stack([np.sin(O)*U+np.cos(O)*np.cos(i)*V,np.cos(O)*U-np.sin(O)*np.cos(i)*V],axis=-1)
def matrices(ph,x,k):
    return ph.raw['ci'][None]+x[:,k+1,None,None]**2*ph.eye+x[:,k+5,None,None]**2*ph.cameras
def confirm():
    exact()
    ph=Photos(dy.Model(K),1)
    ns=72;r=2
    rng=np.random.default_rng(8813)
    x=rng.uniform(.01,.4,size=(ns,8))
    y=np.tile(Phase().init,(ns,1))
    d=rng.normal(0.,2.,(ns,r,20))
    C=matrices(ph,x,0)
    assert not np.any(C[:,:12,12:]) and not np.any(C[:,12:14,14:])
    tt=ph.ti+rng.uniform(-.5,.5,size=(ns,r,10))
    z=inner(y,np.full(ns,PLX),tt)
    np.testing.assert_allclose(z[0],orbit(y[0],tt[0],PLX)[...,:2],atol=2.e-8)
    fast=integrated(C,d,z,y)
    dbl=integrated(C,d,z,y,32)
    assert np.max(abs(fast-dbl))<2.e-7,np.max(abs(fast-dbl))
    q,w=quadrature(16);p=np.eye(3)
    fx=np.stack(np.meshgrid(q,q,q),axis=-1).reshape(-1,3)
    ww=np.sum(np.stack(np.meshgrid(w,w,w),axis=-1),axis=-1).ravel()
    check=[]
    for i in range(3):
        f=np.c_[fx,np.full(len(fx),y[i,8]/(1.+y[i,8]))][:,ph.band]-y[i,7]
        allz=[]
        for j in range(r):
            u=(z[i,j][None]*f[:,:,None]).reshape(-1,20)
            allz.append(logsumexp(im_ll(C[i],d[i,j]+u)+ww))
        direct=logsumexp(allz)-np.log(r)
        np.testing.assert_allclose(direct,fast[i],atol=1.e-8)
        check.append(dict(i=i,dense=direct,fast=fast[i],doubled=dbl[i],maxerr=np.max(abs(fast-dbl))))
    v=np.array([orbit(a,tr)[:,2] for a in y]);cm=rng.normal(0.,200.,v.shape)
    for shared in [0.,300.,550.]:
        bb=velocity(y,v,cm,shared)
        aa=np.array([rv_ll(t,u[7],u[10],s,shared) for u,t,s in zip(y,v,cm)])
        np.testing.assert_allclose(aa,bb,atol=1.e-9)
        check[0]['rv%d'%shared]=np.max(abs(aa-bb))
    write('histtest',check)
    print(check,flush=True)
def velocity(theta,vel,cm,shared,keep=None,extra=None,scale=0.,pred=False):
    n=len(theta)
    f=theta[:,7];jit=theta[:,10]
    m=vel[:,:,None]*([0.,1.]-f[:,None,None])+cm[:,:,None]
    C=rv_e[None]**2+jit[:,None,None]**2
    if keep is None:keep=np.ones(7,bool)
    z=rv_y[keep][None]-m[:,keep];iw=1./C[:,keep]
    h=iw.sum(2);den=1.+shared**2*h
    w=h/den
    T=(iw*z).sum(2)
    a=T/den;b=w.sum(1)
    if pred:
        off=a.sum(1)/b
        return off,1./b
    yy=(iw*z*z).sum((1,2))-(shared**2*T*T/den).sum(1)
    ld=np.log(C[:,keep]).sum((1,2))+np.log(den).sum(1)
    chi=yy-(a.sum(1)**2)/b
    ld+=np.log(b)
    if extra is not None:
        # Shared offset or trend in the velocity of both components, with
        # Gaussian scale. Integrate it after the free overall offset.
        v=extra[keep]
        H=(w@v);q=(w@(v*v))-H**2/b
        proj=a@v-H*a.sum(1)/b
        chi-=proj**2/(q+1./scale**2)
        ld+=np.log1p(q*scale**2)
    return -.5*(chi+ld)
def name(kind,mode,rep,sat,it):return 'paired_%s_%d_%d_%d_%d'%(kind,mode,rep,sat,it)
def readpair(tag):
    ref=read(R/(tag+'.csv'))[0]
    with np.load(saved/(tag+'.npz')) as fin:d=dict(fin)
    return ref,d
def analyses(tag,nlog=4):
    exact();ref,d=readpair(tag);t0=time.time()
    seed=int(ref['seed'])+1370000;rng=np.random.default_rng(seed)
    m=dy.Model(K);ph=Photos(m,seed);k=9+7*int(ref['j']);n=len(d['X'])
    ok=np.isfinite(d['primary'])
    idx=np.where(ok)[0];t=d['theta'][idx];v=d['relative'][idx];cm=d['common'][idx];x=d['X'][idx]
    photo=d['info'][idx,0]
    vals=dict()
    ns=2**nlog
    tgrid=qmc.Sobol(10,seed=int(seed),scramble=True).random_base2(nlog)
    for label in ['dates','phases','K','null']:
        vals[label]=np.empty(len(idx))
    for lo in range(0,len(idx),256):
        s=slice(lo,lo+256);u=idx[s];l=len(u)
        C=matrices(ph,x[s],k)
        dd=d['im0'][u]+d['cb'][u]-ph.raw['xy']
        new=((tgrid[None]+rng.random((l,1,10)))%1.)
        a=inner(t[s],d['plx'][u],ph.ti+new-.5)
        b=inner(t[s],d['plx'][u],T0+t[s,0,None,None]*new)
        vals['dates'][s]=integrated(C,dd,a,t[s])
        vals['phases'][s]=integrated(C,dd,b,t[s])
        lam=t[s,8]/(1.+t[s,8])-t[s,7]
        fix=dd[:,None,:]+(lam[:,None,None,None]*a).reshape(l,ns,20)
        L=np.linalg.cholesky(C);q=np.linalg.inv(L)
        det=np.log(np.diagonal(L,axis1=1,axis2=2)).sum(1)
        vals['K'][s]=logsumexp(-.5*((q@fix.transpose(0,2,1))**2).sum(1),axis=1)-np.log(ns)-det
        vals['null'][s]=-.5*((q@dd[:,:,None])**2).sum((1,2))-det
    delta={k:v-d['logold'][idx] for k,v in vals.items()}
    base=d['primary'][idx]-photo
    ell=base+delta['dates'];allv=dict(main=ell,free_phase=base+delta['phases'],same_K=base+delta['K'],
                                       barycentric=base+delta['null'],old=d['primary'][idx],old_fixed=d['fixed_phase'][idx])
    for key in ['kepler','common0','phase_only_change','shared0','shared300']:
        allv[key]=d[key][idx]-photo+delta['dates']
    share=300. if ref['kind'].endswith('shared') else 0.
    use=np.ones(7,bool) if not ref['kind'].startswith('omit') else tr>=60370.
    rv=velocity(t,v,cm,share,use)
    np.testing.assert_allclose(allv['shared%d'%share],ell,atol=1.e-7)
    for jitter in [0.,100.,200.,300.,500.,750.,1000.]:
        ll=velocity(t,v,cm,jitter,use)
        allv['s%d'%jitter]=ell+ll-rv
    # Diagnostic for a separate zero point between February and March.
    feb=tr<60370.
    assert sum(feb)==2
    for scale in [150,300,500,1000]:
        allv['step%d'%scale]=ell+velocity(t,v,cm,share,use,extra=feb.astype(float),scale=scale)-rv
    for i in range(7):
        allv['omit%d'%i]=ell+velocity(t,v,cm,share,use&(np.arange(7)!=i))-rv
    allv['omitFeb']=ell+velocity(t,v,cm,share,~feb)-rv
    for x0 in [5,15,30]:
        allv['trend%d'%x0]=ell+velocity(t,v,cm,share,use,extra=tr-tr.mean(),scale=x0)-rv
    # Counterfactual with constant pair mass and a common orbit velocity
    # suppressed. This is a diagnostic, not an alternative physical planet.
    allv['static']=ell+velocity(t,v,d['wide'][idx],share,use)-rv
    np.testing.assert_allclose(allv['static'],allv['common0'],atol=1.e-6)
    tot=d['total'][idx];pair=d['mass'][idx];oo=d['sat'][idx]
    values=dict(total=tot,pair=pair,ratio=t[:,7],pbin=t[:,0],J=t[:,10],img=delta['dates'],
                hp=delta['phases'],parallax=d['plx'][idx],inc=t[:,2],Kratio=t[:,8],
                deltaJ=rv-velocity(t,v,d['wide'][idx],share,use),rangeV=np.ptp(cm,axis=1))
    if ref['kind'].startswith('scale'):
        values['scale']=t[:,-1]
        for half in [.001,.003,.005]:
            allv['plate%d'%round(half*1000)]=ell+np.where(abs(t[:,-1]-1.)<half,np.log(.010/half),-np.inf)
    if int(ref['sat']):
        P=np.exp(oo[:,0]);e=oo[:,2];mass=tot-pair
        a=(P/YR)**(2./3.)*(tot/MJ)**(1./3.)
        q=a/((t[:,0]/YR)**(2./3.)*(pair/MJ)**(1./3.))*(1.-e)
        alpha=a*(mass/tot)*d['plx'][idx]
        Kcm=TAU*a*AU/(P*86400.)*(mass/tot)*np.sqrt((1.-oo[:,3]**2)/(1.-e**2))
        values.update(P=P,m=mass,e=e,q=q,alpha=alpha,Kcm=Kcm,prob_over1=mass>1.,prob_over2=mass>2.,prob_short=P<165.,prob_q4=q<4.)
        # Restrict to a larger periapse at a fixed eccentricity where feasible.
        for limit in [4.,5.]:
            l0=12.1346*(3./(1.-e))**1.5*np.sqrt(pair/tot)
            l1=l0*(limit/3.)**1.5
            assert (l0<=P+1.e-7).all()
            # For l1>=1000 use zero extension and normalize analytically by
            # the fraction of the original e interval with available periods.
            emax=np.minimum(.8,1.-limit*(12.1346*np.sqrt(pair/tot)/1000.)**(2./3.))
            adj=np.log(np.log(1000./l0)/np.maximum(np.log(1000./l1),1.e-14)*.8/emax)
            allv['peri%d'%limit]=ell+np.where(l1<=P,adj,-np.inf)
        allv['mass_uniform']=ell+np.log((mass/tot)*np.log(100.)/.099)
    rows=[]
    for key,arr in allv.items():
        f=record(values if key in ['main','free_phase','omitFeb'] else {},arr,d['sel'][idx])
        f.update(ln=f['ln']+np.log(len(idx)/n),n=n)
        rows.append(dict(kind=ref['kind'],mode=ref['mode'],j=ref['j'],rep=ref['rep'],sat=ref['sat'],it=ref['iteration'],
                         tag=tag,baseZ=ref['baseZ'],norm=ref['inner_reference'],variant=key,**f))
    write('hist_'+tag,rows)
    np.savez_compressed(saved/('hist_'+tag+'.npz'),idx=idx,**allv)
    print(tag,rows[0]['ln'],rows[0]['ess'],rows[0]['ess_wide'],time.time()-t0,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':confirm()
    else:analyses(name(sys.argv[1],*map(int,sys.argv[2:])))

