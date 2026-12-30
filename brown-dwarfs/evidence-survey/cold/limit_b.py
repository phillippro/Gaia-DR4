"""Can a dark moon physically generate the fitted ellipse?

For a projected circular orbit, the four Thiele-Innes constants form
a 2x2 matrix. Its largest singular value equals the angular semimajor
axis. The admissible set is a spectral-norm ball, without any restriction
on orientation or phase. Solve each constrained least-squares problem
and compute an explicit duality gap for the reported improvement.
"""
from blind_companion import *
from scipy.optimize import minimize_scalar,brentq
def amplitude(p,mass,body,pi):
    return pi*(mass/(body+mass))*np.cbrt((body+mass)/J*(p/Y)**2)
def massof(p,ang,body,pi):
    if ang<=0.:return 0.
    upper=body
    while amplitude(p,upper,body,pi)<ang:upper*=2.
    return brentq(lambda m:amplitude(p,m,body,pi)-ang,0.,upper)
def spectral(q):
    return np.linalg.svd(q.reshape(2,2),compute_uv=False)[0]
def limited(H,b,cap):
    # Projected gradient on the closed operator-norm ball. The support
    # function of the cap is cap times the nuclear norm of its argument.
    z=np.linalg.solve(H,b)
    if spectral(z)<=cap:return z@b,0.,0
    def project(x):
        U,s,V=np.linalg.svd(x.reshape(2,2))
        return ((U*np.minimum(s,cap))@V).ravel()
    v=project(z)
    eig=np.linalg.eigvalsh(H)
    assert min(eig)>0.
    gamma=1./eig[-1]
    mu=(np.sqrt(eig[-1])-np.sqrt(eig[0]))/(np.sqrt(eig[-1])+np.sqrt(eig[0]))
    x=v.copy()
    for it in range(2000):
        new=project(x+gamma*(b-H@x))
        grad=b-H@new
        l=new@(b+grad)
        error=2.*(cap*np.linalg.svd(grad.reshape(2,2),compute_uv=False).sum()-grad@new)
        if error<2.e-8:
            assert error>=-1.e-6 and spectral(new)<cap+1.e-7 and l>=-2.e-8
            return l,max(0.,error),it+1
        x=new+mu*(new-v)
        v=new
    raise RuntimeError((error,cap,eig))
def arrays(h,d,Z,y,idx,free,F):
    X,A=matrices(h,d,Z,F,idx,free)
    if free:
        G=gram(A)
        X=X-G@(G.transpose(0,2,1)@X)
    V=X.transpose(0,2,1)
    H=V@X;rhs=V@y
    coef=np.linalg.solve(H,rhs[:,:,None])[:,:,0]
    delta=np.sum(coef*rhs,axis=1)
    return H,rhs,coef,delta
def fit_probe(h,d,proj,b,a,meta,mode,oversample,short):
    Z,y=proj[mode];free=mode=='freeA';idx=b,a
    span=np.ptp(h.data[b,0])*(1.-vf.LB)
    full=np.ptp(np.r_[h.data[:,0]*(1.-vf.LB),d.t-vf.tdb(ll.JD)])
    n=full if free else span
    F,grid=frequencies(n,oversample,not short)
    def get(t):return arrays(h,d,Z,y,idx,free,t)
    H,rhs,coef,delta=[np.concatenate(x) for x in zip(*[get(F[i:i+192])for i in range(0,len(F),192)])]
    pi=meta['plx'];body=meta['MB']
    sig=Z[:,b].T@y
    t,e,v,_,_,_,_,_,d0,_,_=h.data.T
    # The constant part of a focus-centred ellipse is in the common
    # zero-point column space. Verify rather than assuming this identity.
    rem=np.linalg.norm(Z[:,b]@np.c_[e[b]*d0[b],v[b]*d0[b]])
    assert rem<1.e-6,(rem,mode)
    steps=[]
    for lo,hi,sl in grid:
        j=sl.start+np.argmax(delta[sl])
        f0=F[j];step=F[1]-F[0]
        opt=minimize_scalar(lambda f:-get(np.array([f]))[-1][0],bounds=(max(f0-step,1./hi),min(f0+step,1./lo)),
                            method='bounded',options={'xatol':1.e-13})
        f=opt.x if -opt.fun>=delta[j] else f0
        h0,u,c,gain=[u[0] for u in get(np.array([f]))]
        p=1./f;axis,minor=np.linalg.svd(c.reshape(2,2),compute_uv=False)
        m=massof(p,axis,body,pi)
        assert abs(amplitude(p,m,body,pi)-axis)<1.e-6
        z=dict(**meta,mode=mode,bandlo=lo,bandhi=hi,nfreq=sl.stop-sl.start,gridP=1./f0,gridchi=delta[j],
               period=p,peak=gain,amp=axis,minor=minor,equiv=m,q=m/body,amp05=amplitude(p,.1*body,body,pi),
               amp13=amplitude(p,13.,body,pi),df=len(y),scale=y@y/len(y),const_check=rem)
        diff=0.;worst=0
        for label,upper in [('ratio',.1*body),('heavy',13.)]:
            lim=amplitude(p,upper,body,pi)
            fit,gap,it=limited(h0,u,lim);diff=max(diff,gap);worst=max(worst,it)
            z[label+'_peak']=fit;z[label+'_loss']=gain-fit
            if not free:
                # For any eccentricity after removal of the constant
                # focus term, the projected excursion is at most the
                # semimajor axis. Dropping the negative quadratic term
                # yields a conservative upper bound for this period.
                z[label+'_ecc_bound']=2.*lim*np.sum(abs(sig)*abs(d0[b]))
            # Maximum within the same 3 Fourier bins on either side.
            candidates=np.flatnonzero((abs(F-f)<3./span)&(F<=1./lo)&(F>=1./hi))
            alt=[(fit,p)]
            for t0 in candidates:
                p0=1./F[t0];limit=amplitude(p0,upper,body,pi)
                C,G,I=limited(H[t0],rhs[t0],limit);diff=max(diff,G);worst=max(worst,I)
                alt.append((C,p0))
            q,altp=max(alt)
            z[label+'_near']=q;z[label+'_period']=altp
        # Smallest angular size within a fixed likelihood contour at
        # the selected frequency: descriptive only, after searching.
        for name,g0 in [('drop4',4.),('drop9',9.)]:
            if gain<g0:alpha=0.
            else:alpha=brentq(lambda v:limited(h0,u,v)[0]-(gain-g0),0.,axis)
            z[name]=alpha;z[name+'_m']=massof(p,alpha,body,pi)
        z.update(dual_gap=diff,iterations=worst)
        steps.append(z)
    return steps
def run(cfg,folder,old,rep,over):
    key,case,frame=cfg.split('/')
    seed=vf.nums(f'blindB_{key}_{case}_{frame}_{old}_{rep}')
    rg=np.random.default_rng(seed)
    h,d,z,x,m,ms,ref,jit,MB=model(key,case,frame,rep,rg)
    proj,b,a,meta=project(h,d,z,x,ref,jit)
    head=dict(key=key,rv=case,frame=frame,rep=rep,seed=seed,MB=MB,ms=ms,over=over,**meta)
    stats=[]
    for mode,up in [('solo',True),('joint',True),('freeA',False)]:
        stats+=fit_probe(h,d,proj,b,a,head,mode,over,up)
    path=vf.OUT/folder;path.mkdir(exist_ok=True,parents=True)
    name=cfg.replace('/','_')+'_'+str(rep)+'.csv'
    vf.save(path/name,stats,list(dict.fromkeys(k for r in stats for k in r)))
    for z in stats:
        print(z['mode'],z['bandlo'],z['bandhi'],*[round(z[k],4)for k in 'period peak amp equiv drop9_m heavy_peak heavy_near'.split()],flush=True)
if __name__=='__main__':
    folder,orig,cfg,over=sys.argv[1:5];a=cfg.split(',')
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID','0')),len(a))
    run(a[j],folder,orig,rep,int(over))
