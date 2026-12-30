"""Independent paired calculation of Gl 229 circumbinary evidence.

Start with wide solutions *without* an extra body on B, then draw its orbit
directly from that model's normalized conditional prior, holding the total B
mass and barycentre fixed. This leaves every A datum exactly invariant. Only
B-A, the original closure phases and the Ba/Bb velocities need re-evaluation.
Use a surrogate solely for unbiased intermediate resampling. The final weights
include its reciprocal, the transported conditional density, normalized RV
quadrature and the full interacting likelihood. No Gaussian mass constraint
from a second use of the same data.
"""
from resolve import *
from phase_checks import Extra,exact
from pair_exact import Pair
from scipy.stats import multivariate_normal,multivariate_t
import pair_exact
from omission import Sensitivity,evaluate as masked_rv
import copy
saved=D.parent/'outputs'/('paired'+SUFFIX)
experiments=[(0,None),(1,0),(1,1),(1,6),(1,7)]
kinds=['precision','shared','night','night_shared','vary','base','vary_shared','fiber','omit','omit_shared','scale','scale_shared']
def model(kind):
    exact()
    if kind in ['precision','night','night_shared','fiber']:p=Extra(kind)
    elif kind.startswith(('omit','scale')):p=Sensitivity(kind)
    else:p=Phase(kind)
    return prep(p)
def marginal(p,rng,verify=True):
    q=Mixture(p,rng)
    keep=np.isin(q.idx,[7,10],invert=True)
    q.idx=q.idx[keep];q.d=len(q.idx)
    q.mu=q.mu[:,np.r_[True,keep]]
    q.grad=q.grad[:,keep];q.Q=q.Q[:,keep][:,:,keep]
    q.C=np.linalg.inv(q.Q);q.L=np.linalg.cholesky(q.Q)
    q.lognorm=-.5*(q.d*np.log(TAU)+np.linalg.slogdet(q.Q)[1])
    from scipy.special import gammaln
    d=q.d;df=q.df
    q.lognorm[-1]+=gammaln((d+df)*.5)-gammaln(df*.5)+.5*d*np.log(2./df)
    if verify:print('density error',q.verify(),flush=True)
    return q
def aperture(o,mt):
    return np.exp(o[:,1])*mt
def circumbinary(rng,n):
    # Same period law as additional.Wide. Orbit orientation corresponds
    # to the direction of B's reflex; the physical body is opposite.
    u=qmc.Sobol(7,seed=rng,scramble=True).random_base2(int(np.ceil(np.log2(n))))[:n]
    frac=.001*np.exp(np.log(100.)*u[:,1]);e=.8*u[:,2]
    lo=12.1346*(3./(1.-e))**1.5*np.sqrt(1.-frac)
    assert np.max(lo)<1000.
    P=lo*np.exp(u[:,0]*np.log(1000./lo))
    oo=np.c_[np.log(P),np.log(frac),e,2.*u[:,3]-1.,TAU*u[:,4:]]
    return oo
def predict(m,x,h,t):
    return np.concatenate([dy.predict(m,q,h,t)[0] for q in np.array_split(x,max(1,len(x)//768))],0)
def makefirst(rng,m,p,ph,j,part,rep,n):
    h=dy.HOSTS[j];assert 'B' not in h
    X,M,w,Z=distribution(j,part,rep)
    sel=dy.resamp(w,n,rng)
    x=X[sel].copy()
    mass=M[sel,5].copy();plx=M[sel,7].copy()
    del M,X
    y=predict(m,x,h,m.d['ti'])[:,:,:2].reshape(n,20)
    vel=np.concatenate([dy.predict(m,q,h,tr)[2][:,:,2] for q in np.array_split(x,max(1,n//768))],0)
    return x,sel,mass,plx,y,vel,Z
def firststage(rng,m,p,mix,ph,rv,j,part,rep,sat,n,b):
    h=dy.HOSTS[j]
    X,sel,tot,plx,Y,V,Z=makefirst(rng,m,p,ph,j,part,rep,n)
    if sat:
        oo=circumbinary(rng,n)
        mg=tot-aperture(oo,tot)
        cb=dy.additional(m.d['ti']-m.ref,oo,tot/MJ,plx,False)[:,:,:2].reshape(n,20)
        vel=V+dy.additional(tr-m.ref,oo,tot/MJ,plx,False)[:,:,2]
    else:
        mg=tot.copy();cb=np.zeros_like(Y);vel=V.copy();oo=np.zeros((n,7))
    ln=np.zeros(n);k=m.nw+7*j
    old=np.empty(n);dc=np.empty(n)
    # A cheap predictive screen, used only to select the points at which
    # the full closure-phase and dynamical likelihood will be evaluated.
    for l in range(0,n,1024):
        r=slice(l,l+1024)
        B=X[r,k+1,None,None]**2*ph.eye+X[r,k+5,None,None]**2*ph.cameras
        def lk(C,res):
            L=np.linalg.cholesky(C)
            d=np.linalg.solve(L,res[:,:,None])[...,0]
            return -.5*(d*d).sum(1)-np.log(np.diagonal(L,axis1=1,axis2=2)).sum(1)
        old[r]=lk(B+m.d['ci'],Y[r]-m.d['xy'])
        dc[r]=lk(B+ph.raw['ci']+1.15**2*ph.eye,Y[r]+cb[r]-ph.raw['xy'])-old[r]
    # Approximate changes with mass by regressing the inner velocity on
    # total mass in a stand-alone run. The approximation has no role in
    # the target likelihood. Explicit floors retain support away from it.
    x=mix.center
    beta=(mix.w*(mix.x[:,6]-x[6]))@mix.x
    sd=beta[6]**.5;beta/=sd**2
    v0=orbit(x,tr)[:,2]
    slope=orbit(x+beta,tr)[:,2]-v0
    vk=v0+(mg[:,None]-x[6])*slope
    lm=-.5*((mg-x[6])/sd)**2
    for l in range(0,n,2048):
        r=slice(l,l+2048)
        v=vk[r]
        a=rv.solve(v,vel[r])[0];c=rv.solve(v,V[r]*0.)[0]
        ln[r]=lm[r]+a-c+dc[r]
    if n==b:
        ix=np.arange(n);ratio=np.zeros(n);pilot_eff=n
    else:
        val=np.clip(ln,-20.,8.)
        prob=.95*dy.probability(.72*val)+.05/n
        pilot_eff=1./(prob@prob)
        ix=dy.resamp(prob,b,rng);ratio=-np.log(prob[ix]*n)
    for u in ix[:4]:
        a=ph.base(X[u,k:],Y[u])
        assert abs(a[2]-old[u])<1.e-6
        if sat:
            xx=np.r_[X[u,:k],oo[u],X[u,k:]]
            ys=dy.predict(m,xx,h+'B',m.d['ti'])[0][:,:2].ravel()
            np.testing.assert_allclose(ys,Y[u]+cb[u],atol=1.e-6)
            np.testing.assert_allclose(dy.predict(m,xx,h+'B',tr)[2][:,2],vel[u],atol=1.e-6)
    return dict(X=X[ix],sel=sel[ix],total=tot[ix],plx=plx[ix],mass=mg[ix],im0=Y[ix],wide=V[ix],vc=vel[ix],
        sat=oo[ix],cb=cb[ix],logold=old[ix],stage=ratio,predictive=ln[ix],ix=ix),Z,pilot_eff
def geometry(m,p,mix,outer,sat):
    b=len(outer['X'])
    if not sat:return None,np.zeros((b,p.dim))
    total=outer['total'];plx=outer['plx'];mg=outer['mass'];V=outer['wide']
    states=np.stack([snapshot(o,t,m.ref) for o,t in zip(outer['sat'],total)])
    shift=np.zeros((b,p.dim))
    G=guide(p,mix.center)
    for i in range(b):
        y=mix.center.copy();y[6]=mg[i]
        try:pos=observed(p,y,plx[i],total[i],states[i],V[i])
        except (rebound.Encounter,rebound.Escape):continue
        change=flatten(y,pos)-deterministic(p,y)
        shift[i]=G@change
    shift[:,[6,7,10]]=0.
    return states,shift
def draw(rng,p,mix,mass,shift,sat):
    u,l,tag=mix.sample(mass)
    # f and j are sampled conditionally below, not drawn from the mixture.
    u[:,[7,10]]=cube(p,mix.center)[None,[7,10]]
    if sat:
        a=rng.uniform(size=len(mass))<.90
        u[a]+=shift[a]
        l=np.logaddexp(mix.density(u)+np.log(.10),mix.density(u-shift)+np.log(.90))
    use=((u>=0.)&(u<=1.)).all(1)
    return np.array([p.transform(x) for x in u]),l,use
def record(vals,lw,idx):
    y=logsumexp(lw);w=np.exp(lw-y)
    a=np.bincount(idx,weights=w)
    out=dict(ln=y-np.log(len(lw)),n=len(lw),ess=1./(w@w),ess_wide=1./(a@a),highest=max(w),top10=np.sort(w)[-10:].sum())
    for key,x in vals.items():
        ok=w>0.
        assert np.isfinite(x[ok]).all()
        if key.startswith('prob_'):
            out[key]=w@np.nan_to_num(x)
            continue
        b=quant(x[ok],w[ok],[.05,.16,.5,.84,.95])
        for q,z in zip(['05','16','50','84','95'],b):out[key+q]=z
    return out
def run(kind,mode,partrep,sat,repeat=0,b=8192,factor=8):
    t0=time.time();j,part=experiments[mode];h=dy.HOSTS[j];k=9+7*j
    seed=1571331+kinds.index(kind)*100000+mode*10000+partrep*1000+repeat*10+sat
    p=model(kind)
    rng=np.random.default_rng(seed)
    m=dy.Model(K);ph=Photos(m,seed,5)
    retain=getattr(p,'retain',None)
    mix=marginal(p,rng);rv=Pair(p.shared,22,retain)
    outer,Z,eff=firststage(rng,m,p,mix,ph,rv,j,part,partrep,sat,b*factor,b)
    print('outer',eff,len(set(outer['ix'])),round(time.time()-t0,1),flush=True)
    st,shift=geometry(m,p,mix,outer,sat)
    theta,q,ok=draw(rng,p,mix,outer['mass'],shift,sat)
    print('proposal',np.max(abs(shift[:,0]))*p.scale[0],sum(ok),round(time.time()-t0,1),flush=True)
    plx=outer['plx'];tot=outer['total'];V=outer['wide'];trials=np.where(ok)[0]
    rv0=np.zeros((b,7));cm0=np.zeros((b,7));xyz=np.zeros((b,p.nt,2))
    for i in trials:
        try:a,v,g=observed(p,theta[i],plx[i],tot[i],st[i] if sat else None,V[i])
        except (rebound.Encounter,rebound.Escape):ok[i]=False;continue
        xyz[i]=a;rv0[i]=v;cm0[i]=g
    trials=np.where(ok)[0]
    norm0,f,jit=rv.sample(rv0[ok],cm0[ok],rng)
    logrv=np.full(b,-np.inf)
    theta[ok,7]=f;theta[ok,10]=jit;logrv[ok]=norm0
    assert np.all((f>=.30)&(f<=.60))
    labels=['primary','kepler','fixed_phase','scatter','shared0','shared300','common0','phase_only_change']
    log={s:np.full(b,-np.inf) for s in labels}
    det=np.full((b,9),np.nan)
    vc=np.zeros((b,len(tr)));vr=np.zeros_like(vc)
    for i in trials:
        x=theta[i];u=outer['X'][i]
        if sat:
            try:r,v,g=observed(p,x,plx[i],tot[i],st[i],V[i])
            except (rebound.Encounter,rebound.Escape):continue
        else:r,v,g=xyz[i],rv0[i],cm0[i]
        vr[i]=v;vc[i]=g
        cp,rvnew=p.components(x,r,v,g);cp=-.5*cp.sum()
        old=masked_rv(rv0[i],x[7],x[10],cm0[i],p.shared,retain)
        # All B images share a single per-passband light ratio. Average
        # it and the historical unresolved phases, distinct from the CPs.
        ab=ph.base(u[k:],outer['im0'][i])
        a=(ab[0],ab[1]+outer['cb'][i],ab[2])
        img=ph.delta(a,ph.offsets(x,plx[i]))
        fixed=ph.delta(a,ph.offsets(x,plx[i],False))
        large=ph.delta((a[0]+1.5**2*ph.eye,a[1],a[2]),np.zeros((1,20)))
        k0=orbit(x,p.allt,plx[i])
        kc,kr=p.components(x,k0[:p.nt,:2],k0[p.nt:,2],outer['vc'][i]);kc=-.5*kc.sum()
        c=outer['stage'][i]+logrv[i]-old-q[i]-mix.norm
        log['primary'][i]=c+cp+rvnew+img
        log['kepler'][i]=c+kc+kr+img
        log['fixed_phase'][i]=c+cp+rvnew+fixed
        log['scatter'][i]=c+cp+rvnew+large
        log['phase_only_change'][i]=c+cp+kr+img
        for shared in [0,300]:
            log['shared%d'%shared][i]=c+cp+masked_rv(v,x[7],x[10],g,shared,retain)+img
        log['common0'][i]=c+cp+masked_rv(v,x[7],x[10],V[i],p.shared,retain)+img
        det[i]=[img,fixed,cp-kc,rvnew-kr,rvnew-old,np.max(abs(r-k0[:p.nt,:2])),np.ptp(v-k0[p.nt:,2]),np.ptp(g),np.max(abs(r-xyz[i]))]
        if i and i%2048==0:print('draw',i,round(time.time()-t0,1),flush=True)
    vals=dict(total=tot,pair=outer['mass'],f=theta[:,7],innerP=theta[:,0],J=theta[:,10],
              photo=det[:,0],dCP=det[:,2],dRV=det[:,3],corrRV=det[:,4],dpos=det[:,5],
              dvel=det[:,6],rangeRV=det[:,7],f_dpos=det[:,8])
    if sat:
        oo=outer['sat'];P=np.exp(oo[:,0]);qperi=(P/theta[:,0])**(2./3.)*(tot/outer['mass'])**(1./3.)*(1.-oo[:,2])
        mass=tot-outer['mass']
        vals.update(P=P,m=mass,e=oo[:,2],qperi=qperi,prob_under165=P<165.,prob_over1=mass>1.,prob_over2=mass>2.,prob_close=qperi<4.)
    stats=[]
    for name,v in log.items():
        details=record(vals if name=='primary' else {},v,outer['sel'])
        stats.append(dict(kind=kind,mode=mode,sat=sat,j=j,rep=partrep,iteration=repeat,seed=seed,model=name,baseZ=Z,
              n1=b*factor,firstESS=eff,n_unique=len(np.unique(outer['ix'])),inner_reference=mix.norm,seconds=time.time()-t0,**details))
    tag=f'paired_{kind}_{mode}_{partrep}_{sat}_{repeat}'
    saved.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(saved/(tag+'.npz'),**outer,**log,theta=theta,common=vc,relative=vr,info=det)
    write(tag,stats)
    print(tag,*[round(a['ln'],4) for a in stats],round(stats[0]['ess'],3),stats[0]['highest'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':
        exact();pair_exact.check()
    else:run(sys.argv[1],*map(int,sys.argv[2:]))

