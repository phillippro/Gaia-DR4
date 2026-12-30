"""Joint normalized importance calculation of blind short-period models.

One velocity law places the same angular wobble on A as on a 50-MJ
companion. The other is a separate physical orbit with unknown radial
amplitude. Both receive their own linked astrometric signal. The latter
can also occur together with an independent motion on B.
"""
from match14 import *
from scipy.special import logsumexp
def freq(d,case,band,u):
    # Sampling grid, not a discrete period prior. The returned density
    # is exact within every cell. Include the exploration peaks.
    lo,hi=(10.,300.) if band=='wide' else (.5,40.)
    B=np.ptp(d.t)
    with np.load(vf.STORE/'scan'/f'curve_w14_{case}.npz')as t:
        x=t['f'];s=t['z']
    f=np.linspace(1./hi,1./lo,int(np.ceil(B*8.*(1./lo-1./hi)))+1)
    h=f[1]-f[0];v=.5*(f[:-1]+f[1:])
    plog=np.diff(np.log(f))/np.log(hi/lo)
    a=plog*np.exp(.56*np.interp(v,x,s))
    b=gaussian_filter1d(a,1.9);c=gaussian_filter1d(a,14.)
    q=.32*plog+.49*b/b.sum()+.19*c/c.sum()
    proposal=[(41.583,.40,9.),(41.12,.07,4.),(76.5,.08,3.),(73.,.18,2.),(37.21,.27,2.5),
              (38.18,.16,2.),(26.50,.17,2.),(15.135,.14,6.),(6.2044,.17,4.5),(1.024,.16,1.)]
    base=[];peaks=[];m=[]
    for p0,width,w in proposal:
        if lo<p0<hi:
            kernel=np.exp(-.5*((v-1./p0)*B/width)**2)
            base.append(w*kernel/kernel.sum());peaks.append(p0);m.append(width)
    joint=np.stack(base);q=.51*q+.49*joint.sum(0)/joint.sum()
    assert abs(q.sum()-1.)<1.e-9
    C=np.cumsum(q);C[-1]=1.
    j=np.searchsorted(C,u)
    actual=f[j+1]-h*(C[j]-u)/q[j]
    tag=np.full(len(j),-1,int)
    for k,(p0,a)in enumerate(zip(peaks,m)):
        tag[abs(actual-1./p0)*B<a*2.5]=k
    return 1./actual,np.log(h/np.log(hi/lo))-np.log(actual*q[j]),tag,peaks
def phase_proposal(d,p,ix,peaks,v,u):
    # Build pilot densities for e and phase at each harmonic. The mapping
    # from continuous frequency to a pilot is deterministic. At least 40%
    # of the conditional law remains uniform.
    a=np.stack([u[:,0]*.7,u[:,1]-.5],axis=1)
    logratio=np.zeros(len(u))
    ne,nf=14,56
    xx=np.array(np.meshgrid((np.arange(ne)+.5)*.7/ne,(np.arange(nf)+.5)/nf-.5,indexing='ij')).reshape(2,-1).T
    jit=np.broadcast_to(np.median(v['jit'],axis=0),(len(xx),v['jit'].shape[1]))
    mu=np.median(vf.rv(d.t,v['x'][:200]),axis=0)
    # Use center frequency of each small bin to adapt to fast phase shear.
    for k,peak in enumerate(peaks):
        group=np.flatnonzero(ix==k)
        ids=np.rint((1./p[group]-1./peak)*np.ptp(d.t)*5.).astype(int)
        for code in np.unique(ids):
            sel=group[ids==code];f0=1./peak+code/(5.*np.ptp(d.t))
            S=np.c_[np.full(len(xx),1./f0),xx]
            X,Y=signal(d,S)
            R=np.broadcast_to(d.v-mu,X.shape)
            F,H,_=d.inner(X,R,jit);G,K,_=d.inner(Y,R,jit);g=d.inner(X,Y,jit)[0]
            D=(H+.04)*(K+.04)-g*g
            l=.5*(F*F*(K+.04)+G*G*(H+.04)-2.*F*G*g)/D
            q=vf.norm(.87*l-.5*np.log(D))
            prob=.4/len(l)+.6*q
            cum=np.cumsum(prob);cum[-1]=1.
            j=np.searchsorted(cum,u[sel,0])
            d1=1.-(cum[j]-u[sel,0])/prob[j]
            a[sel,0]=.7*(j//nf+d1)/ne
            a[sel,1]=(j%nf+u[sel,1])/nf-.5
            logratio[sel]=-np.log(prob[j]*len(l))
    return a[:,0],a[:,1],logratio
def coeff(d,r,X,Y,jit,edge,u):
    # Evaluate both normalized prior densities at one proposal.
    F,H,_=d.inner(X,r,jit);G,J2,_=d.inner(Y,r,jit)
    R=d.inner(X,Y,jit)[0]
    A=np.sqrt(H+.08);B=R/A;D=np.sqrt(J2+.08-B**2)
    h=F/A;k=(G-h*B)/D
    scale=np.where(u[:,1]<.72,1.,2.7)
    rho=scale*np.sqrt(6.*np.expm1(-np.log(u[:,2])/3.))
    phi=T*u[:,3]
    y=(k+rho*np.sin(phi))/D;x=(h+rho*np.cos(phi)-B*y)/A
    # A prior uniform in log scale [0.2,20] and three independent
    # Gaussian components. Two components are resolved by velocities.
    a0,b0=.20,20.
    scale=a0*(b0/a0)**u[:,4]
    take=u[:,0]<.12
    x=np.where(take,ndtri(u[:,5])*scale,x)
    y=np.where(take,ndtri(u[:,6])*scale,y)
    mt=(u[:,0]>=.12)&(u[:,0]<.145)
    speed=2.*np.sqrt(u[:,7]*(1.-u[:,7]))*edge
    x=np.where(mt,speed*np.cos(T*u[:,8]),x)
    y=np.where(mt,speed*np.sin(T*u[:,8]),y)
    q=x*x+y*y
    ci=np.sqrt(np.maximum(1.e-30,1.-q/edge**2))
    prior_m=np.where(q<edge**2,-np.log(T*edge**2*ci),-np.inf)
    zlo=.5*q/b0**2;zspan=.5*q*(1./a0**2-1./b0**2)
    norm=-np.expm1(-zspan)
    prior_l=-zlo+np.log(norm)-np.log(T*np.log(b0/a0)*q)
    rr=(A*x+B*y-h)**2+(D*y-k)**2
    def student(s):return np.log(A*D/T/s**2)-4.*np.log1p(rr/(6.*s**2))
    den=np.logaddexp(np.log(.12)+prior_l,np.log(.025)+prior_m)
    den=np.logaddexp(den,np.log(.855)+np.logaddexp(np.log(.72)+student(1.),np.log(.28)+student(2.7)))
    # Draw the scale conditionally using the truncated exponential
    # in q/(2 sigma^2), then the third Gaussian, with both signs.
    sigma=np.sqrt(q/(2.*(zlo-np.log1p(-norm*u[:,9]))))
    assert sigma.min()>=a0-1.e-8 and sigma.max()<=b0+1.e-8
    t=sigma*ndtri(u[:,10])
    return x,y,prior_l-den,prior_m-den,ci*np.where(u[:,11]<.5,-1.,1.),t
def run(case,band,m,rep,tag):
    start=monotonic()
    key='w14';frame='orbitacc'
    h=build(key,frame);d=vf.dataset(key,case)
    n=1<<m;seed=vf.nums('multiV1'+case+band+tag+str(rep))
    rg=np.random.default_rng(seed);u=qmc.Sobol(26,seed=seed).random_base2(m)
    v,unique,baseess=fromaligned(key,frame,case,rep,n,rg)
    x=v['x'];z=v['z'];ref=v['keep'];ms=v['star']
    p,r0,t,peaks=freq(d,case,band,u[:,0])
    e,f,r1=phase_proposal(d,p,t,peaks,v,u[:,1:3])
    mB,r2=masslaw(u[:,3:5],band)
    rel=np.cbrt((50.+mB)/J*(p/vf.Y)**2)
    L=rel*mB/(50.+mB)
    edge=T*vf.V*1.e3*L/p/np.sqrt(1.-e**2)
    c=np.c_[p,e,f]
    vals=np.empty((7,n));err=0.
    for i in vf.chunks(x,1024):
        r=d.v-vf.rv(d.t,x[i]);X,Y=signal(d,c[i])
        vals[:6,i]=coeff(d,r,X,Y,v['jit'][i],edge[i],u[i,5:17])
        kx,ky=vals[:2,i]
        shift=kx[:,None]*X+ky[:,None]*Y
        vals[6,i]=d.loglike(r-shift)-d.loglike(r)
        if not i.start:
            spec=np.c_[p[i],e[i],vf.tdb(ll.JD)-p[i]*f[i],np.arctan2(ky,kx),np.hypot(kx,ky)]
            err=np.max(abs(shift[:8]-inner_prediction(d,spec[:8])))
    kx,ky,wfree,wmatch,ci,kz,dyn=vals
    K=np.hypot(kx,ky);w=np.arctan2(ky,kx);n0=T*u[:,17]
    maxe=np.clip(1.-.006/np.cbrt(ms*(p/vf.Y)**2),.001,.70)
    bmax=np.clip(1.-3.*.000477895/rel,.001,.70)
    wf=r0+r1+wfree+np.where(e<maxe,np.log(.70/maxe),-np.inf)
    wm=r0+r1+r2+wmatch+np.where(e<bmax,np.log(.70/bmax),-np.inf)
    good=np.flatnonzero(np.isfinite(wm))
    par=np.c_[p/(1.-vf.LB),e,f,L,ci,n0,w]
    z[:,16:]=par
    link=np.zeros(n)
    link[good],qr=sky_ratio(h,z[good],ref[good],5)
    LM=wm+dyn+link
    assert err<2.e-6 and qr<2.e-5,(err,qr)
    # For the high satellite mass test use exactly the same matched
    # prior but no extra free planet (covered by the main short run).
    terms=dict(match=LM,match_rv=wm+dyn,match_prior=wm)
    if band!='large':
        speed=np.hypot(K,kz)
        mA,A=vf.mphys(p,e,K,ms,K/speed)
        par[:,3]=A;par[:,4]=kz/speed
        z[:,16:]=par
        sky,er=sky_ratio(h,z,ref,5)
        sat,mass=inner(band,None,u[:,18:25],50.)
        z[:,9:16]=sat
        full,er1=sky_ratio(h,z,ref,7)
        z[:,14]+=np.pi
        twin,er2=sky_ratio(h,z,ref,7)
        qr=max(qr,er,er1,er2)
        assert qr<2.e-5
        terms.update(A=wf+dyn+sky,A_rv=wf+dyn,A_prior=wf,AB=wf+dyn+np.logaddexp(full,twin)-np.log(2.))
    info=dict(key=key,case=case,frame=frame,band=band,rep=rep,N=n,seed=seed,ess_base=baseess,unique=unique,velocity=err,qr=qr,t=monotonic()-start)
    summary=[];modes=[]
    for label,s in terms.items():
        prob=vf.norm(s)
        q=dict(**info,term=label,logz=vf.logmean(s),ess=1./(prob@prob),peak=prob.max(),split=abs(vf.logmean(s[n//2:])-vf.logmean(s[:n//2])))
        for name,param in [('P',p),('K',K),('e',e),('m',mB if label.startswith('match')else mA)]:
            vf.qstats(q,name,param,prob)
        for h0 in peaks:q['near_'+str(h0)]=np.sum(prob[abs(1./p-1./h0)<2./np.ptp(d.t)])
        if label in ('match','A'):
            for j in np.argsort(-prob)[:10]:
                modes.append(dict(**info,term=label,p=p[j],e=e[j],phase=f[j],K=K[j],weight=prob[j],dyn=dyn[j]))
        summary.append(q)
    folder=vf.OUT/tag;folder.mkdir(exist_ok=True,parents=True)
    fn=f'{key}_{case}_{band}_{rep}.csv'
    vf.save(folder/('score_'+fn),summary);vf.save(folder/('top_'+fn),modes)
    print(fn,[f"{r['term']} {r['logz']:.5f} {r['ess']:.0f} {r['peak']:.4f}"for r in summary],qr,err,monotonic()-start,flush=True)
if __name__=='__main__':
    tag,config,power=sys.argv[1:4]
    c=config.split(',');i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'));rep,j=divmod(i,len(c))
    run(*c[j].split('/'),int(power),rep,tag)

