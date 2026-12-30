"""Same sky ellipse or two independent orbits, with no required
long-period velocity planet. This version integrates the unknown time
of the integer-JD SOPHIE visits. No catalogue NSS prior is applied.
"""
from multi14 import *
from rvhosts import starmass
from scipy.ndimage import gaussian_filter1d
def null(h,u):
    lo=grid_noise(h,None,96)[0]
    z0,t,w=grid_noise(h,None,144)
    # Use the product quadrature weights of the exact zero-signal sky.
    # Allocate the Sobol coordinates through the joint CDF, not independent
    # marginal CDFs. All signal likelihoods divide out their paired null.
    n=len(t)
    j=np.searchsorted(w.ravel().cumsum(),u).clip(0,n*n-1)
    z=np.zeros((len(u),23));z[:,2]=z[:,9]=1.
    z[:,:2]=.006*np.exp(9.*np.c_[t[j//n],t[j%n]])
    ref=solve(h,z,0)
    qr=checks(h,z,ref,0)
    return z,ref,z0,abs(z0-lo),qr
def period(key,case,band,u):
    lo,hi=(10.,300.)if band=='wide'else(.5,40.)
    with np.load(vf.STORE/'scan'/f'curve_{key}_{case}.npz')as a:
        f=a['f'];z=a['z'];jit=a['jit']
    start=1./hi;end=1./lo
    assert f[0]<=start and f[-1]>=end
    n=int(np.ceil((end-start)/np.diff(f).mean()))
    g=np.linspace(start,end,n+1);dt=(end-start)/n
    prior=np.diff(np.log(g))/np.log(hi/lo)
    w=prior*np.exp(.58*np.interp((g[1:]+g[:-1])*.5,f,z))
    W=gaussian_filter1d(w,1.7)
    V=gaussian_filter1d(w,8.)
    w=.48*prior+.32*W/W.sum()+.20*V/V.sum()
    cum=np.cumsum(w);cum[-1]=1.
    ix=np.searchsorted(cum,u)
    h=g[ix+1]-dt*(cum[ix]-u)/w[ix]
    return 1./h,np.log(dt/(np.log(hi/lo)*w[ix]*h)),jit
def shift_dates(d,rg,n,jd):
    use=np.array([r.get('timing','')=='JD_day'for r in d.rows])
    t=np.broadcast_to(d.t,(n,d.n)).copy()
    if jd=='random'and use.any():
        t[:,use]+=rg.uniform(-.5,.5,size=(n,sum(use)))
    v=d.v-(t-d.t)*d.acc/vf.Y
    return t,v
def calc(key,case,frame,band,jd,power,rep,tag):
    start=monotonic()
    h=build(key,frame);d=vf.dataset(key,case)
    assert float(systems[key]['fiducial_B_jupiter'])==50.
    seed=vf.nums(f'solosky3{key}_{case}_{frame}_{band}_{jd}_{rep}_{power}_{tag}')
    n=1<<power
    rg=np.random.default_rng(seed)
    u=qmc.Sobol(27,seed=seed).random_base2(power)
    z,ref,z0,dz,qr=null(h,u[:,0])
    ms=starmass(key,u[:,1])
    ps,wP,jit=period(key,case,band,u[:,2])
    e=.7*u[:,3];phase=u[:,4]-.5
    m0,wm=masslaw(u[:,5:7],band)
    a=np.cbrt((50.+m0)/J*(ps/vf.Y)**2)
    ell=a*m0/(50.+m0);edge=T*vf.V*1000.*ell/ps/np.sqrt(1.-e**2)
    values=np.empty((7,n))
    err=0.;rvref=0.
    t0=d.t
    for s in vf.chunks(ps,1024):
        d.t=t0;t,v=shift_dates(d,rg,len(ps[s]),jd)
        d.t=t
        X,Y1=signal(d,np.c_[ps[s],e[s],phase[s]])
        d.t=t0
        values[:6,s]=coeff(d,v,X,Y1,np.broadcast_to(jit,(len(t),d.nj)),edge[s],u[s,7:19])
        kx,ky=values[:2,s]
        pred=kx[:,None]*X+ky[:,None]*Y1
        ll=d.loglike(v-pred)
        values[6,s]=ll-d.loglike(v)
        if not s.start:
            ex,er,qerr=d.loglike(v[:6]-pred[:6],check=True)
            rvref=er
            spec=np.c_[ps[s],e[s],vf.tdb(llJD)-ps[s]*phase[s],np.arctan2(ky,kx),np.hypot(kx,ky)]
            d.t=t[:8];err=np.max(abs(inner_prediction(d,spec[:8])-pred[:8]));d.t=t0
    assert rvref<1.e-6 and err<1.e-5,(rvref,err)
    kx,ky,wp,wq,ci,kz,rvval=values
    K=np.hypot(kx,ky);omega=np.arctan2(ky,kx);node=T*u[:,19]
    emax=np.clip(1.-.006/np.cbrt(ms*(ps/vf.Y)**2),.001,.7)
    bmax=np.clip(1.-3.*.000477895/a,.001,.7)
    wa=wp+wP+np.where(e<emax,np.log(.7/emax),-np.inf)
    wm=wm+wP+wq+np.where(e<bmax,np.log(.7/bmax),-np.inf)
    par=np.c_[ps/(1.-vf.LB),e,phase,ell,ci,node,omega]
    sat,mB=inner(band,None,u[:,20:27],50.)
    z[:,9:16]=sat;z[:,16:]=sat;z[:,21]+=np.pi
    # Confirm the sky identity at common times, both coordinates.
    parity=max(abs(check.matrix(z[j,16:])[:2]+check.matrix(sat[j])[:2]).max()for j in range(12))
    assert parity<1.e-10
    B,q=sky_ratio(h,z,ref,2)
    S,q1=sky_ratio(h,z,ref,4)
    z[:,14]+=np.pi;z[:,21]-=np.pi
    B1,q2=sky_ratio(h,z,ref,2)
    S1,q3=sky_ratio(h,z,ref,4)
    direct=np.logaddexp(B,B1)-np.log(2.)
    sky_only=np.logaddexp(S,S1)-np.log(2.)
    ok=np.flatnonzero(np.isfinite(wm))
    z[:,16:]=par
    # The node is uniform so rotating it by pi for the same signed
    # apparent reflex is an exact change of coordinates.
    link=np.zeros(n)
    link[ok],q4=sky_ratio(h,z[ok],ref[ok],4)
    speed=np.hypot(K,kz);mp,axis=vf.mphys(ps,e,K,ms,K/speed)
    par[:,3]=axis;par[:,4]=kz/speed
    z[:,16:]=par
    star,q5=sky_ratio(h,z,ref,4)
    both,q6=sky_ratio(h,z,ref,6)
    z[:,14]-=np.pi
    both1,q7=sky_ratio(h,z,ref,6)
    qr=max(qr,q,q1,q2,q3,q4,q5,q6,q7)
    assert qr<2.e-5,qr
    bmean=np.logaddexp(both,both1)-np.log(2.)
    terms=dict(B=direct,mirror_sky=sky_only,mirror=wm+rvval+link,mirror_rv=wm+rvval,
                   mirror_prior=wm,A=wa+rvval+star,A_rv=wa+rvval,A_prior=wa,AB=wa+rvval+bmean)
    head=dict(key=key,model=case,frame=frame,band=band,timing=jd,rep=rep,seed=seed,N=n,
        nA=sum(h.data[:h.nGaia,7]==0.),nB=sum(h.data[:h.nGaia,7]==1.),nH=h.ng-h.nGaia,nRV=d.n,
        null_sky=z0,rule_sky=dz,rvcheck=rvref,rv_rule=qerr,velocity=err,qr=qr,parity=parity,sec=monotonic()-start)
    def row(name,L):
        w=vf.norm(L)
        r=dict(**head,term=name,logz=vf.logmean(L),ess=1./(w@w),peak=max(w),split=abs(vf.logmean(L[n//2:])-vf.logmean(L[:n//2])))
        if name in ('B','mirror_sky'):
            param=(sat[:,0]*(1.-vf.LB),sat[:,1],velocities(sat)[:,4],mB,sat[:,3])
        else:param=(ps,e,K,m0 if name.startswith('mirror')else mp,ell if name.startswith('mirror')else axis)
        for lab,x in zip(('p','e','K','scale_mass','alpha'),param):
            vf.qstats(r,lab,x*ref[:,1] if lab=='alpha'else x,w)
        for lab,x in [('jA',z[:,0]),('jB',z[:,1]),('pi',ref[:,1]),('mB',mB)]:vf.qstats(r,lab,x,w)
        return r
    folder=vf.OUT/tag;folder.mkdir(exist_ok=True,parents=True)
    fn=f'{key}_{case}_{frame}_{band}_{jd}_{rep}.csv'
    stats=[row(k,v)for k,v in terms.items()]
    vf.save(folder/('scores_'+fn),stats)
    top=[]
    for lab in ('mirror','A'):
        wt=vf.norm(terms[lab])
        for j in np.argsort(-wt)[:10]:top.append(dict(**head,term=lab,p=ps[j],e=e[j],K=K[j],wt=wt[j],rv=rvval[j],phase=phase[j]))
    vf.save(folder/('top_'+fn),top)
    cells=[]
    for lo,hi in zip([.05,.15,.50,1.,2.,3.],[.15,.50,1.,2.,3.,5.]):
        use=(mB>=lo)&(mB<hi)
        W=vf.norm(terms['A'][use]);T1=vf.norm(terms['AB'][use])
        cells.append(dict(**head,lo=lo,hi=hi,draws=sum(use),B=vf.logmean(direct[use]),AB_A=vf.logmean(terms['AB'][use])-vf.logmean(terms['A'][use]),
                          ess=min(1./(W@W),1./(T1@T1))))
    vf.save(folder/('bins_'+fn),cells)
    print(fn,[(r['term'],round(r['logz'],4),round(r['ess']),round(r['peak'],3))for r in stats],qr,dz,err,monotonic()-start,flush=True)
llJD=ll.JD
if __name__=='__main__':
    tag,conf,power=sys.argv[1:4]
    c=conf.split(',');i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));rep,j=divmod(i,len(c))
    calc(*c[j].split('/'),int(power),rep,tag)

