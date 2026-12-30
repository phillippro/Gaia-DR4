"""Tests of simultaneous inner motion given the joint larger stellar orbit.

B controls draw physical dark companions. The matched A tests use exactly
the same sky displacement with opposite sign at *all* common times. The
unknown front-back orientation has equal prior probability. Both signs
contribute to a single RV likelihood ratio. No velocities attributed to B
are put in the stellar channel.
"""
from align import *
def sky_ratio(h,z,base,M):
    a=solve(h,z,M)
    check=checks(h,z,a,M)
    return a[:,0]-base[:,0],check
def velocities(q):
    p0,e,phase,L,ci,node,w=q.T
    p=p0*(1.-vf.LB)
    K=L*np.sqrt((1.-ci)*(1.+ci))*T*vf.V*1.e3/p/np.sqrt(1.-e**2)
    return np.c_[p,e,vf.tdb(ll.JD)-p*phase,w,K]
def inner_prediction(d,x):
    return sum(vf.rv(d.t+u*d.exposure,x)*w for u,w in [(-.38729833462,5./18.),(0.,4./9.),(.38729833462,5./18.)])
def fromaligned(id,frame,case,rep,N,rg):
    with np.load(vf.STORE/'aligned'/f'{id}_{frame}_{case}_{rep}.npz')as f:
        l=f['base']+f['keep'][:,0];w=vf.norm(l)
        pos=np.minimum(len(w)-1,np.searchsorted(w.cumsum(),(np.arange(N)+rg.random())/N))
        rg.shuffle(pos)
        v={k:f[k][pos]for k in ['x','jit','z','keep','star','mass']}
    return v,len(np.unique(pos)),1./(w@w)
def run(key,tag,frame,case,band,rep,N):
    start=monotonic();h=build(key,frame)
    d=vf.dataset(key,case)
    seed=vf.nums('triple'+key+frame+case+band+str(rep)+tag)
    rg=np.random.default_rng(seed)
    n=1<<N
    u=qmc.Sobol(12,seed=seed).random_base2(N)
    v,unique,baseess=fromaligned(key,frame,case,rep,n,rg)
    x=v['x'];z=v['z'];ref=v['keep'];star=v['star']
    check0=max(abs(solve(h,z[:5],1)[:,0]-ref[:5,0]));assert check0<1.e-6
    shape=rt.timing('main',rep,n,rg)
    sat,mB=inner(band,shape,u[:,:7],50.)
    # A velocity fit greatly favors nearly face-on configurations under
    # the matched-reflex prior. Mix the isotropic prior with a continuous
    # density in tau=1-|cos i| focused on K of a few m/s. Restore the
    # exact uniform prior in tau in every integrand, including B.
    ls=np.zeros(n)
    if band!='toi':
        edge=T*vf.V*1000.*sat[:,3]/sat[:,0]/(1.-vf.LB)/np.sqrt(1.-sat[:,1]**2)
        tau_ref=.5*(2./edge)**2
        tau0=1.-np.abs(sat[:,4])
        tau=np.where(u[:,9]<.5,tau0,tau_ref*tau0/(1.+tau_ref-tau0))
        sat[:,4]=np.sign(sat[:,4])*(1.-tau)
        ls=-np.log(.5+.5*tau_ref*(1.+tau_ref)/(tau+tau_ref)**2)
        assert np.max(abs(sat[:,4]))<1.
    z[:,9:16]=sat
    B,qb=sky_ratio(h,z,ref,3)
    qv=velocities(sat)
    # Large amplitudes on sub-day periods are sensitive to rounding a
    # T_peri near JD 2458000 to full double-precision Julian dates.
    # Verify the same orbital states with T_peri and times centered
    # before subtraction. Record both versions of this diagnostic.
    abs_check=checkrv(qv[:6],sat[:6])
    dates=np.array([2448400.,2452500.,2455400.,2458000.,2458550.,2460900.])-vf.tdb(ll.JD)
    vcheck=0.
    for row,sig in zip(qv[:6],sat[:6]):
        x0=row.copy();x0[2]=-sig[2]*x0[0]
        vel=check.orbit(dates/(1.-vf.LB),*sig[:3])[1]@check.matrix(sig)[2]*vf.V*1000./(1.-vf.LB)
        vcheck=max(vcheck,np.max(abs(vel-vf.standard(dates,x0))))
    assert vcheck<.00001 and abs_check<.002,(vcheck,abs_check)
    ma=vf.mphys(qv[:,0],qv[:,1],qv[:,4],star,np.sqrt(1.-sat[:,4]**2))[0]
    # Mirror in the sky. z_B=0 on this alternative, while the outer
    # stellar giant is unchanged. The RV sign is averaged over both nodes.
    z[:,16:]=sat;z[:,21]+=np.pi
    diff=max(abs(check.matrix(z[j,16:])[:2]+check.matrix(sat[j])[:2]).max()for j in range(10))
    assert diff<1.e-12
    alt,qa=sky_ratio(h,z,ref,5)
    lr=np.empty(n);amps=np.empty(n)
    b=np.empty(n);a=np.empty(n)
    accuracy=0.
    for s in vf.chunks(x):
        resid=d.v[None,:]-vf.rv(d.t,x[s])
        pred=inner_prediction(d,qv[s])
        L0=d.loglike(resid)
        plus=d.loglike(resid-pred)
        minus=d.loglike(resid+pred)
        lr[s]=np.logaddexp(plus,minus)-np.log(2.)-L0
        if band=='toi':lr[s]=plus-L0
        samples=rt.addition(d.t,d.exposure,shape[s],np.zeros(len(resid)),np.zeros(len(resid)))
        b[s],a[s],_=d.inner(samples,resid,v['jit'][s])
        amps[s]=qv[s,4]
        if s.start==0:
            fine=sum(vf.rv(d.t+g*d.exposure,qv[s][:8])*w for g,w in zip(vf.nodes(12)[0]-.5,np.exp(vf.nodes(12)[1])))
            accuracy=max(abs(fine-pred[:8]).ravel())
    # Independent planet on the star at the observed transit times.
    # Integrate the RV term analytically; sample K for the tiny sky term.
    l0,mu,sd=rt.normalized(b,a,1.)
    K=np.maximum(1.e-9,mu+sd*ndtri(np.clip(1.-ndtr(mu/sd)*u[:,7],1.e-13,1.-1.e-13)))
    pA=transit(shape,K,np.zeros(n),T*u[:,8]);z[:,16:]=pA
    skyT,qt=sky_ratio(h,z,ref,5)
    skyBoth,qboth=sky_ratio(h,z,ref,7)
    # Relative-only short signal at the very same angular amplitude.
    # The brown-dwarf alternative does not produce any stellar RV.
    z[:,9:16]=pA;z[:,14]+=np.pi
    skyMirror,qm=sky_ratio(h,z,ref,3)
    err=max(qa,qb,qt,qboth,qm)
    assert err<2.e-5
    transmass=vf.mphys(shape[:,1],0.,K,star)[0]*rt.EARTH
    info=dict(key=key,frame=frame,rv=case,band=band,rep=rep,N=n,seed=seed,ess_base=baseess,unique=unique,
        velocity=vcheck,qr=err,mirror=diff,original=check0,abs_jd=abs_check,exposure=accuracy,sec=monotonic()-start)
    summary=[];curves=[]
    llr=dict(B=B,A_sky=alt,A_RV=lr,A_total=alt+lr,T_RV=l0,T_sky=skyT,T=l0+skyT,T_mirror=skyMirror,
            TB=l0+skyBoth,TB_sky=skyBoth)
    for nm in ('B','A_sky','A_total','A_RV','TB','TB_sky'):
        llr[nm]+=0. if band=='toi' else ls-vf.logmean(ls)
    # For a fixed transit the matched 50 MJ source reflex can imply an
    # arbitrarily poor stellar fit. Do not report that extrapolated tail.
    if band=='toi':
        del llr['A_total'],llr['A_RV']
    global0={k:vf.logmean(l)for k,l in llr.items()}
    for lab,L in llr.items():
        w=vf.norm(L)
        row=dict(**info,term=lab,logz=global0[lab],ess=1./(w@w),peak=max(w),half=abs(vf.logmean(L[:n//2])-vf.logmean(L[n//2:])),
              TB_T=global0['TB']-global0['T'],B_A=global0['B']-global0.get('A_total',np.nan),isotropic_check=vf.logmean(ls),T_vs_mirror=global0['T']-global0['T_mirror'])
        for nm,d0 in dict(mG=v['mass'],Ktransit=K,Earth=transmass,msat=mB,m_A=ma,alpha=sat[:,3]*ref[:,1],period=qv[:,0],
                         K=amps,T_uas=pA[:,3]*ref[:,1]*1.e3).items():vf.qstats(row,nm,d0,w)
        summary.append(row)
        if lab not in ('A_total','A_sky','B','TB'):continue
        edges=[.05,.1,.25,.5,1.,2.,3.,5.01]if band!='large'else [1.,2.,3.,5.,7.,10.,13.01]
        for lo,hi in zip(edges,edges[1:]):
            mask=(mB>=lo)&(mB<hi)
            if not mask.any():continue
            d0=L[mask]
            uu=vf.norm(d0)
            sub=dict(key=key,frame=frame,rv=case,band=band,rep=rep,term=lab,lo=lo,hi=hi,N=mask.sum(),logz=vf.logmean(d0)-vf.logmean(ls[mask])+vf.logmean(ls),ess=1./(uu@uu),peak=max(uu))
            if lab=='TB':sub['logz']-=global0['T']
            curves.append(sub)
    F=vf.OUT/tag;F.mkdir(exist_ok=True,parents=True)
    name=f'{key}_{frame}_{case}_{band}_{rep}.csv'
    vf.save(F/('hyp_'+name),summary);vf.save(F/('bins_'+name),curves)
    print(name,{k:round(v,5)for k,v in global0.items()},'B-A',row['B_A'],'TB/T',row['TB_T'],min(r['ess']for r in summary),
         accuracy,err,monotonic()-start,flush=True)
if __name__=='__main__':
    key,tag,configs,power=sys.argv[1:5];conf=configs.split(',')
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    rep,j=divmod(i,len(conf))
    if len(sys.argv)>5:rep+=int(sys.argv[5])
    run(key,tag,*conf[j].split('/'),rep,int(power))

