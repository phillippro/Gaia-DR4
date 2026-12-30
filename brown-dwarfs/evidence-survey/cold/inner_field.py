"""Residual motion conditional on a joint stellar orbit in each field.

No orbit or jitter is frozen. The matched A copy has exactly the same
relative astrometry as motion on B. A second calculation adds a separate
planet with its own prior on A, then tests a satellite at the same time.
"""
from attach14 import *
def anchor(key,frame,case,rep,n,rg):
    path=vf.STORE/'bright'/f'{key}_{frame}_{case}_{rep}.npz'
    with np.load(path)as a:
        w=vf.norm(a['base']+a['keep'][:,0])
        sel=np.minimum(len(w)-1,np.searchsorted(w.cumsum(),(np.arange(n)+rg.random())/n))
        rg.shuffle(sel)
        return {k:a[k][sel]for k in ('z','x','jit','star','keep','mass')},len(np.unique(sel)),1./(w@w)
def planet(u,x,m,ms,wide):
    # Additional stellar planet. For circumbinary candidates the central
    # mass includes the inner companion. Fivefold apsis spacing is an
    # isolated sensitivity screen, not a sufficient stability criterion.
    p=10.*30.**u[:,0] if wide else .5*80.**u[:,0]
    mp=.02*(13./.02)**u[:,1]
    inside=p<x[:,0]
    M=ms+np.where(inside,0.,m/J)
    axis=np.cbrt((M+mp/J)*(p/vf.Y)**2)
    e=u[:,2]*np.clip(1.-.006/axis,0.,.70)
    a0=np.cbrt((ms+m/J)*(x[:,0]/vf.Y)**2)
    screen=np.where(inside,5.*axis*(1.+e)<a0*(1.-x[:,1]),5.*a0*(1.+x[:,1])<axis*(1.-e))
    offset=axis*mp/(J*M+mp)
    return np.c_[p/(1.-vf.LB),e,u[:,3]-.5,offset,u[:,4]*2.-1.,T*u[:,5],T*u[:,6]],mp,screen
def evaluate(key,frame,band,rep,power,tag,case='base',factor=1.):
    start=monotonic()
    h=build(key,frame);d=vf.dataset(key,case)
    n=1<<power
    seed=vf.nums('field_B_'+key+frame+case+band+str(rep)+'_'+str(factor)+tag)
    rg=np.random.default_rng(seed)
    a,unique,ess0=anchor(key,frame,case,rep,n,rg)
    x=a['x'];z=a['z'];ref=a['keep'];ms=a['star']
    test=max(abs(solve(h,z[:8],1)[:,0]-ref[:8,0]));assert test<1.e-5
    u=qmc.Sobol(14,seed=seed).random_base2(power)
    m0=75. if key=='w02'else float(systems[key]['fiducial_B_jupiter'])
    sat,mB=inner(band,None,u[:,:7],m0)
    sat[:,3]*=factor
    extra,mA,admit=planet(u[:,7:],x,a['mass'],ms,band=='wide')
    r1=velocities(sat);r2=velocities(extra)
    vel=max(checkrv(r1[:8],sat[:8]),checkrv(r2[:8],extra[:8]))
    assert vel<.0008,vel
    qmatch=vf.mphys(r1[:,0],r1[:,1],r1[:,4],ms+(r1[:,0]>x[:,0])*a['mass']/J,np.sqrt(1.-sat[:,4]**2))[0]
    # Each comparison references the same likelihood at the same nuisance
    # draw. Explicitly average both ambiguous RV signs for the copied sky.
    mr=np.empty(n);pr=np.empty(n)
    for i in vf.chunks(x):
        r=d.v-vf.rv(d.t,x[i]);v=d.loglike(r)
        def av(sh):
            return np.logaddexp(d.loglike(r-sh),d.loglike(r+sh))-v-np.log(2.)
        mr[i]=av(inner_prediction(d,r1[i]));pr[i]=av(inner_prediction(d,r2[i]))
    z[:,9:16]=sat;z[:,16:]=sat;z[:,21]+=np.pi
    parity=max(abs(check.matrix(z[j,16:])[:2]+check.matrix(sat[j])[:2]).max() for j in range(10))
    assert parity<1.e-11
    # Explicit antithetic pairs for the node further reduce uncertainty
    # in the small conditional difference B versus no satellite.
    direct,qr=sky_ratio(h,z,ref,3)
    mirror,qm=sky_ratio(h,z,ref,5)
    z[:,14]+=np.pi;z[:,21]-=np.pi
    opposite,qo=sky_ratio(h,z,ref,3)
    mirror2,qm2=sky_ratio(h,z,ref,5)
    B=np.logaddexp(direct,opposite)-np.log(2.)
    A=np.logaddexp(mirror,mirror2)-np.log(2.)
    z[:,16:]=extra
    star,q1=sky_ratio(h,z,ref,5)
    both,q2=sky_ratio(h,z,ref,7)
    z[:,14]-=np.pi
    both2,q3=sky_ratio(h,z,ref,7)
    AB=np.logaddexp(both,both2)-np.log(2.)
    qr=max(qr,qm,qo,qm2,q1,q2,q3)
    assert qr<2.e-5,qr
    terms=dict(B=B,mirror_sky=A,mirror_rv=mr,mirror=mr+A,planet_rv=pr,planet=pr+star,both=pr+AB)
    if sum(admit)>250 and band!='large':
        terms['planet_screen']=np.where(admit,pr+star,-np.inf)
        terms['both_screen']=np.where(admit,pr+AB,-np.inf)
    info=dict(key=key,frame=frame,rv=case,band=band,scaleB=m0,light=factor,N=n,seed=seed,rep=rep,base_ess=ess0,unique=unique,
        nA=sum(h.data[:h.nGaia,7]==0.),nB=sum(h.data[:h.nGaia,7]==1.),nH=h.ng-h.nGaia,nRV=d.n,test=test,qr=qr,parity=parity,velocity=vel,screen=admit.mean(),sec=monotonic()-start)
    summary=[];out=[]
    for name,l in terms.items():
        den=admit.mean()if name.endswith('screen')else 1.
        weights=vf.norm(l)
        s=dict(**info,term=name,logz=vf.logmean(l)-np.log(den),ess=1./(weights@weights),peak=weights.max(),halves=abs(vf.logmean(l[:n//2])-vf.logmean(l[n//2:])))
        for k,v in [('P_B',r1[:,0]),('B_m',mB),('alpha_B',sat[:,3]*ref[:,1]),('K_match',r1[:,4]),('M_match',qmatch),('P_A',r2[:,0]),('A_m',mA),('K_A',r2[:,4]),('alpha_A',extra[:,3]*ref[:,1])]:
            vf.qstats(s,k,v,weights)
        if name not in ('B','mirror_sky') and not name.startswith('mirror'):s.update(stable=weights@admit)
        else:s.update(stable='')
        summary.append(s)
    edges=np.array([.001,.003,.01,.02,.04,.06,.10])*m0 if band!='large'else np.array([1.,2.,3.,5.,7.,10.,13.])
    for lo,hi in zip(edges,edges[1:]):
        mask=(mB>=lo)&(mB<hi)
        l=terms['planet'][mask];w1=vf.norm(l)
        w2=vf.norm(terms['both'][mask])
        out.append(dict(key=key,frame=frame,rv=case,band=band,scaleB=m0,light=factor,rep=rep,N=mask.sum(),low=lo,high=hi,
                B=vf.logmean(B[mask]),AB_A=vf.logmean(terms['both'][mask])-vf.logmean(l),ess0=1./(w1@w1),ess1=1./(w2@w2)))
    save=vf.OUT/tag;save.mkdir(parents=True,exist_ok=True)
    fn=f'{key}_{frame}_{case}_{band}_{int(factor*100)}_{rep}.csv'
    vf.save(save/('cells_'+fn),out)
    vf.save(save/('score_'+fn),summary)
    print(fn,[(r['term'],round(r['logz'],4),round(r['ess'],1),round(r['peak'],3))for r in summary],qr,vel,monotonic()-start,flush=True)
if __name__=='__main__':
    tag,config,power=sys.argv[1:4]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));c=config.split(',');rep,j=divmod(i,len(c))
    key,frame,band,light=c[j].split('/')
    evaluate(key,frame,band,rep,int(power),tag,factor=float(light))

