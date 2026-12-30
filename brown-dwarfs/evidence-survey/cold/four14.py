"""Independent star and satellite as well as exactly mirrored alternatives.

The outer planet on A is shared in all hypotheses. A second A orbit has
a prior on edge-on velocity instead of a matched satellite prior. The two
measured K coefficients can be integrated analytically. Conditional draws
from this very same integral supply the linked sky signal. The additional
B orbit is independent, including its period, orientation and mass.
"""
from match14 import *
def coefficients(d,res,a,b,jit,sd,v):
    F,H,_=d.inner(a,res,jit)
    G,J1,_=d.inner(b,res,jit)
    R=d.inner(a,b,jit)[0]
    A=np.sqrt(H+1./sd**2);B=R/A;D=np.sqrt(J1+1./sd**2-B**2)
    h=F/A;k=(G-h*B)/D
    lr=.5*(h*h+k*k)-np.log(A*D*sd*sd)
    y=(v[:,1]+k)/D;x=(v[:,0]+h-B*y)/A
    # The unused third coefficient is independent, so inclination is
    # distributed isotropically before observing velocities.
    t=sd*v[:,2]
    K=np.hypot(x,y);edge=np.hypot(t,K)
    w=np.arctan2(y,x);ci=t/edge
    assert np.all(np.isfinite(lr))
    return lr,K,w,ci,edge
def run(key,case,frame,band,power,rep,out):
    start=monotonic()
    d=vf.dataset(key,case);h=build(key,frame)
    seed=vf.nums('independent_A_and_B_'+case+frame+band+str(rep)+out)
    n=1<<power;rg=np.random.default_rng(seed)
    u=qmc.Sobol(16,seed=seed).random_base2(power)
    v,unique,baseess=fromaligned(key,frame,case,rep,n,rg)
    z=v['z'];x=v['x'];ref=v['keep']
    p,wt=periods(case,key,band,u[:,0],True)
    # A companion population. The lower pericentre bound is .006 AU.
    rel=np.cbrt(v['star']*(p/Y)**2)
    e=u[:,1]*np.clip(1.-.006/rel,0.,.70)
    phase=u[:,2]-.5
    logscale=u[:,3]
    sd=.20*100.**logscale
    orient=T*u[:,4];t=ndtri(u[:,5:8])
    sat,mB=inner(band,None,u[:,8:15],50.)
    Lk=np.empty(n);K=Lk.copy();w=Lk.copy();ci=Lk.copy();edge=Lk.copy()
    sig=np.c_[p,e,phase]
    refcheck=0.
    for j in vf.chunks(x,1024):
        res=d.v[None,:]-vf.rv(d.t,x[j])
        a,b=signal(d,sig[j])
        Lk[j],K[j],w[j],ci[j],edge[j]=coefficients(d,res,a,b,v['jit'][j],sd[j],t[j])
        if not j.start:
            for i in range(5):
                C=block_diag(*[g.C+v['jit'][i,k]**2*g.R for k,g in enumerate(d.groups)])
                X=np.column_stack([np.array([r['site']==k for r in d.rows])for k in d.sites])
                U=np.c_[a[i],b[i]]*sd[i]
                def direct(c):
                    Q=solve_triangular(np.linalg.cholesky(c),np.c_[X,res[i]],lower=True)
                    q,r=np.linalg.qr(Q[:,:-1])
                    y=Q[:,-1]-q@(q.T@Q[:,-1])
                    return -.5*(np.linalg.slogdet(c)[1]+y@y)-np.log(abs(r.diagonal())).sum()
                refcheck=max(refcheck,abs(direct(C+U@U.T)-direct(C)-Lk[i]))
    assert refcheck<1.e-5,refcheck
    axis=edge*p*np.sqrt((1.-e)*(1.+e))/(T*vf.V*1.e3)
    m,aa=vf.mphys(p,e,K,v['star'],K/edge)
    assert np.max(abs(axis-aa))<1.e-10
    am=np.c_[p/(1.-vf.LB),e,phase,axis,ci,orient,w]
    z[:,9:16]=sat;z[:,16:]=am
    # Same paired proposal for all six estimands to resolve small ratios.
    B,bq=sky_ratio(h,z,ref,3)
    A,aq=sky_ratio(h,z,ref,5)
    C,cq=sky_ratio(h,z,ref,7)
    z[:,9:16]=am;z[:,14]+=np.pi
    opposite,sq=sky_ratio(h,z,ref,3)
    parity=max(abs(check.matrix(z[j,9:16])[:2]+check.matrix(am[j])[:2]).max()for j in range(6))
    qr=max(bq,aq,cq,sq)
    vel=checkrv(velocities(am[:10]),am[:10])
    assert qr<2.e-5 and parity<1.e-10 and vel<1.e-5,(qr,parity,vel)
    obs=dict(star_P=p,star_K=K,star_mass=m,star_alpha=axis*ref[:,1],star_e=e,star_sd=sd,moon_P=sat[:,0]*(1.-vf.LB),moon_mass=mB,moon_alpha=sat[:,3]*ref[:,1])
    parts={'null':wt,'A_rv':wt+Lk,'A_sky':wt+A,'A':wt+Lk+A,'B':wt+B,'AB':wt+Lk+C,'mirror':wt+opposite}
    header=dict(key=key,frame=frame,rv=case,band=band,rep=rep,N=n,seed=seed,unique=unique,ess_base=baseess,qr=qr,rvqr=refcheck,parity=parity,velocity=vel,seconds=monotonic()-start)
    data=[];bins=[]
    logz={k:vf.logmean(r)for k,r in parts.items()}
    for name,L in parts.items():
        weights=vf.norm(L)
        r=dict(**header,term=name,logz=logz[name],ess=1./(weights@weights),peak=weights.max(),half=abs(vf.logmean(L[:n//2])-vf.logmean(L[n//2:])))
        for k,a in obs.items():vf.qstats(r,k,a,weights)
        for per in (1.024,2.347718,26.50,37.21,38.18,41.13,41.67,73.,76.52):
            r['window_'+str(per)]=weights@(abs(1./p-1./per)<2./np.ptp(d.t))
        for q in (1.,5.,10.,13.):r['over_'+str(int(q))]=weights@(m>q)
        data.append(r)
    for lower,upper in zip([.05,.1,.25,.50,1.,2.,3.],[.1,.25,.50,1.,2.,3.,5.01]):
        good=(mB>=lower)&(mB<upper)
        den=parts['A'][good];num=parts['AB'][good]
        r=dict(**header,lo=lower,hi=upper,number=int(good.sum()),logdiff=vf.logmean(num)-vf.logmean(den),B=vf.logmean(B[good]),ess=1./np.sum(vf.norm(den)**2))
        bins.append(r)
    folder=vf.OUT/out;folder.mkdir(exist_ok=True,parents=True)
    fn=f'{key}_{frame}_{case}_{band}_{rep}.csv'
    vf.save(folder/('score_'+fn),data)
    vf.save(folder/('cells_'+fn),bins)
    print(fn,[f"{r['term']} {r['logz']:.5f} {r['ess']:.0f} {r['peak']:.4f}"for r in data],logz['AB']-logz['A'],refcheck,qr,monotonic()-start,flush=True)
if __name__=='__main__':
    tag,configs,power=sys.argv[1:4]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'));conf=configs.split(',')
    rep,j=divmod(i,len(conf))
    run('w14',*conf[j].split('/'),int(power),rep,tag)

