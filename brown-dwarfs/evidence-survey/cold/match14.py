"""Independent integral for a matched angular orbit on the bright star.

At fixed epoch, eccentricity, mass and period the velocity coefficients
(K cos w, K sin w) occupy a disk. Isotropic pole and uniform argument of
pericentre induce the exact projected spherical measure. Use the fitted
two-dimensional Doppler normal equations as one proposal, with a full
prior component. The reported likelihood reintegrates every noise scale.
"""
from attach14 import *
from rvscan import local,score
from scipy.ndimage import gaussian_filter1d
from scipy.special import gammaln
def periods(case,key,band,u,boost=False):
    lo,hi=(10.,300.)if band=='wide'else (.5,40.)
    with np.load(vf.STORE/'scan'/f'curve_{key}_{case}.npz')as f:
        nu=f['f'];z=f['z']
    x0=1./hi;x1=1./lo
    n=int(np.ceil((x1-x0)/np.diff(nu).mean()))
    f=np.linspace(x0,x1,n+1);step=f[1]-f[0]
    q=.5*(f[:-1]+f[1:])
    prior=np.diff(np.log(f))/np.log(hi/lo)
    density=prior*np.exp(.5*np.interp(q,nu,z))
    w1=gaussian_filter1d(density,1.25)
    w2=gaussian_filter1d(density,9.)
    w=.30*prior+.48*w1/w1.sum()+.22*w2/w2.sum()
    if boost:
        # Pilot resonances only change the normalized sampling density.
        modes=[(26.50,1.2,.06),(37.20,1.5,.045),(38.18,1.5,.045),(1.024,.8,.045)]
        if band=='wide':modes.extend([(41.67,1.25,.195),(76.52,1.4,.070),(73.,1.5,.035)])
        base=w.copy();w[:]=0.
        total=0.
        for t,width,weight in modes:
            if not lo<t<hi:continue
            r=np.exp(-.5*((q-1./t)/(step*width*3.))**2)
            w+=weight*r/r.sum();total+=weight
        w+=(1.-total)*base
    c=w.cumsum();c[-1]=1.
    j=np.searchsorted(c,u)
    vv=f[j+1]-step*(c[j]-u)/w[j]
    return 1./vv,np.log(step/np.log(hi/lo))-np.log(w[j]*vv)
def masslaw(u,kind):
    # m^(-2) tilted log-prior and ordinary log-prior mixture
    a,b=(1.,13.)if kind=='large'else (.05,5.)
    r=np.log(b/a)
    m=np.where(u[:,0]<.82,a/np.sqrt(1.-u[:,1]*(1.-(a/b)**2)),a*np.exp(u[:,1]*r))
    return m,-np.log(.18+.82*2.*r*(a/m)**2/(1.-(a/b)**2))
def signal(d,s0):
    p,e,f=s0.T
    start=vf.tdb(ll.JD)-f*p
    x=np.c_[p,e,start,0.*e,1.+0.*e]
    c=inner_prediction(d,x)
    x[:,3]=.25*T
    return c,inner_prediction(d,x)
def proposal(d,gr,a,b,jit,edge,u):
    F,H,_=d.inner(a,gr,jit)
    G,J1,_=d.inner(b,gr,jit)
    R=d.inner(a,b,jit)[0]
    F0=H+.01;G0=J1+.01
    A=np.sqrt(F0);B=R/A;D=np.sqrt(G0-B**2)
    h=F/A;k=(G-h*B)/D
    df=6.
    width=np.where(u[:,1]<.73,1.,2.6)
    v=-np.log(u[:,2]);rho=width*np.sqrt(df*np.expm1(2.*v/df))
    angle=T*u[:,3]
    g1=(rho*np.sin(angle)+k)/D;g0=(rho*np.cos(angle)+h-B*g1)/A
    isotropic=(u[:,0]<.045)
    x0=2.*u[:,4]-1.
    theta=T*u[:,5]
    k0=edge*np.sqrt((1.-x0)*(1.+x0))
    t0=np.where(isotropic,k0*np.cos(theta),g0)
    t1=np.where(isotropic,k0*np.sin(theta),g1)
    speed=np.hypot(t0,t1)
    good=speed<edge
    ci=np.sqrt(np.maximum(1.e-30,1.-(speed/edge)**2))
    prior=-np.log(T*edge*edge*ci)
    # Independent mixture draws for the two orientations with the same sin i.
    ci*=np.where(u[:,6]<.5,1.,-1.)
    norm2=(A*t0+B*t1-h)**2+(D*t1-k)**2
    def density(scale):return np.log(A*D/T/scale**2)-.5*(df+2)*np.log1p(norm2/(df*scale**2))
    logq=np.logaddexp(np.log(.045)+prior,np.log(.955)+np.logaddexp(np.log(.73)+density(1.),np.log(.27)+density(2.6)))
    return good,ci,t0,t1,prior-logq
def runmatch(key,tag,case,frame,band,power,rep):
    start=monotonic();h=build(key,frame)
    d=vf.dataset(key,case)
    seed=vf.nums('match_A_'+key+frame+case+band+str(rep)+tag)
    rg=np.random.default_rng(seed);n=1<<power
    u=qmc.Sobol(14,seed=seed).random_base2(power)
    v,unique,baseess=fromaligned(key,frame,case,rep,n,rg)
    x=v['x'];z=v['z'];ref=v['keep'];star=v['star']
    p,w0=periods(case,key,band,u[:,0],tag!='matcher')
    mass,w1=masslaw(u[:,1:3],band)
    lens=np.cbrt((50.+mass)/J*(p/Y)**2)
    L=lens*mass/(50.+mass)
    e=u[:,3]*np.maximum(0.,np.minimum(.7,1.-3.*.000477895/lens))
    phase=u[:,4]-.5
    edge=L*T*vf.V*1.e3/p/np.sqrt((1.-e)*(1.+e))
    q=np.c_[p,e,phase]
    mask=np.zeros(n,bool);ci=np.zeros(n);omega=np.zeros(n);sig=np.zeros(n);lr=np.zeros(n);w2=np.zeros(n)
    ck=0.
    for ii in vf.chunks(x,1024):
        res=d.v[None,:]-vf.rv(d.t,x[ii])
        a,b=signal(d,q[ii])
        ok,co,t0,t1,lp=proposal(d,res,a,b,v['jit'][ii],edge[ii],u[ii,5:])
        mask[ii]=ok;ci[ii]=co;omega[ii]=np.arctan2(t1,t0);sig[ii]=np.hypot(t0,t1);w2[ii]=lp
        test=a*t0[:,None]+b*t1[:,None]
        lr[ii]=d.loglike(res-test)-d.loglike(res)
        if not ii.start:
            spec=np.c_[p[ii],e[ii],vf.tdb(ll.JD)-p[ii]*phase[ii],omega[ii],sig[ii]]
            ck=np.max(abs(test[:12]-inner_prediction(d,spec[:12])))
    assert ck<1.e-7
    idx=np.flatnonzero(mask)
    err=np.max(abs(sig[idx]-edge[idx]*np.sqrt((1.-ci[idx])*(1.+ci[idx]))))
    assert err<1.e-4,err
    a=np.c_[p/(1.-vf.LB),e,phase,L,ci,T*u[:,12],omega]
    z[:,16:]=a
    val,qr=sky_ratio(h,z[idx],ref[idx],5)
    assert qr<2.e-5
    logq=(w0+w1+w2)[idx]
    # For nearly face-on orbits computing sin i from 1-cos²i rounds away
    # significant digits. Use the directly sampled projected speed instead.
    si=sig[idx]/edge[idx]
    assert np.min(si)>0. and np.max(abs(si**2+ci[idx]**2-1.))<1.e-14
    starM,axis=vf.mphys(p[idx],e[idx],sig[idx],star[idx],si)
    assert np.allclose(axis,L[idx],atol=1.e-15,rtol=1.e-12)
    info=dict(key=key,frame=frame,rv=case,band=band,rep=rep,N=n,seed=seed,baseess=baseess,unique=unique,ok=len(idx),qr=qr,ck=ck,err=err,
        weightP=vf.logmean(w0),weightM=vf.logmean(w1),sec=monotonic()-start)
    summary=[];peaks=[]
    for term,values in [('A_total',lr[idx]+logq+val),('A_RV',lr[idx]+logq)]:
        w=vf.norm(values)
        r=dict(**info,term=term,logz=logsumexp(values)-np.log(n),ess=1./(w@w),peak=w.max(),
               half=abs(logsumexp(values[idx<n//2])-logsumexp(values[idx>=n//2])))
        for k,y in [('P',p[idx]),('K',sig[idx]),('e',e[idx]),('sat',mass[idx]),('A',starM),('alpha',L[idx]*ref[idx,1])]:
            vf.qstats(r,k,y,w)
        for period in [1.024,2.347718,26.50,37.21,38.18,41.13,41.67,42.64,73.,76.52]:
            r['mass'+str(period)]=w@(abs(1./p[idx]-1./period)<3./np.ptp(d.t))
        summary.append(r)
        if term=='A_total':
            for j in np.argsort(-w)[:32]:
                i=idx[j]
                peaks.append(dict(**info,period=p[i],e=e[i],K=sig[i],q=mass[i],ci=ci[i],weight=w[j],rv_term=lr[i],sky_term=val[j],proposal=logq[j]))
    path=vf.OUT/tag;path.mkdir(exist_ok=True,parents=True)
    file=f'{key}_{frame}_{case}_{band}_{rep}.csv'
    vf.save(path/('score_'+file),summary)
    vf.save(path/('top_'+file),peaks)
    print(file,[(r['term'],round(r['logz'],4),round(r['ess'],1),round(r['peak'],4),round(r['P50'],4))for r in summary],ck,qr,err,monotonic()-start)
if __name__=='__main__':
    key,tag,configs,power=sys.argv[1:5];conf=configs.split(',')
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    rep,j=divmod(i,len(conf))
    if len(sys.argv)>5:rep+=int(sys.argv[5])
    runmatch(key,tag,*conf[j].split('/'),int(power),rep)

