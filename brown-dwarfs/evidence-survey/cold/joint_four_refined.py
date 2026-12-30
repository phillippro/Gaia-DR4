"""Fit four physical orbits on two components, including a photometric clock.

Integrate the known stellar orbit jointly with unobserved nuisance
companions on either component. The alternative "matched" is a localization
benchmark. It gives the host star the same possible angular reflex as B.
A transit velocity on A has a fixed direction of phase at conjunction
and an amplitude with a normalized half-normal prior.
"""
from multi14 import *
import rvtransit as tr
from scipy.special import ndtr,log_ndtr

import math
FOUR=ct.CDLL(str(HERE/'sky_four_fast.so'))
FOUR.sky_four.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ptr,ptr]
FOUR.sky_four.restype=ct.c_int
def sky4(h,z,mask,ref):
    assert z.shape[1]==30
    a=np.empty((len(z),5))
    val=FOUR.sky_four(h.ptr,len(z),mask,np.ascontiguousarray(z),a)
    assert val==0 and np.isfinite(a).all()
    checks=0.
    for j in [0,len(z)//2,len(z)-1]:
        t,u,v,_,_,_,_,b,d,_,_=h.data.T
        item=z[j]
        h.model=mask&3;h.u[14:28]=item[2:16]
        A,y,C=h.design(np.log(item[:2]/.006)/9.)
        for bit,q in [(4,item[16:23]),(8,item[23:])]:
            if mask&bit:
                pos=check.orbit(t,*q[:3])[0]@check.matrix(q).T
                A[:len(t),h.extra+6]+=(u*pos[:,0]+v*pos[:,1])*d*(1.-b)
        R=solve_triangular(np.linalg.cholesky(C),np.c_[A,y],lower=True)
        U=np.zeros((h.extra,R.shape[1]));U[:,:h.extra]=np.eye(h.extra)
        R=np.vstack((R,U));Q,B=np.linalg.qr(R[:,:-1]);w=Q.T@R[:,-1]
        e=R[:,-1]-Q@w
        x=solve_triangular(B,w)
        g=-np.log(abs(B.diagonal())).sum()-.5*(np.linalg.slogdet(C)[1]+e@e+(len(y)-h.K)*np.log(T))
        checks=max(checks,max(abs(a[j]-np.r_[g,x[h.extra+6],e@e,x[h.extra:h.extra+2]])))
    assert checks<2.e-5,checks
    return a[:,0]-ref[:,0],checks
def kernels14(band):
    bank=sorted((vf.OUT/'merged').glob('top_w14_check_'+band+'_*.csv'))
    assert len(bank)==10
    # The first independent integration defines pilot centres only.
    # Smooth the 200 highest-weight draws, retaining their local aliases.
    warm=[]
    for p in bank:
        g=vf.rd(p)
        for r in g:
            warm.append([1./float(r['p']),float(r['e']),float(r['phase']),float(r['weight'])**.70])
    seed=np.array(warm)
    seed[:,3]/=seed[:,3].sum()
    return seed
def conditional(d,case,band,u,kind):
    a,b=(10.,300.) if band=='wide'else (.5,40.)
    baseline=np.ptp(d.t)
    fmin=1./b;fmax=1./a
    f=np.linspace(fmin,fmax,int(math.ceil((fmax-fmin)*baseline*8.))+1)
    h=f[1]-f[0];v=.5*(f[1:]+f[:-1])
    raw=vf.STORE/'scan'/f'curve_w14_{case}.npz'
    if not raw.is_file():raw=vf.STORE/'scan'/'curve_w14_check.npz'
    with np.load(raw)as o:
        interp=np.interp(v,o['f'],o['z'])
    prior=np.diff(np.log(f))/np.log(b/a)
    shape=gaussian_filter1d(prior*np.exp(.59*interp),1.75)
    q=.55*shape/shape.sum()+.45*prior
    c=q.cumsum();c[-1]=1.
    j=np.searchsorted(c,u[:,1])
    freq=f[j]+h*u[:,2]
    ecc=u[:,3]*.7;phase=u[:,4]-.5
    seed=kernels14(band)
    pc=.54 if band=='wide'else .40
    sf=.099/baseline;se=.10;sp=.058
    if kind=='broad':
        pc-=.15;sf*=1.84;se*=1.5;sp*=1.52
    elif kind=='tight':
        sf*=.62;se*=.68;sp*=.60
    use=u[:,0]<pc
    w=seed[:,3].cumsum();w[-1]=1.
    loc=np.searchsorted(w,u[use,1])
    ranges=[]
    for i,(z,sd,lo,hi) in enumerate([(freq,sf,fmin,fmax),(ecc,se,0.,.70)]):
        x=seed[:,i]
        lower=ndtr((lo-x)/sd);width=ndtr((hi-x)/sd)-lower
        z[use]=x[loc]+sd*ndtri(lower[loc]+u[use,2+i]*width[loc])
        assert z.min()>=lo and z.max()<=hi
        ranges.append(width)
    phase[use]=((seed[loc,2]+sp*ndtri(u[use,4])+.5)%1.)-.5
    # Continuous proposal density in cycles/day, eccentricity, phase.
    index=np.minimum(len(q)-1,np.searchsorted(f,freq,side='right')-1)
    full=(1.-pc)*q[index]/(h*.7)
    for (x,y,z,w),sf0,se0 in zip(seed,*ranges):
        match=np.flatnonzero(abs(freq-x)<11.*sf)
        u0=phase[match]-z
        ang=sum(np.exp(-.5*((u0+j)/sp)**2)for j in [-1,0,1])
        out=np.exp(-.5*(((freq[match]-x)/sf)**2+((ecc[match]-y)/se)**2))*ang
        full[match]+=pc*w*out/(sf*sf0*se*se0*sp*T**1.5)
    fac=-np.log(full*freq*np.log(b/a)*.70)
    return np.c_[1./freq,ecc,phase],fac
def halfproposal(u):
    # Positive half of a unit normal and a truncated pilot near 1 m/s.
    c=ndtr(-1./.45)
    sig=.45
    k=np.where(u[:,0]<.46,ndtri(.5+.5*u[:,1]),1.+sig*ndtri(c+(1.-c)*u[:,1]))
    lp=np.log(2.)-.5*k*k
    lq=np.logaddexp(np.log(.46)+lp,np.log(.54/sig/(1.-c))-.5*((k-1.)/sig)**2)
    assert np.isfinite(k).all()and k.min()>=0.
    return k,lp-lq
class Resolved:
    """Integrate velocity jitter, controlling both smooth and endpoint cases.

    Check two independent quadrature orders for every exposure group
    and every prior sample. When the likelihood is steep at maximum
    jitter, x = 1-u^4 in fractional log jitter resolves the upper edge.
    """
    def __init__(self,d):
        self.d=d
        self.bank={}
        self.err=0.;self.coarse=0.;self.normerr=0.;self.adapt=0
    def rule(self,g,n,end):
        key=(g,n,end)
        if key not in self.bank:
            if end:
                u,w=vf.nodes(n)
                w=w+np.log(4.*u**3)
                lo,hi=g.jrange
                j=hi*np.exp(-np.log(hi/lo)*u**4)
                A=1./(1.+g.lin[:,None]*j[None,:]**2)
                c=g.base+.5*np.log(A).sum(0)+w
            else:_,c,A=g.rule(n)
            self.bank[key]=(c,np.ascontiguousarray(-.5*A))
        return self.bank[key]
    def quad(self,g,v,n,end=False):
        C,A=self.rule(g,n,end)
        return logsumexp(C[None,:]+v@A,axis=1)
    def __call__(self,res,qr):
        L=np.zeros(len(res))
        for g in self.d.groups:
            x=res[:,g.sl]
            v=(x@g.proj)**2
            a=self.quad(g,v,96)
            b=self.quad(g,v,160)
            diff=np.abs(a-b)
            self.coarse=max(self.coarse,diff.max())
            # Extreme tails can be missed by both fixed-order grids.
            end=(v@(1./(1.+g.lin*g.jrange[1]**2)) > max(80.,1.5*g.n)) | (diff>1.e-7)
            self.adapt+=int(end.sum())
            if end.any():
                v0=v[end]
                q1=self.quad(g,v0,192,True)
                q2=self.quad(g,v0,288,True)
                delta=abs(q2-q1)
                sel=delta>1.e-7
                if sel.any():
                    q3=self.quad(g,v0[sel],448,True)
                    delta[sel]=abs(q3-q2[sel])
                    q2[sel]=q3
                diff[end]=delta
                b[end]=q2
            self.err=max(self.err,diff.max())
            assert np.isfinite(b).all() and diff.max()<2.e-5,(g.name,self.err)
            if qr:
                ref=g.reference(x[:8],160)
                equal=self.quad(g,v[:8],160)
                self.normerr=max(self.normerr,abs(ref-equal).max())
            L+=b
        return L
def run(tag,case,band,rep,power,kind):
    key='w14';frame='orbitacc'
    start=monotonic()
    n=1<<power
    seed=vf.nums('fourier_orbitv2'+tag+case+band+kind+str(rep));rg=np.random.default_rng(seed)
    h=build(key,frame);d=vf.dataset(key,case)
    u=qmc.Sobol(32,seed=seed).random_base2(power);u[u==0.]=2.**-31
    base,unq,ess0=fromaligned(key,frame,case,rep,n,rg)
    ref=base['keep'];x=base['x'];ms=base['star']
    c,logconf=conditional(d,case,band,u[:,:5],kind)
    p,e,f=c.T
    mB,mw=masslaw(u[:,5:7],band)
    a=np.cbrt((50.+mB)/J*(p/vf.Y)**2)
    mu=mB/(mB+50.)*a;edge=T*vf.V*1.e3*mu/p/np.sqrt(1.-e**2)
    kt,tw=halfproposal(u[:,7:9])
    ts=tr.timing('main',rep,n,rg)
    res=np.empty((9,n));error=0.;resolve=Resolved(d)
    for i in vf.chunks(x,1024):
        r=d.v-vf.rv(d.t,x[i])
        X,Y=signal(d,c[i])
        extra=tr.addition(d.t,d.exposure,ts[i],np.zeros(len(X)),np.zeros(len(X)))
        shift_t=extra*kt[i,None]
        # Cross-fit amplitudes in a mixture of two conditional proposals.
        # Both indicator values provide a normalized estimate independently.
        rr=r-(u[i,9,None]<.5)*shift_t
        res[:6,i]=coeff(d,rr,X,Y,base['jit'][i],edge[i],u[i,10:22])
        kx,ky=res[:2,i]
        shift=kx[:,None]*X+ky[:,None]*Y
        def ln(R):return resolve(R,not i.start)
        r0=ln(r)
        res[6:,i]=[ln(r-shift)-r0,ln(r-shift_t)-r0,ln(r-shift-shift_t)-r0]
        if not i.start:
            spec=np.c_[p[i],e[i],vf.tdb(ll.JD)-p[i]*f[i],np.arctan2(ky,kx),np.hypot(kx,ky)]
            error=np.max(abs(shift[:15]-inner_prediction(d,spec[:15])))
    nq=max(resolve.err,resolve.normerr)
    kx,ky,wA,wm,ci,kz,R,RT,Rboth=res
    w=np.arctan2(ky,kx);K=np.hypot(kx,ky)
    Amax=np.clip(1.-.006/np.cbrt(ms*(p/vf.Y)**2),.001,.70)
    bmax=np.clip(1.-3.*.000477895/a,.001,.70)
    Wa=logconf+wA+np.where(e<Amax,np.log(.7/Amax),-np.inf)
    Wm=logconf+mw+wm+np.where(e<bmax,np.log(.7/bmax),-np.inf)
    t=transit(ts,kt,np.zeros(n),T*u[:,30])
    z=np.c_[base['z'],t]
    # A dummy nonzero period is required when an otherwise unused slot
    # is present in the four-orbit wrapper.
    z[:,16]=1.
    pt=np.c_[ts[:,1],np.zeros(n),ts[:,0],np.full(n,np.pi/2),kt]
    error=max(error,checkrv(pt[:12],t[:12]))
    tests=[]
    def ep(q,mask,ids=slice(None)):
        v,err=sky4(h,q,mask,ref[ids]);tests.append(err);return v
    T0=ep(z,9)
    z[:,16:]=np.c_[p/(1.-vf.LB),e,f,mu,ci,T*u[:,22],w,t]
    match=np.zeros(n);joint=np.zeros(n)
    ok=np.flatnonzero(np.isfinite(Wm))
    match[ok]=ep(z[ok],5,ok);joint[ok]=ep(z[ok],13,ok)
    spec=np.c_[p,e,vf.tdb(ll.JD)-p*f,w,K]
    error=max(error,checkrv(spec[ok[:24]],z[ok[:24],16:23]))
    term=dict(Transit=RT+tw+T0,T_prior=tw,match_prior=Wm,match=Wm+match+R,matched_T=Wm+joint+Rboth+tw)
    if band!='large':
        V=np.hypot(K,kz)
        mass,axis=vf.mphys(p,e,K,ms,K/V)
        z[:,19]=axis;z[:,20]=kz/V
        error=max(error,checkrv(spec[:24],z[:24,16:23]))
        A=ep(z,5);AT=ep(z,13)
        bt,mb=inner(band,None,u[:,23:30],50.)
        # Choose a separate node for the transit and the free satellite.
        z[:,9:16]=bt
        B=ep(z,3);BT=ep(z,11);AB=ep(z,7);ABT=ep(z,15)
        z[:,14]+=np.pi
        mix=lambda a,b:np.logaddexp(a,b)-np.log(2.)
        B=mix(B,ep(z,3));BT=mix(BT,ep(z,11));AB=mix(AB,ep(z,7));ABT=mix(ABT,ep(z,15))
        term.update(A_prior=Wa,A=Wa+R+A,A_rv=Wa+R,AB=Wa+R+AB,B=B,BT=BT+RT+tw,
                    AT=Wa+Rboth+tw+AT,ABT=Wa+Rboth+tw+ABT)
    assert max(error,nq)<1.e-4 and max(tests)<2.e-5,(error,nq,max(tests))
    head=dict(key=key,case=case,frame=frame,band=band,rep=rep,kind=kind,N=n,seed=seed,unique=unq,ess_base=ess0,velocity=error,
              rule=nq,n_grid=resolve.adapt,first_error=resolve.coarse,qr=max(tests),time=monotonic()-start)
    rows=[];peaks=[]
    families=[(41.58,.75),(41.18,.55),(90.93,.80),(37.06,.80),(26.51,.80),(15.135,.60),(6.2044,.60),(10.876,.65),(2.215,.8)]
    for label,L in term.items():
        wt=vf.norm(L)
        v=dict(**head,term=label,logz=vf.logmean(L),ess=1./(wt@wt),peak=wt.max(),
               half=abs(vf.logmean(L[:n//2])-vf.logmean(L[n//2:])))
        if label not in ('Transit','T_prior','B','BT'):
            for n0,r in [('period',p),('K',K),('e',e),('m',mB if label.startswith('match')else mass)]:
                vf.qstats(v,n0,r,wt)
            for per,width in families:
                v['near_'+str(per)]=wt[abs(1./p-1./per)*np.ptp(d.t)<width].sum()
            if label in ('match','A','AT','ABT'):
                for i in np.argsort(-wt)[:12]:
                    peaks.append(dict(**head,term=label,index=i,p=p[i],K=K[i],e=e[i],phase=f[i],prob=wt[i],m=mass[i]if label!='match'else mB[i],kt=kt[i]))
        if 'T' in label:
            mt=vf.mphys(ts[:,1],0.*kt,kt,ms)[0]*tr.EARTH
            vf.qstats(v,'transit_K',kt,wt);vf.qstats(v,'earth',mt,wt);v['gt1']=wt@(kt>1.)
        if 'B'in label:vf.qstats(v,'moon',mb,wt)
        rows.append(v)
    folder=vf.OUT/tag;folder.mkdir(exist_ok=True,parents=True)
    fn=f'{key}_{case}_{band}_{kind}_{rep}.csv'
    vf.save(folder/('score_'+fn),rows,list(dict.fromkeys(k for r in rows for k in r)))
    vf.save(folder/('top_'+fn),peaks)
    print(fn,[(r['term'],round(r['logz'],5),round(r['ess']),round(r['peak'],4))for r in rows],error,nq,max(tests),monotonic()-start,flush=True)
if __name__=='__main__':
    tag,cfg,power=sys.argv[1:4]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));c=cfg.split(',');rep,j=divmod(i,len(c))
    case,band,kind=c[j].split('/')
    run(tag,case,band,rep,int(power),kind)

