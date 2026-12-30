"""Link the orbit measured by the primary velocities to both absolute
tracks. Compare a sky swap at the same relative motion and fit simultaneous
additional motion on B. The swap is only a localization diagnostic.
"""
import rvfield as vf
from hipcal import *
import check
from scipy.special import logsumexp,ndtri,ndtr
from scipy.stats import qmc
import ctypes as ct
from scipy.linalg import solve_triangular
from time import monotonic
KERNEL=ct.CDLL(str(HERE/'skyfield_fast.so'))
ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags=('C_CONTIGUOUS',))
KERNEL.skyfield.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ptr,ptr]
KERNEL.skyfield.restype=ct.c_int
def solve(h,z,mask):
    assert z.shape[1]==23 and h.mask==0
    out=np.empty((len(z),5))
    flag=KERNEL.skyfield(h.ptr,len(z),mask,np.ascontiguousarray(z),out)
    assert flag==0 and np.isfinite(out).all()
    return out
def stellar(x,ci,node):
    p,e,t,w,k=x.T
    _,a=vf.mphys(p,e,k,np.ones(len(e)),np.sqrt(1.-ci**2))
    phase=(vf.tdb(ll.JD)-t)/p
    return np.c_[p/(1.-vf.LB),e,phase,a,ci,node,w]
def transit(shape,K,ci,node):
    p=shape[:,1]
    a=K*p/(T*vf.V*1000.*np.sqrt(1.-ci*ci))
    return np.c_[p/(1.-vf.LB),0.*p,(vf.tdb(ll.JD)-shape[:,0])/p,a,ci,node,.25*T+0.*p]
def checkrv(x,q):
    t=np.array([2448400.,2452500.,2455400.,2458000.,2458550.,2460900.])
    m=(t-vf.tdb(ll.JD))/(1.-vf.LB)
    delta=[]
    for i,r in enumerate(q):
        N=check.matrix(r)
        vel=check.orbit(m,*r[:3])[1]@N[2]*vf.V*1.e3/(1.-vf.LB)
        delta.append(max(abs(vel-vf.standard(t,x[i]))))
    return max(delta)
def independent(h,z,mask):
    # Direct QR calculation of the full likelihood, retaining all
    # parallax terms and hyperparameters. Used also when no HIP is present.
    h.model=mask&3
    h.u[14:28]=z[2:16]
    c=np.log(z[:2]/.006)/9.
    D,y,C=h.design(c)
    if mask&4:
        q=z[16:]
        t,u,v,_,_,_,_,b,d,_,_=h.data.T
        pos=check.orbit(t,*q[:3])[0]@check.matrix(q).T
        D[:len(t),h.extra+6]+=(u*pos[:,0]+v*pos[:,1])*d*(1.-b)
    A=solve_triangular(np.linalg.cholesky(C),np.c_[D,y],lower=True)
    Z=np.zeros((h.extra,A.shape[1]));Z[:,:h.extra]=np.eye(h.extra)
    A=np.vstack([A,Z])
    Q,R=np.linalg.qr(A[:,:-1]);res=A[:,-1]-Q@(Q.T@A[:,-1])
    beta=solve_triangular(R,Q.T@A[:,-1])
    logp=-np.log(abs(R.diagonal())).sum()-.5*(np.linalg.slogdet(C)[1]+res@res+(len(y)-h.K)*np.log(T))
    return np.array([logp,beta[h.extra+6],res@res,beta[h.extra],beta[h.extra+1]])
def build(key,setup):
    tags=set(setup.split('_'))
    case=key+'-deltaPi'
    if 'globalpi'in tags:case=key
    if 'free'in tags:case+='-free'
    for k in ['angleB','ind','strict','agis','noper','pure']:
        if k in tags:case+='-'+k
    if 'default'not in tags:case+='-fine'
    if 'solo'in tags:
        assert 'globalpi'not in tags and 'free'not in tags
        if 'ind'not in tags:case+='-ind'
    h=Test(case,0)
    if 'solo'in tags:
        assert h.meta[4]==0.
        pf,=[a for label,a in h.xy if label=='pf']
        # Keep B as an independent constant factor. It has free position,
        # motion and a separate, broad parallax. No B orbit is evaluated.
        pf*=200.
        h.data[h.data[:,7]==1.,5]=0.
        h.rebuild()
    if 'floor'in tags:new_floor(h,.080);h.rebuild()
    if 'low'in tags:new_floor(h,.010);h.rebuild()
    if 'accel'not in tags:
        rr=float(systems[key]['projected_au']);pi=float(systems[key]['plx_A'])
        h.meta[5]=max(.00008,T*T*pi*h.meta[3]/rr**2)
    if 'tightacc'in tags:h.meta[5]=.002
    if 'wideacc'in tags:h.meta[5]=.08
    h.rebuild()
    if 'nohip'not in tags:
        attach(h,setup)
    assert h.npar==2 and h.K==15
    return h
def adaptive(h,v,steps=48):
    # Piecewise-constant proposal in each jitter coordinate. Pilots use
    # the null and three orientations of a representative velocity orbit.
    # The sampling calculation restores the uniform prior exactly.
    a=(np.arange(steps)+.5)/steps
    grid=np.array(np.meshgrid(a,a,indexing='ij')).reshape(2,-1).T
    z=np.zeros((len(grid),23));z[:,:2]=.006*np.exp(grid*9.)
    raw=[];maxima=[]
    for value in v:
        if value is not None:z[:,2:9]=value
        g=solve(h,z,0 if value is None else 1)[:,0]
        raw.append(vf.norm(g).reshape((steps,steps)));maxima.append(vf.logmean(g))
    comb=np.mean(raw,axis=0)
    marg=[]
    for axis in [1,0]:
        p=.22/steps+.78*comb.sum(axis=axis)
        marg.append(p)
    return marg,maxima
def draw(marg,u):
    q=np.empty_like(u);lp=np.zeros(len(u))
    for i,p in enumerate(marg):
        v=p.cumsum();v[-1]=1.
        j=np.searchsorted(v,u[:,i])
        q[:,i]=(j+1.-(v[j]-u[:,i])/p[j])/len(p)
        lp+=np.log(len(p)*p[j])
    assert q.min()>=0. and q.max()<=1.
    return .006*np.exp(q*9.),lp
def inner(mode,shape,u,m):
    p=10.*30.**u[:,0]if mode=='wide'else .5*80.**u[:,0]
    q=.001*100.**u[:,1];sat=m*q
    if mode=='toi':p=shape[:,1]
    if mode=='large':
        sat=13.**u[:,1];q=sat/m
    a=np.cbrt((m+sat)/J*(p/Y)**2)
    alpha=q*a/(1.+q)
    if mode=='toi':
        return transit(shape,alpha*T*vf.V*1000./p,np.zeros(len(u)),T*u[:,2]),sat
    e=np.maximum(0.,np.minimum(.70,1.-3.*.000477895/a))*u[:,2]
    return np.c_[p/(1.-vf.LB),e,u[:,3]-.5,alpha,2.*u[:,4]-1.,T*u[:,5],T*u[:,6]],sat
def proposal14(u,case,rep,mode):
    with np.load(vf.STORE/'orbit'/f'w14_{case}_{rep}.npz')as f:
        i=(u[:,0]*len(f['x'])).astype(int);x=f['x'][i]
    if case=='base':
        with np.load(vf.STORE/'fit'/f'w14_{case}_{rep}.npz')as f:
            assert np.array_equal(x,f['raw'][i])
            shape,K,star,bw,mass=[f[k][i]for k in ('shape','K','star','logw','mass')]
    else:
        from rvtransit import readlong,timing,addition,normalized
        d,_,jit=readlong('w14',case,rep)
        rng=np.random.default_rng(vf.nums('rvaux'+case+str(rep)))
        shape=timing('main',rep,len(x),rng);K=np.zeros(len(x));bw=K.copy()
        star=np.clip(.75+.06*ndtri(u[:,13]),.5,1.)
        for j in vf.chunks(x):
            mu=d.v[None,:]-vf.rv(d.t,x[j])
            sh=addition(d.t,d.exposure,shape[j],np.zeros(len(mu)),np.zeros(len(mu)))
            b,a,_=d.inner(sh,mu,jit[i[j]])
            l,g,s=normalized(b,a,1.)
            bw[j]=l;K[j]=np.maximum(1.e-9,g+s*ndtri(np.clip(1.-ndtr(g/s)*u[j,14],1.e-13,1.-1.e-13)))
        mass=vf.mphys(shape[:,1],0.,K,star)[0]*317.828
    node=T*u[:,1];ci=2.*u[:,2]-1.
    A=stellar(x,ci,node)
    t=transit(shape,K,0.*ci,T*u[:,5])
    B,sat=inner(mode,shape,u[:,6:13],50.)
    m=vf.mphys(x[:,0],x[:,1],x[:,4],star,np.sqrt(1.-ci*ci))[0]
    return i,x,A,B,t,star,bw,m,mass,sat
def summary(info,label,w,z,pi,stats):
    logp=z[:,0]+w
    prob=vf.norm(logp)
    n=len(z)
    r=dict(**info,term=label,logz=vf.logmean(logp),ess=1./(prob@prob),peak=max(prob),halves=abs(vf.logmean(logp[:n//2])-vf.logmean(logp[n//2:])))
    for k,f in [('pi',pi),('chi',z[:,2]),*stats.items()]:vf.qstats(r,k,f,prob)
    for k in ('mass','sat'):
        if k in stats:
            for lim in (1,2,3,5,10,13):r[k+'gt'+str(lim)]=prob@(stats[k]>lim)
    if 'cos'in stats:r['retronorth']=prob@(stats['cos']>0)
    return r
def run(key,tag,setup,case,mode,rep,power):
    start=monotonic();h=build(key,setup)
    seed=vf.nums('sky1'+key+setup+case+mode+str(rep))
    u=qmc.Sobol(16,seed=seed).random_base2(power)
    if key=='w14':idx,x,A,B,t,star,bw,m,mass,sat=proposal14(u,case,rep,mode)
    else:raise ValueError(key)
    vel=checkrv(x[:10],A[:10])
    assert vel<2.e-6,vel
    qs=[None,A[0],A[1],A[2]]
    dist,logs=adaptive(h,qs,32 if tag=='pilot'else 48)
    jitter,lp=draw(dist,u[:,3:5]);z=np.column_stack([jitter,A,B,t])
    # Changing the node by pi reverses sky displacement at every epoch.
    w=z.copy();w[:,9:16]=A;w[:,14]+=np.pi
    parity=max(abs(check.matrix(A[j])[:2]+check.matrix(w[j,9:16])[:2]).max()for j in range(10))
    assert parity<1.e-10
    raw={};err=0.
    for label,M,hyp in [('zero',0,z),('primary',1,z),('swap',2,w),('outerB',3,z),('outerT',5,z),('both',7,z)]:
        q=solve(h,hyp,M)
        for i in (0,1):
            test=independent(h,hyp[i],M)
            err=max(err,np.max(abs(test-q[i])))
        assert err<2.e-5,(label,err)
        raw[label]=q
    info=dict(key=key,tag=tag,frame=setup,rv=case,band=mode,rep=rep,N=len(x),seed=seed,nA=sum(h.data[:h.nGaia,7]==0),
          nB=sum(h.data[:h.nGaia,7]==1),nH=h.ng-h.nGaia,qr=err,checkvel=vel,parity=parity,base_log=logs[0],
          acc=h.meta[5],count_unique=len(np.unique(idx)))
    out=[]
    stats=dict(ja=jitter[:,0],jb=jitter[:,1])
    main=dict(star=star,period=x[:,0],K=x[:,4],e=x[:,1],mass=m,cos=A[:,4],i_north=np.degrees(np.arccos(-A[:,4])))
    for label,r in raw.items():
        chosen=label in ['outerT','both']
        pars=dict(**stats)
        if label in ['primary','outerB','outerT','both']:pars.update(**main,alpha=A[:,3]*r[:,1])
        if label in ['outerB','both']:pars.update(sat=sat,sat_P=B[:,0],sat_alpha=B[:,3]*r[:,1])
        if chosen:pars.update(earth=mass,t_alpha_uas=t[:,3]*r[:,1]*1.e3)
        l=-lp+(bw if chosen else 0)
        f=summary(info,label,l,r,r[:,1],pars)
        f['mean_rv']=vf.logmean(bw)if chosen else 0.
        if label=='zero':f['grid_delta']=f['logz']-logs[0]
        else:f['grid_delta']=''
        f['run_s']=monotonic()-start
        out.append(f)
    if case=='base':
        for law,add in [('uniform_i',np.log(2./np.pi)-.5*np.log1p(-A[:,4]**2)),('heavy',np.log(star/.75)*0)]:
            r=raw['primary']
            pri=dict(**main)
            if law=='heavy':
                sm=np.clip(.80+.04*ndtri(u[:,15]),.5,1.)
                pri['mass']=vf.mphys(x[:,0],x[:,1],x[:,4],sm,np.sqrt(1.-A[:,4]**2))[0];pri['star']=sm
            f=summary(info,law,-lp+add-vf.logmean(add),r,r[:,1],dict(**stats,**pri,alpha=A[:,3]*r[:,1]))
            f.update(mean_rv=0.,grid_delta='',run_s=monotonic()-start);out.append(f)
    zs={a['term']:a['logz']for a in out}
    for r in out:
        r['over_zero']=r['logz']-zs['zero']
        r['over_A']=r['logz']-zs['primary']
        r['over_T']=r['logz']-zs['outerT']
    name=f'{key}_{setup}_{case}_{mode}_{rep}';f=vf.OUT/tag
    f.mkdir(exist_ok=True,parents=True)
    vf.save(f/(name+'.csv'),out,list(dict.fromkeys(k for r in out for k in r)))
    if tag!='pilot'and setup=='orbitacc':
        folder=vf.STORE/tag;folder.mkdir(exist_ok=True,parents=True)
        np.savez_compressed(folder/(name+'.npz'),x=x,idx=idx,z=z,m=m,star=star,bw=bw,lp=lp,mass=mass,sat=sat,**raw)
    print(name,[(a['term'],round(a['over_A'],4),round(a['ess']),round(a['peak'],5))for a in out],logs[0],out[0]['grid_delta'],err,
          [out[1][k]for k in ('mass50','alpha50','i_north50')],monotonic()-start,flush=True)
if __name__=='__main__':
    key,tag,configs,power=sys.argv[1:5];conf=configs.split(',')
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    rep,j=divmod(i,len(conf))
    run(key,tag,*conf[j].split('/'),rep,int(power))

