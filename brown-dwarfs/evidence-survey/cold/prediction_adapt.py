"""An independent prediction integral for HIP 54597.

Here the nonlinear giant orbit is proposed conditionally on both short
signals. We sample the short velocity components explicitly and integrate
all noise scales by quadrature. The companion calculator does the reverse.
Every proposal is conditioned on the training subset only. Smoothing a
pilot density changes only the sampling measure.
"""
from stellar_prediction import *
from joint_four_refined import Resolved,halfproposal

def metric2(d,g,z,cool):
    r=d.v-rv(d.t,g.decode(z[None,:]))[0]
    grad=np.eye(5)*.0001
    X=(rv(d.t,g.decode(z+grad))-rv(d.t,g.decode(z-grad))).T/.0002
    blocks=[]
    for b in d.groups:
        res=(r[b.sl]@b.proj)**2
        j=b.j[np.searchsorted(norm(b.l0-.5*res@b.a).cumsum(),.5)]
        # Two orientation and velocity proposals. A lower optical noise
        # can approximate the conditional posterior in strong aliases.
        if cool and b.name not in ('Gaia','NIR'):j*=.73
        blocks.append(b.proj*(1.+j**2*b.lin)**-.5)
    U=block_diag(*blocks)
    M=U.T@X
    H=M.T@M
    P=np.zeros(5)
    P[2:4]=(g.step[2:4]/g.sig)**2
    C=np.linalg.inv(H+np.diag(P))
    J=np.linalg.cholesky(C)
    V=C@M.T@U.T
    zbase=z+V@r-C@(P*z)
    W=U@(np.eye(U.shape[1])-M@C@M.T)@U.T
    assert np.isfinite(W).all() and abs(W@np.ones(d.n)).max()<1.e-7
    return r,J,V,zbase,W
def propose_coeff(r,X,Y,S,u):
    vx=X@S;vy=Y@S
    H=np.sum(vx*X,axis=1);G=np.sum(vy*Y,axis=1);g=np.sum(vx*Y,axis=1)
    h=np.sum(vx*r,axis=1);j=np.sum(vy*r,axis=1)
    a=np.sqrt(H+.09);b=g/a;c=np.sqrt(G+.09-b*b)
    p=h/a;t=(j-b*p)/c
    scale=np.where(u[:,1]<.77,1.,2.7)
    rho=scale*np.sqrt(6.*np.expm1(-np.log(u[:,2])/3.))
    y=(t+rho*np.sin(T*u[:,3]))/c
    x=(p+rho*np.cos(T*u[:,3])-b*y)/a
    pr=.17
    sig=.2*100.**u[:,4]
    x=np.where(u[:,0]<pr,sig*ndtri(u[:,5]),x)
    y=np.where(u[:,0]<pr,sig*ndtri(u[:,6]),y)
    # Proper prior integrated over a common log-uniform scale.
    q=x*x+y*y
    m=.5*q/20.**2;L=.5*q*(.2**-2-20.**-2)
    prior=-m+np.log(-np.expm1(-L))-np.log(T*np.log(100.)*q)
    rr=(a*x+b*y-p)**2+(c*y-t)**2
    def student(scale):
        return np.log(a*c/T/scale**2)-4.*np.log1p(rr/(6.*scale**2))
    logq=np.logaddexp(np.log(pr)+prior,np.log1p(-pr)+np.logaddexp(np.log(.77)+student(1.),np.log(.23)+student(2.7)))
    return x,y,prior-logq
def proposal_z(g,u,J,V,center,shift):
    df=8.
    prob=np.r_[.73,.22,.05];sc=np.r_[.98,1.60,3.1]
    scale=sc[np.searchsorted(prob.cumsum(),u[:,6])]*np.sqrt(.5*df/gammaincinv(.5*df,u[:,5]))
    noise=ndtri(u[:,:5])*scale[:,None]
    z=center-shift@V.T+noise@J.T
    q=np.sum(noise**2,axis=1)
    const=gammaln((df+5.)*.5)-gammaln(.5*df)-2.5*np.log(df*np.pi)-np.log(np.diag(J)).sum()
    lq=const+logsumexp(np.log(prob)[None,:]-5.*np.log(sc)[None,:]-.5*(df+5.)*np.log1p(q[:,None]/(df*sc[None,:]**2)),axis=1)
    assert np.isfinite(lq).all()
    return z,g.logp(z)-lq

def adapt(mass,d,p,e,f,L):
    bins=frequencies(d)
    a,b,c=mass.shape
    loc=np.searchsorted(bins,1./p,'right')-1
    k=(loc*b+(e*b/.7).astype(int))*c+((f+.5)*c).astype(int)
    def local(tau,sigma):
        r=norm(tau*L[0])*.42+norm(tau*L[1])*.58
        v=np.bincount(k,weights=r,minlength=a*b*c).reshape(a,b,c)
        sm=gaussian_filter(v,sigma=sigma,mode=('reflect','reflect','wrap'))
        return sm/sm.sum()
    q=.30*mass+.37*local(.88,(.89,.85,1.33))+.33*local(.68,(1.6,1.25,2.5))
    assert abs(q.sum()-1.)<1.e-7 and q.min()>0.
    return q
def run(tag,path,source,case,part,rep,power):
    start=time.time()
    name=f'{case}_{part}';d=form(case,part);g=Orb(d);N=1<<power
    seed=nums(f'adapt_RV_14_{tag}_{case}_{part}_{rep}_{power}');rg=np.random.default_rng(seed)
    with np.load(STORE/'predGrid'/f'{name}.npz')as a:
        assert np.array_equal(d.t,a['t'])
        z0=a['mode'];q0=a['q'];best=float(a['best'])
    if source!='new':
        with np.load(STORE/source/f'{name}.npz')as z:
            assert np.array_equal(z['t'],d.t)
            q=z['q']
    else:q=q0
    u=qmc.Sobol(24,seed=seed).random_base2(power)
    u[u==0.]=2.**-31
    p,e,f,w=sample(q,d,u[:,:5])
    ts=timing('main',rep,N,rg)
    kt,tw=halfproposal(u[:,5:7])
    use=(u[:,7]<.55).astype(float)
    cold=(u[:,8]<.45)
    L=np.full((2,N),-np.inf);K=np.full(N,np.nan)
    warm=Resolved(d)
    err=0.
    for tilt in (False,True):
        r,J,V,center,W=metric2(d,g,z0,tilt)
        pos=np.flatnonzero(tilt==cold)
        for sl in chunks(pos,1152):
            j=pos[sl]
            x,y=xy(d,p[j],e[j],f[j],True)
            st=kt[j,None]*addition(d.t,d.exposure,ts[j],np.zeros(len(j)),np.zeros(len(j)))
            rr=r-use[j,None]*st
            a,b,fac=propose_coeff(rr,x,y,W,u[j,9:16])
            K[j]=np.hypot(a,b)
            delta=a[:,None]*x+b[:,None]*y
            z,lz=proposal_z(g,u[j,16:23],J,V,center,delta+use[j,None]*st)
            good=np.flatnonzero(np.isfinite(lz))
            if not len(good):continue
            i=j[good]
            residual=d.v-rv(d.t,g.decode(z[good]))-delta[good]
            a0=warm(residual,not sl.start)
            a1=warm(residual-st[good],not sl.start)
            weight=w[i]+fac[good]+lz[good]
            L[0,i]=a0+weight;L[1,i]=a1+weight+tw[i]
            if not sl.start:
                spec=np.c_[p[j],e[j],REF-p[j]*f[j],np.arctan2(b,a),K[j]]
                vv=sum(rv(d.t+d.exposure*h,spec[:12])*b0 for h,b0 in [(-.3872983346207417,5./18.),(0.,4./9.),(.3872983346207417,5./18.)])
                err=max(err,np.max(abs(vv-delta[:12])))
                assert np.ptp(lz[good])>0.
    assert max(err,warm.err,warm.normerr)<2.e-5,(err,warm.err,warm.normerr)
    if source=='new':
        q=adapt(q0,d,p,e,f,L)
        result=STORE/path;result.mkdir(exist_ok=True)
        np.savez_compressed(result/f'{name}.npz',q=q,t=d.t)
    out=[]
    head=dict(case=case,fold=part,rep=rep,N=N,n=d.n,seed=seed,pilot=best,rule=warm.err,qr=warm.normerr,
              velocity=err,refined=warm.adapt,original_error=warm.coarse,sec=time.time()-start)
    for label,v in zip(('A','AT'),L):
        for law,change in [('all',0.),('chosen',np.where((p>=40.5)&(p<=42.5),np.log(np.log(30.)/np.log(42.5/40.5)),-np.inf)),
              ('rayleigh',np.log(.7*e/.2**2)-.5*(e/.2)**2-np.log(-np.expm1(-.5*(.7/.2)**2)))]:
            Z=v+change;wt=norm(Z);i=np.argmax(Z)
            r=dict(**head,term=label,law=law,Z=logmean(Z),ess=1./(wt@wt),peak=wt.max(),p0=p[i],e0=e[i],phase0=f[i],
                    halves=abs(logmean(Z[:N//2])-logmean(Z[N//2:])),gain_tilt=logmean(Z[cold])-logmean(Z[~cold]),
                    gain_proposal=logmean(Z[use==1.])-logmean(Z[use==0.]))
            for k,b in [('per',p),('ecc',e),('K',K)]+([('kt',kt)]if label=='AT'else []):qstats(r,k,b,wt)
            for lo,hi,window in [(40.5,42.5,'window'),(41.4,41.8,'feature'),(88.,94.,'p91'),(25.5,27.5,'p26')]:
                r[window]=wt[(p>=lo)&(p<hi)].sum()
            B=np.ptp(d.t)
            ix=np.asarray((1./p-1./300.)*B,int)
            h=np.bincount(ix,weights=wt)
            j=np.argmax(h+np.r_[h[1:],0.])
            take=(ix==j)|(ix==j+1)
            r['mode_fraction']=wt[take].sum();r['mode_P']=1./np.average(1./p[take],weights=wt[take])
            out.append(r)
    folder=OUT/tag;folder.mkdir(exist_ok=True)
    save(folder/f'fit_{name}_{rep}.csv',out,list(dict.fromkeys(k for r in out for k in r)))
    print(name,rep,[(r['term'],r['law'],round(r['Z'],4),int(r['ess']),round(r['peak'],4),round(r['mode_P'],4)) for r in out],warm.err,warm.normerr,err,time.time()-start,flush=True)
if __name__=='__main__':
    tag,path,source,cases,parts,power=sys.argv[1:7]
    case=cases.split(',');fold=parts.split(',')
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(case)*len(fold))
    k,i=divmod(j,len(fold))
    run(tag,path,source,case[k],fold[i],rep,int(power))
