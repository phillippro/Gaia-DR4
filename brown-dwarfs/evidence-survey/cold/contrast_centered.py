"""Two distinct questions at identical relative astrometry.

1. If an orbit of known apparent size and orientation had been measured,
   on which object could it lie? Marginalize both radial signs on A.
2. Can the actual measurements detect it against no additional body,
   even with the period and every orbital coordinate supplied?

Neither experiment uses a fitted orbit of B to define the injections.
Use the full nuisance tangent of the known host orbit with common changes
in absolute sky position and velocity. Unknown instrument offsets, the
two proper motions, parallax, correlated astrometry and accelerations
are fitted in each whitened subspace. Jitter is varied between replicates.
"""
from residual_path import *
from scipy.special import ndtr
from scipy.linalg import block_diag
from scipy.stats import norm
KALPHA=norm.ppf(.99)
def clip32():
    skipped,=vf.rd(HERE/'near/repeats_survey.csv')
    orig=ll.scans
    def data(k,tags):
        rows,meta,cm=orig(k,tags)
        keep=[j for j,r in enumerate(meta)if r['transit_id']!=skipped['omit']]
        assert len(meta)-len(keep)==1
        aa=[]
        for j in keep:
            y=list(rows[j])
            if j-1 not in keep:y[9]=0.
            aa.append(y)
        return aa,[meta[j]for j in keep],cm
    ll.scans=data
def model(key,case,frame,rep,rg):
    if key=='w32':clip32()
    h=build(key,frame);d=vf.dataset(key,case)
    base=key not in ('w20','w25','w27','w32')
    if base:
        if key=='w03'and frame=='nohip':
            with np.load(vf.STORE/'change3'/f'w03_base_nohip_free_nohip_{rep%6}.npz')as v:
                i=rg.integers(len(v['x']));z=v['z'][i];ref=v['keep'][i];x=v['x'][i]
                m=v['mass'][i];ms=v['star'][i]
            jit=d.loglike(d.v-vf.rv(d.t,x[None,:]),rg.random((1,d.nj)))[1][0]
        else:
            f=fromaligned if key=='w14'else anchor
            rec,_,_=f(key,frame,case,rep%(10 if key=='w14'and case=='check'and frame=='orbitacc'else 4 if key=='w14' or (key=='w07' and frame not in ('nohip','orbitacc')) else 6),1,rg)
            z=rec['z'][0];x=rec['x'][0];ref=rec['keep'][0];jit=rec['jit'][0]
            m=rec['mass'][0];ms=rec['star'][0]
        assert abs(axis_factor(frame)-1.)<1.e-10
    else:
        raw,current,_,_,_=null(h,rg.random(1))
        z=raw[0];ref=current[0];x=None;m=0.;ms=starmass(key,np.array([rg.random()]))[0]
        jit=d.loglike(d.v[None,:],rg.random((1,d.nj)))[1][0]
        ids=[j for j,r in enumerate(d.rows)if r.get('timing','')=='JD_day']
        if ids:d.t[ids]+=rg.random(len(ids))-.5
    B=75. if key=='w02'else float(systems[key]['fiducial_B_jupiter'])
    return h,d,z,x,m,ms,ref,jit,B
def derivatives(h,d,x,z,pi):
    skyrows=h.ng
    if x is None:return np.zeros((skyrows,0)),np.zeros((d.n,0)),0.
    g=rl.Orb(d)
    p=g.coords(x)
    cc,om=z[6:8]
    a=np.r_[p,cc,om]
    def eval0(a):
        astro=g.decode(a[:5][None,:])[0]
        sky=stellar(astro[None,:],a[5:6],a[6:7])[0]
        t,u,v,_,_,_,_,b,gp,_,_=h.data.T
        # Work close to the timing reference to avoid subtracting
        # absolute Julian dates twice in numerical derivatives.
        phase=(g.lam+a[1]*g.step[1]-astro[3])/T
        sky[2]=(vf.tdb(ll.JD)-g.epoch)/astro[0]+phase
        astro[2]=-phase*astro[0]
        pos=check.orbit(t,*sky[:3])[0]@check.matrix(sky).T
        m=pi*gp*(1.-b)*(pos[:,0]*u+pos[:,1]*v)
        return np.r_[m,vf.rv(d.t-g.epoch,astro[None,:])[0]]
    step=np.r_[np.full(5,.0001),min(.000002,.05*(1.-abs(cc))),.000002]
    def columns(s):return np.array([(eval0(a+u)-eval0(a-u))/(2.*q)for u,q in zip(np.diag(s),s)]).T
    J0=columns(step);J=columns(step*.5)
    err=np.max(np.linalg.norm(J-J0,axis=0)/(1.+np.linalg.norm(J,axis=0)))
    assert err<.00002,(h.key,err)
    return J[:skyrows],J[skyrows:],err
def basis(A):
    s=np.linalg.norm(A,axis=0)
    X=A[:,s>0.]/s[s>0.]
    u,q,_=np.linalg.svd(X,full_matrices=True)
    rank=sum(q>1.e-10*q[0])
    W=u[:,rank:].T
    assert np.max(abs(W@X))<2.e-9
    return W,rank
def calibrate(h,d,z,x,ref,jit):
    p=ref[1];assert p>0.
    h.model=int(x is not None)
    h.u[14:28]=z[2:16]
    D,y,C=h.design(np.log(z[:2]/.006)/9.)
    w=solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True)
    P=np.eye(h.extra,D.shape[1])
    A=np.vstack((w@D,P))
    S=np.vstack((w[:,:h.ng],np.zeros((h.extra,h.ng))))
    linear,r=basis(A)
    res=linear@np.r_[w@y,np.zeros(h.extra)]
    qr=abs(res@res-ref[2])
    assert qr<2.e-5,(h.key,qr)
    R=block_diag(*[solve_triangular(np.linalg.cholesky(g.C+j*j*g.R),np.eye(g.n),lower=True)for g,j in zip(d.groups,jit)])
    L=np.column_stack([np.array([r['site']==k for r in d.rows])for k in d.sites])
    astro,rv,err=derivatives(h,d,x,z,p)
    J=S@astro;F=R@rv
    # Retain the common primary orbit derivatives in the joint likelihood.
    X=block_diag(A,R@L)
    W,r=basis(np.c_[X,np.vstack((J,F))])
    Z=W@block_diag(S,R);n=h.ng
    T1,q=basis(np.c_[A,J])
    U1=T1@S
    T2,r2=basis(np.c_[R@L,F]);U2=T2@R
    # Independent flat zero points, compared with the dedicated contrast code.
    scaled,_=basis(R@L)
    refvel=scaled@(R@d.v)
    expected=d.inner(d.v[None,:],d.v[None,:],jit[None,:])[0][0]
    agree=abs(refvel@refvel-expected)/(expected+1.)
    assert agree<1.e-7,(h.key,agree)
    # Keep only the primary absolute positions. The nuisance design
    # still includes priors on accelerations and nuisance coefficients.
    take=np.r_[np.flatnonzero(h.data[:,7]==0.),np.arange(h.ng,len(C))]
    wt=solve_triangular(np.linalg.cholesky(C[np.ix_(take,take)]),np.eye(len(take)),lower=True)
    only=np.vstack((wt@np.eye(len(C))[take,:h.ng],np.zeros((h.extra,h.ng))))
    control,_=basis(np.c_[np.vstack((wt@D[take],P)),only@astro])
    Wa=control@only
    assert abs(Wa[:,h.data[:,7]==1.]).max()<1.e-11
    # A given vector cannot be less constrained by adding data and the
    # shared orbital elements than by using disjoint nuisance derivatives.
    return dict(sky=U1,rv=U2,joint=Z,primary=Wa),dict(rank_joint=r,rank_sky=q,rank_rv=r2,qr=qr,jac=err,gls=agree)
def shapes(t,X):
    p,e,phase,a,c,n,w=X.T
    M=T*((t[None,:]/p[:,None]+phase[:,None]+.5)%1.-.5)
    E=M+np.copysign(.85*e[:,None],M)
    for j in range(11):
        step=(E-e[:,None]*np.sin(E)-M)/(1.-e[:,None]*np.cos(E))
        E-=step
        if abs(step).max()<1.e-11:break
    assert abs(E-e[:,None]*np.sin(E)-M).max()<1.e-9
    U=np.cos(E)-e[:,None];V=np.sqrt(1.-e**2)[:,None]*np.sin(E)
    x=U*np.cos(w[:,None])-V*np.sin(w[:,None]);y=U*np.sin(w[:,None])+V*np.cos(w[:,None])
    return a[:,None]*(np.cos(n[:,None])*x-(c*np.sin(n))[:,None]*y),a[:,None]*(np.sin(n[:,None])*x+(c*np.cos(n))[:,None]*y)
def mock(h,d,z,x,m,ms,ref,jit,B,u,mass,p1,p2):
    n=len(u);p=p1*(p2/p1)**u[:,0]
    rel=np.cbrt((B+mass)/J*(p/Y)**2);aa=rel*mass/(B+mass)
    emax=np.clip(1.-3.*.000477895/rel,.001,.7)
    e=u[:,1]*emax;ci=2.*u[:,3]-1.
    X=np.c_[p/(1.-vf.LB),e,u[:,2]-.5,aa,ci,T*u[:,4],T*u[:,5]]
    sv=velocities(X)
    k=sv[:,4]
    # Use the sign-reversed sky displacement on the luminous star.
    A=X.copy();A[:,5]+=np.pi
    Yb=velocities(A)
    # Centre all time differences at the reference epoch. Rounding an
    # absolute epoch to the nearest 0.04 ms can dominate the validation
    # error of a 20 km/s, e=0.7 test orbit with a sub-day period.
    Yb[:,2]=-p*A[:,2]
    mid=d.t-vf.tdb(ll.JD)
    offset=sum(vf.rv(mid+dt*d.exposure,Yb)*wgt for dt,wgt in
            [(-.38729833462,5./18.),(0.,4./9.),(.38729833462,5./18.)])
    t,ex,ey,_,_,_,_,b,scale,_,_=h.data.T
    u0,v0=shapes(t,X)
    ysky=(u0*ex+v0*ey)*(ref[1]*scale)
    st=-ysky*(1.-b);bd=ysky*b
    checkerr=abs(bd-st-ysky).max()
    for i in [0,n//2,n-1]:
        rel0=check.orbit(t,*A[i,:3])[0]@check.matrix(A[i]).T
        checkerr=max(checkerr,abs(rel0[:,:2]+np.c_[u0[i],v0[i]]).max())
    assert checkerr<1.e-7
    ttest=np.array([-9100.,-4000.,-2700.,.1,222.33,2250.12])
    vel=0.
    for j,row in enumerate(A[:6]):
        v0=check.orbit(ttest/(1.-vf.LB),*row[:3])[1]@check.matrix(row)[2]*vf.V*1.e3/(1.-vf.LB)
        vel=max(vel,max(abs(v0-vf.standard(ttest,Yb[j]))))
    assert vel<.0001,(vel,k[:6])
    inside=True if x is None else p<x[0]
    M=ms if x is None else ms+np.where(inside,0.,m/J)
    ma,a1=vf.mphys(p,e,k,M,np.sqrt(1.-ci*ci))
    assert max(abs(aa-a1))<1.e-8
    sa=np.cbrt((M+ma/J)*(p/Y)**2)
    guard=(1.-e)*sa>.006
    if x is not None:
        a0=np.cbrt((ms+m/J)*(x[0]/Y)**2)
        guard&=np.where(inside,5.*sa*(1.+e)<a0*(1.-x[1]),5.*a0*(1.+x[1])<(1.-e)*sa)
    return st,bd,offset,dict(P=p,e=e,mA=ma,K=k,alpha=aa*ref[1],cos=ci,guard=guard.astype(float),both=(guard&(ma<=13.)).astype(float)),checkerr,vel
def sq(X):return np.sum(X*X,1)
def distinguish(a,b,r,rg):
    # Common relative ellipse. The ascending node is unknown, so use
    # the equal mixture of both radial signs. Independent unit-normal
    # draws in the whitened space are used only to classify the host.
    y=rg.normal(size=b.shape)
    db=sq(b);da=sq(a);dr=sq(r)
    plus=b-a-r;minus=b-a+r
    p=sq(plus);m=sq(minus)
    v=np.sum(plus*minus,1)
    s=-np.sum(plus*y,1)-.5*p
    t=-np.sum(minus*y,1)-.5*m
    bf=np.log(2.)-np.logaddexp(s,t)
    l1=np.logaddexp(s+p,t+v)-np.log(2.)
    l2=np.logaddexp(s+v,t+m)-np.log(2.)
    zero=np.sum(b*y,1)-.5*db
    u0=np.sum(a*y,1);v0=np.sum(r*y,1)
    false0=zero-np.logaddexp(u0+v0-.5*sq(a+r),u0-v0-.5*sq(a-r))+np.log(2.)
    yes0=zero+db
    u=.5*(ndtr(np.sqrt(p)*.5)+ndtr(np.sqrt(m)*.5))
    # Power to reject zero at 1% for a supplied template. Also project
    # out one arbitrary signed amplitude of the competing A template.
    live=[]
    for X in [a+r,a-r]:
        g=np.sum(X*b,1)
        live.append(db-g*g/np.maximum(sq(X),1.e-40))
    absorb=np.maximum(0.,np.minimum(*live))
    return dict(SB=np.sqrt(db),SA=np.sqrt(da),SR=np.sqrt(dr),SG=np.sqrt(.5*(p+m)),oracle=u,
        known=ndtr(np.sqrt(db)-KALPHA),sign=ndtr(np.sqrt(absorb)-KALPHA),
        correctB=(bf>0.).astype(float),secureB=(bf>np.log(100.)).astype(float),
        correctA=.5*((l1>0.).astype(float)+(l2>0.).astype(float)),
        wrongB=.5*((l1< -np.log(100.)).astype(float)+(l2< -np.log(100.)).astype(float)),
        force0=(false0>0.).astype(float),force100=(false0>np.log(100.)).astype(float),
        false100=(np.minimum(zero,false0)>np.log(100.)).astype(float),
        true100=(np.minimum(yes0,bf)>np.log(100.)).astype(float),
        identified=(np.minimum(yes0,bf)>0.).astype(float),
        logB=bf,Dp=p,Dm=m)
def run(folder,cfg,rep,power):
    key,case,frame=cfg.split('/')
    seed=vf.nums(f'match_displacements_{folder}_{cfg}_{rep}_{power}')
    rg=np.random.default_rng(seed);n=1<<power
    h,d,z,x,m,ms,ref,jit,B=model(key,case,frame,rep,rg)
    W,ini=calibrate(h,d,z,x,ref,jit)
    base=dict(key=key,rv=case,frame=frame,rep=rep,seed=seed,nA=sum(h.data[:h.nGaia,7]==0.),nB=sum(h.data[:h.nGaia,7]==1.),
              hip=h.ng-h.nGaia,nrv=d.n,star=ms,inner=m,MB=B,plx=ref[1],ja=z[0],jb=z[1],**ini)
    out=[]
    info=[];start=monotonic()
    for p1,p2 in [(.5,10.),(10.,40.),(40.,100.),(100.,300.)]:
        u=qmc.Sobol(6,seed=rg.integers(1,2**31).item()).random_base2(power)
        for mass in [.1,.3,1.,3.,5.,13.]:
            a,b,r,v,par,vel=mock(h,d,z,x,m,ms,ref,jit,B,u,mass,p1,p2)
            U=W['sky'];V=W['rv'];Z=W['joint'];size=h.ng
            asy=a@U.T;bsy=b@U.T;vr=r@V.T
            joint=distinguish(a@Z[:,:size].T,b@Z[:,:size].T,r@Z[:,size:].T,rg)
            sky=distinguish(asy,bsy,0.*bsy,rg);rv=distinguish(0.*vr,0.*vr,vr,rg)
            assert np.max(sky['Dp']+rv['Dp']-joint['Dp'])/max(1.,max(joint['Dp']))<2.e-8
            assert np.max(sky['Dm']+rv['Dm']-joint['Dm'])/max(1.,max(joint['Dm']))<2.e-8
            assert np.max(sky['SB']-joint['SB'])<1.e-7
            star=a@W['primary'].T
            primary=distinguish(star,0.*star,0.*star,rg)
            missing=star.shape[1]==0
            assert not missing and np.max(primary['SB'])<1.e-10
            for mode,diag in [('joint',joint),('sky',sky),('rv',rv),('primary',primary)]:
                dv={**v,**diag}
                for label,use in [('all',np.ones(n,bool)),('planet',v['both']>0.)]:
                    if not use.any():continue
                    q=dict(**base,band=int(p2),lo=p1,hi=p2,mass=mass,q=mass/B,sample=label,mode=mode,n=int(use.sum()),parity=par,vel=vel)
                    for k,t in dv.items():
                        if k in ('Dp','Dm'):continue
                        a0=t[use]
                        if k in ('SG','SB','SR','SA','K','mA','alpha','logB'):
                            q[k+'05'],q[k+'50'],q[k+'95']=np.quantile(a0,[.05,.50,.95])
                        else:q[k]=a0.mean()
                    out.append(q)
    dest=vf.OUT/folder;dest.mkdir(exist_ok=True)
    name=cfg.replace('/','_')+f'_{rep}.csv'
    vf.save(dest/name,out)
    print(name,len(out),n,ref[1],ini,monotonic()-start,flush=True)
if __name__=='__main__':
    folder,cfg,power=sys.argv[1:4];a=cfg.split(',')
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'));rep,j=divmod(i,len(a))
    run(folder,a[j],rep,int(power))

