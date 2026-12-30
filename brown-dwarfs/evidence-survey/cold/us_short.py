"""Test a satellite of USco 1610 B in the presence of the known Aa-Ab pair.

Ao rotates in the direct images and the scan direction changes as well.
A dark short-period perturbation of Aa moves both measured separations,
changes its location in the blend, and contributes to the A absolute
track. A short perturbation of B affects the wide pair and B alone.
The total mass of each sub-system remains fixed, including on the null.
"""
from us_fit import *
from scipy.linalg import block_diag
RES=US/'short'
RJ=71492./149597870.7
def orbit(X,m,mode,bmin,bmax,M='B'):
    # m in total Jupiter masses. X includes all random dimensions for
    # this short orbit. The prior is independent of the imaged elements.
    P=bmin*(bmax/bmin)**X[:,0]
    if mode=='ratio':
        q=.001*100.**X[:,1];f=q/(1.+q)
    elif mode=='big':f=13.**X[:,1]/m
    elif mode=='broad':f=.03*(13./.03)**X[:,1]/m
    elif mode=='high':f=5.*(13./5.)**X[:,1]/m
    else:raise ValueError(mode)
    assert min(f)>0 and max(f)<1.
    a=((P/Y)**2*m/J)**(1./3.)
    contact=3.*RJ if M=='B'else 2.5*695700./149597870.7
    lim=np.minimum(1.-contact/a,.70)
    assert min(lim)>0
    e=lim*X[:,2];c=2.*X[:,3]-1.
    v=T*X[:,4];w=T*X[:,5]
    p,h=np.cos(v),np.sin(v);g,b=np.cos(w),np.sin(w)
    alpha=PLX*a*f
    r=alpha[:,None]*np.c_[p*g-h*c*b,h*g+p*c*b,-p*b-h*c*g,-h*b+p*c*g]
    return np.c_[P/Y,e,X[:,6]-.5,r],m*f,alpha,a*(1.+e)
def run(tag,op,mode,code,rep,pow2,masscase,bmin,bmax):
    source='deep';image='main'
    s=Data(op,image);metric=Metric(s,code)
    t,z,sd=series(image)
    C=np.diag(sd**2)+.6**2*np.outer([0,1,1,1],[0,1,1,1])
    sig=np.linalg.inv(C)
    U,p,m,ix,seed=pools(tag,rep,pow2,op,source,image,19)
    n=len(p);F=invmass(U[:,1]);beta=light_fraction(U,code)
    width=27.+53.*U[:,3];b=masscase*np.ones(n)if masscase else 20.*4.**U[:,18]
    xA,ma,aa,inner=orbit(U[:,4:11],m*(1.-F)*J,'broad',2.,300.,'A')
    # Reserve independent dimensions for B and its mass when randomized.
    xB,mb,ab,outer=orbit(U[:,11:18],b,mode,bmin,bmax,'B')
    per=((p[:,0]**2)*m)**(1./3.)*(1.-p[:,1])
    guard=per/inner
    mirmax=((xB[:,0]**2)*m*(1.-F))**(1./3.)*(1.+xB[:,1])
    mirror=per/mirmax
    # Signs in the two relative observables differ for the mirror.
    H=['null','A','B','AB','copyA','copyB']
    logs={k:np.empty(n)for k in H};raw={k:np.empty(n)for k in H}
    err=0.
    for i in range(0,n,1024):
        h=slice(i,i+1024);times=np.r_[s.t,s.tim]
        ref=predict(p[h],times);a=predict(xA[h],times);bpos=predict(xB[h],times)
        delta=z[None]-ref[:,s.N:]
        proj=project(ref[:,:s.N],s.U)
        ashift=project(a[:,:s.N],s.U);bshift=project(bpos[:,:s.N],s.U)
        def calc(u,v,cl):
            # Ab−Aa changes by −u at each of the four close images.
            change=0. if cl is None else -np.sum((delta+.5*cl)*(sig@cl),axis=(1,2))
            y=scene(s,proj,F[h],beta[h],width[h],code,u,v)
            return y,change
        zero,_=calc(None,None,None)
        for k in H:
            ua=ashift if k in ('A','AB')else (-bshift if k=='copyA'else None)
            ub=bshift if k in ('B','AB','copyB')else None
            cl=a[:,s.N:]if k in ('A','AB')else (-bpos[:,s.N:]if k=='copyA'else None)
            y,change=calc(ua,ub,cl)
            if i==0:
                if cl is not None:
                    chi=lambda v:np.sum(v*(sig@v),axis=(1,2))
                    err=max(err,max(abs(.5*(chi(delta)-chi(delta+cl))-change)))
                if k=='copyA':mir=y[:,s.w].copy()
                if k=='copyB':assert np.all(abs(y[:,s.w]-mir)<1.e-10)
                if k=='B':assert np.max(abs(y[:,s.a]-zero[:,s.a]))<1.e-10
                if k=='A':assert np.max(abs(y[:,s.b]-zero[:,s.b]))<1.e-10
                err=max(err,metric.validate(y))
            if k=='copyB':L=raw['B'][h]
            else:L=logsumexp(metric.full(y),axis=1)
            raw[k][h]=L;logs[k][h]=L+change
    assert err<1.e-6
    out=[];bands=[]
    for k in H:
        # The paired tests share the support of both assignment models.
        g=guard if k not in ('copyA','copyB')else mirror
        keep=g>=5.
        h=np.where(keep,logs[k],-np.inf)
        w=np.exp(h-logsumexp(h));W=np.bincount(ix,weights=w)
        log=lambda r:logsumexp(r)-np.log(n)
        base=np.where(keep,logs['null'],-np.inf)
        aux=dict(tag=tag,rep=rep,mode=mode,code=code,option=op,bmass=masscase,plo=bmin,phi=bmax,branch=k)
        info=dict(**aux,n=n,seed=seed,ln=log(h),base=log(base),ln8=log(np.where(g>=8.,logs[k],-np.inf)),
          all=log(logs[k]),withoutCloseUpdate=log(np.where(keep,raw[k],-np.inf)),support=np.mean(keep),
          ess=1./(w@w),essOuter=1./(W@W),maxw=w.max(),verify=err)
        for key,x in dict(mA=ma,mB=mb,aA=aa,aB=ab,pA=xA[:,0]*Y,pB=xB[:,0]*Y).items():qstats(info,key,x,w)
        out.append(info)
        if k in ('null','A','B','AB'):
            for lo,hi in ((.5,2.),(2.,10.),(10.,40.),(40.,100.),(100.,300.)):
                for mlo,mhi in ((0.,1.),(1.,5.),(5.,13.0001)):
                    ok=keep&(mb>=mlo)&(mb<mhi)&(xB[:,0]*Y>=lo)&(xB[:,0]*Y<hi)
                    if not ok.any():continue
                    v=np.exp(h[ok]-logsumexp(h[ok]))
                    bands.append(dict(**aux,lo=lo,hi=hi,mlo=mlo,mhi=mhi,n=ok.sum(),ln=log(h[ok]),ess=1./(v@v),maxw=max(v)))
        print(tag,mode,op,rep,k,info['ln'],info['ln']-info['base'],info['ess'],flush=True)
    RES.mkdir(exist_ok=True,parents=True)
    stem=f'{tag}_{op}_{mode}_{code}_{int(masscase)}_{rep}.csv'
    save(RES/('short_'+stem),out);save(RES/('bands_'+stem),bands)
if __name__=='__main__':
    tag,opts,models,codes,masses,lo,hi,pwr=sys.argv[1:9]
    cases=[(a,b,c,int(d))for a in opts.split(',')for b in models.split(',')for c in codes.split(',')for d in masses.split(',')]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    a,b,c,d=cases[i%len(cases)]
    run(tag,a,b,c,i//len(cases),int(pwr),d,float(lo),float(hi))
