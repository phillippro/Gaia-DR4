"""Use the Gemini nights as a withheld test, then update the joint fit.

Only Aa-Ab enter from Gemini. Calibration of the wide vector is too
uncertain for an independent measurement of B. Evaluate shifts on the
imaging dates as well as at the Gaia epochs. Condition on the same
Keck-only importance draws as us_short.py, always with the correction
for a putative short-period contribution on Aa.
"""
from us_short import *
NEW=AO/'niri'
FITS=NEW/'joint'
DATA=rd(NEW/'epochs.csv')
TESTS='base tight weak model odd kernel psf tied header flat uniform'.split()
def catalog(method):
    lab='base'if method in ('weak','tight','uniform')else method
    pos=np.array([[float(r[lab+'_'+c])for c in 'EN']for r in DATA])
    # Systematic floors in mas per coordinate. The estimates from
    # dither scatter and PSF spread are not independent repeat visits.
    spread=np.array([float(r['spread']) for r in DATA])
    jitter=np.array([float(r['dither_max'])/np.sqrt(float(r['locations']))for r in DATA])
    white=np.sqrt(4.**2+jitter**2+(.5*spread)**2)
    if method=='uniform':white[:]=5.
    year=np.array([r['year']for r in DATA])
    S=np.diag(white**2)+2.5**2+3.5**2*(year[:,None]==year[None,:])
    if method=='tight':S*=.25
    elif method=='weak':S*=4.
    return pos,S
def quad(K,r):
    return np.sum((K@r)*r,axis=(1,2))
def lmean(x):
    return logsumexp(x)-np.log(len(x))
def run_update(tag,mode,rep,power,code='gauss',mass=49.,low=2.,high=300.,full=True):
    FITS.mkdir(exist_ok=True)
    s=Data('main','main')
    metric=Metric(s,code)
    t,z,sd=series('main')
    C=np.diag(sd**2)+.6**2*np.outer([0,1,1,1],[0,1,1,1]);S=np.linalg.inv(C)
    tm=np.array([(float(r['tcb'])-REF)/Y for r in DATA])
    U,p,m,ix,seed=pools(tag+'_'+mode+'_'+str(mass)+'_'+code,rep,power,'main','deep','main',19)
    n=len(p);F=invmass(U[:,1]);beta=light_fraction(U,code)
    width=27.+53.*U[:,3];b=mass*np.ones(n)
    xA,ma,aa,inner=orbit(U[:,4:11],m*(1.-F)*J,'broad',2.,300.,'A')
    xB,mb,ab,outer=orbit(U[:,11:18],b,mode,low,high,'B')
    per=((p[:,0]**2)*m)**(1./3.)*(1.-p[:,1])
    guard=per/inner
    mir=per/(((xB[:,0]**2)*m*(1.-F))**(1./3.)*(1.+xB[:,1]))
    names=['null','A','B','AB','copyA','copyB']
    logs={k:np.empty(n) for k in names}
    new=np.empty((n,len(tm),2));A=np.empty_like(new);B=np.empty_like(new)
    err=0.
    for i in range(0,n,768):
        h=slice(i,i+768);T0=np.r_[s.t,s.tim,tm]
        ref=predict(p[h],T0);a=predict(xA[h],T0);g=predict(xB[h],T0)
        new[h]=ref[:,-len(tm):]
        A[h]=a[:,-len(tm):]
        B[h]=g[:,-len(tm):]
        d=slice(s.N,s.N+len(t))
        delta=z[None]-ref[:,d]
        center=project(ref[:,:s.N],s.U)
        u=project(a[:,:s.N],s.U);v=project(g[:,:s.N],s.U)
        for k in names:
            ua=u if k in ('A','AB')else -v if k=='copyA'else None
            ub=v if k in ('B','AB','copyB')else None
            cl=a[:,d]if k in ('A','AB')else -g[:,d]if k=='copyA'else None
            y=scene(s,center,F[h],beta[h],width[h],code,ua,ub)
            if i==0:
                err=max(err,metric.validate(y))
                if k=='null':zero=y.copy()
                if k=='A':assert np.max(abs(y[:,s.b]-zero[:,s.b]))<1.e-8
                if k=='B':assert np.max(abs(y[:,s.a]-zero[:,s.a]))<1.e-8
                if k=='copyA':mirror=y[:,s.w].copy()
                if k=='copyB':assert np.max(abs(y[:,s.w]-mirror))<1.e-8
            corr=0. if cl is None else -np.sum((delta+.5*cl)*(S@cl),axis=(1,2))
            if i==0 and cl is not None:
                err=max(err,max(abs(corr-.5*(quad(S,delta)-quad(S,delta+cl)))))
            raw=logs['B'][h]if k=='copyB'else logsumexp(metric.full(y),axis=1)
            logs[k][h]=raw+corr
    truth=dict(tag=tag,code=code,mode=mode,mass=mass,low=low,high=high,rep=rep,n=n,seed=seed)
    delta=[];stats=[]
    variants=TESTS if full else ['base']
    for version in ['keck']+variants:
        lab='base'if version=='keck'else version
        pos,V=catalog(lab)
        M=np.linalg.inv(V)
        free=new-pos[None,:,:]
        lognorm=-len(tm)*np.log(T)-np.linalg.slogdet(V)[1]
        a0=-.5*quad(M,free)+lognorm
        aA=-.5*quad(M,free-A)+lognorm
        aM=-.5*quad(M,free+B)+lognorm
        L=np.linalg.cholesky(V)
        for ob,values in ((free,a0),(free-A,aA),(free+B,aM)):
            check=np.linalg.inv(L)@ob[:80]
            err=max(err,np.max(abs(-.5*np.sum(check*check,axis=(1,2))+lognorm-values[:80])))
        if version=='base':
            # Withheld predictions are computed under the respective
            # pre-Gemini likelihood. No prior orbit penalty on any
            # additional body in these no-signal posterior checks.
            for typ,G in [('imaging',np.zeros(n)),('joint',logs['null'])]:
                w=np.exp(G-logsumexp(G))
                for j,r in enumerate(DATA):
                    d=new[:,j,:]
                    point=dict(**truth,condition=typ,date=r['date'],observed_E=pos[j,0],observed_N=pos[j,1],
                          noise=np.sqrt(V[j,j]),rms=np.sqrt(w@np.sum((d-pos[j])**2,1)),logpred=lmean(G+a0)-lmean(G))
                    for k,val in [('E',d[:,0]),('N',d[:,1]),('sep',np.linalg.norm(d,axis=1)),
                             ('PA',np.degrees(np.arctan2(*d.T))%360.),('dist',np.linalg.norm(d-pos[j],axis=1))]:
                        qstats(point,k,val,w)
                    stats.append(point)
        for k in names:
            extra=(aA if k in ('A','AB')else aM if k=='copyA'else a0)
            prop=mir if k.startswith('copy')else guard
            L=logs[k]+(0. if version=='keck'else extra)
            good=np.where(prop>=5.,L,-np.inf)
            w=np.exp(good-logsumexp(good));W=np.bincount(ix,weights=w)
            x=dict(**truth,variant=version,model=k,ln=lmean(good),ln8=lmean(np.where(prop>=8.,L,-np.inf)),
                 no_guard=lmean(L),pass5=np.mean(prop>=5.),ess=1./(w@w),essOuter=1./(W@W),maxWeight=w.max(),
                 validation=err,ln0=lmean(a0))
            if k=='null':
                for name,values in zip(['period','massAb','beta','width','ecc'],[p[:,0],m*F*J,beta,width,p[:,1]]):
                    qstats(x,name,values,w)
            delta.append(x)
        print(rep,mode,version,[(k['model'],round(k['ln']-delta[-6]['ln'],4))for k in delta[-6:]],int(delta[-6]['ess']),err,flush=True)
    assert err<1.e-6
    stem=f'{tag}_{code}_{mode}_{int(mass)}_{rep}.csv'
    save(FITS/('joint_'+stem),delta)
    save(FITS/('held_'+stem),stats)
if __name__=='__main__':
    tag,power,models,codes,masses,lo,hi,level=sys.argv[1:9]
    cases=[(m,c,float(n)) for m in models.split(',')for c in codes.split(',')for n in masses.split(',')]
    i,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(cases))
    m,c,n=cases[j]
    run_update(tag,m,i,int(power),c,n,float(lo),float(hi),level=='all')
