"""Prospective discriminating observations for CD−35 2722 B.
Optimize on one fit, simulate the second fit with independent period and noise draws.
Photocentre motion is tied to the resolved B velocities for the physical models.
"""
from projection import *
import synthesis as sy
from scipy.linalg import helmert
from scipy.stats import rankdata
def read_post(case,model,rep):
    with np.load(F/('physical_%s_%s_%s.npz'%(case,model,rep))) as z:
        return tuple(z[k] for k in ('meta','x','g'))
def mixdraw(kind,rep,n,rng):
    a,b=sy.comp()
    _,weights=sy.weights(sy.mixture(.1),kind,rep,a)
    counts=rng.multinomial(n,list(weights.values()))
    pool=[]
    for case,m in zip(weights,counts):
        if not m:continue
        vec=read_post(case,kind,rep)
        take=rng.choice(len(vec[0]),m,replace=m>len(vec[0]))
        pool.append([v[take] for v in vec])
    return tuple(np.vstack(w) for w in zip(*pool))
def project(t,vec,kind,rng):
    meta,x,g=vec
    n=len(meta)
    y,lnp,el=kepler(t,meta[:,:8])
    assert np.all(lnp>-1.e80)
    co=meta[:,13];ang=meta[:,14];p=meta[:,4]
    ref=motion(t-T[0],x,g,co,ang,kind)
    rv=motion(t-T[0],x,g,co,ang,kind,True)
    y[:,:,:2]+=ref*p[:,None,None]
    y[:,:,2]*=1.-meta[:,10,None]/(MJ*meta[:,7,None])
    y[:,:,2]+=rv
    st=1./(S[None,:]**2+x[:,4,None]**2)
    gam=((V-y[:,:len(V),2])*st).sum(1)/st.sum(1)+rng.normal(size=n)/np.sqrt(st.sum(1))
    y[:,:,2]+=gam[:,None]
    return y
def orbital_checks(meta,x,g):
    # Independent derivative of the line of sight coordinate for a subset.
    a=np.arange(min(len(x),50))
    p,q,e,ph,j=x[a].T;v=g[a];time=T-T[0]
    def z(t):
        M=TAU*(t[None,:]/p[:,None]+ph[:,None]);E=M.copy()
        for i in range(15):E-=(E-e[:,None]*np.sin(E)-M)/(1.-e[:,None]*np.cos(E))
        R=(p[:,None]*86400./TAU)*np.sqrt(1.-e[:,None]**2)
        return R*(v[:,0,None]*np.sin(E)*np.sqrt(1.-e[:,None]**2)-v[:,1,None]*(np.cos(E)-e[:,None]))
    h=.0001
    difference=(z(time+h)-z(time-h))/(2*h*86400.)-motion(time,x[a],v,meta[a,13],meta[a,14],'E',True)
    assert np.max(abs(difference))<2.e-5
    print('largest velocity derivative error',abs(difference).max(),flush=True)
def put(v,label,x):
    v.update({label+str(q):w for q,w in zip(['05','16','50','84','95'],np.percentile(x,[5,16,50,84,95]))})
def summary():
    rng=np.random.default_rng(209231)
    props=[];hold=[];extra=[]
    with np.load(D/'astro'/'cd_astrometry.npz') as z:d=dict(z)
    t=np.r_[T,d['g_jd']]
    for kind in ['null','E','CC','EC','C']:
        for case in ['mixture','noG','only1','only2','scans','both_loose','both_mid']:
            if kind=='C' and case in ['only1','only2','both_mid']:continue
            blocks=[(mixdraw(kind,r,6144,rng) if case=='mixture' else read_post(case,kind,r)) for r in (0,1)]
            vec=tuple(np.vstack(w) for w in zip(*blocks));meta,x,g=vec
            if kind=='E' and case=='mixture':orbital_checks(meta,x,g)
            z=dict(zip(FIELDS,meta.T));f=z['f']
            z.update(q=f/(1.-f),i_folded=np.degrees(np.arccos(abs(z['cosi']))),jitter=x[:,4],
                e=x[:,2],a_inner_AU=np.cbrt((z['mb']/MJ)*(z['P']/YR)**2),
                m_sini=z['ms']*np.sqrt(1.-z['cosi']**2))
            for label in ('plx','mtot','mb','a','ewide','alpha','P','P2','K','ms','m_sini','i_folded','jitter','e','q','a_inner_AU'):
                row=dict(model=kind,case=case,property=label)
                put(row,'v',z[label]);props.append(row)
            if case not in ['noG','only1','only2']:continue
            model=project(t,vec,kind,rng)[:,len(T):,:2]
            for j in range(2):
                if case=='only'+str(j+1):continue
                # Predict the *measured* position including the conditional mean and
                # covariance of a shared 0.15 mas instrument offset after one night.
                def cov(i):
                    a,b=d['g_sig'][i];k=d['g_rho'][i]*a*b
                    return np.array([[a*a,k],[k,b*b]])+np.eye(2)*.1**2
                common=np.eye(2)*.15**2
                pred=model[:,j].copy()
                C=cov(j)+common
                if case!='noG':
                    gain=common@np.linalg.inv(common+cov(1-j))
                    pred+=(d['g_xy'][1-j]-model[:,1-j])@gain.T
                    C-=gain@common
                S0=np.cov(pred.T)+C
                observed=d['g_xy'][j];mu=pred.mean(0);r=observed-mu
                d2=r@np.linalg.solve(S0,r)
                row=dict(model=kind,fit=case,held_mjd=d['g_mjd'][j],east=observed[0],north=observed[1],
                        mean_east=mu[0],mean_north=mu[1],error_east=r[0],error_north=r[1],
                        predictive_E=np.sqrt(S0[0,0]),predictive_N=np.sqrt(S0[1,1]),distance_mas=np.linalg.norm(r),
                        mahalanobis=np.sqrt(d2))
                sim=pred+rng.multivariate_normal([0.,0.],C,len(pred))
                row['fraction_larger']=np.mean(np.einsum('ni,ni->n',(sim-mu)@np.linalg.inv(S0),sim-mu)>=d2)
                row['n']=len(sim)
                put(row,'east',sim[:,0]);put(row,'north',sim[:,1]);hold.append(row)
    save('physical_summary.csv',props);save('held_GRAVITY.csv',hold)
def synthetic_control(name,rep,t,n,rng):
    # Independent RV-only aliases and annual calibration null, conditional on a
    # narrow alias band. These alternatives have no astrometric prediction.
    dims=4
    U=qmc.Sobol(dims,scramble=True,seed=934125+rep).random_base2(18 if name!='annual' else 14)
    j=200.*U[:,0]**2
    if name=='annual':
        basis=lambda t:np.array([180.*f(k*TAU*t/365.25) for k in (1,2) for f in (np.cos,np.sin)]).T
        def design(times,idx):
            B=basis(times-T[0]);return np.broadcast_to(B,(len(U[idx]),*B.shape))
    else:
        a,b={'short':(105.,125.),'long':(285.,365.),'halfyear':(182.625,182.625)}[name]
        p=a*(b/a)**U[:,1];ecc=.6*U[:,2];phase=U[:,3]
        def design(times,idx):return orbit(times-T[0],p[idx],ecc[idx],phase[idx])*250.
    L=np.zeros(len(j))
    for lo in range(0,len(j),2048):
        sl=slice(lo,lo+2048)
        L[sl]=like(V,S,j[sl],design(T,sl))+np.log(2.*U[sl,0])
    w=np.exp(L-logsumexp(L));ix=rng.choice(len(w),n,p=w)
    _,C,R,Z,loc,W=like(V,S,j[ix],design(T,ix),True)
    v=np.linalg.solve(C.transpose(0,2,1),(R+rng.normal(size=R.shape))[...,None])[...,0]
    gamma=loc-(v*Z).sum(1)+rng.normal(size=n)/np.sqrt(W)
    mean=gamma[:,None]+np.einsum('nki,ni->nk',design(t,ix),v)
    return mean,j[ix],1./(w@w)
def covm(v,err):
    s,j=v
    return s.mean(0),np.cov(s.T)+np.eye(s.shape[1])*(err**2+np.mean(j*j))
def extract(stat,idx,sep=False):
    x,V=stat
    if sep:
        assert len(idx)==6
        # Different zero points each observing year for the three paired visits.
        H=np.kron(np.eye(2),helmert(3))
    else:H=helmert(len(idx))
    return H@x[idx],H@V[np.ix_(idx,idx)]@H.T,H
def affinity(a,b):
    x,S,_=a;y,C,_=b;V=.5*(S+C)
    ld=lambda A:np.linalg.slogdet(A)[1]
    d=.125*(x-y)@np.linalg.solve(V,x-y)+.5*ld(V)-.25*(ld(S)+ld(C))
    return 1.-np.exp(-d)
def logpdf(y,stat):
    mu,V,H=stat;L=np.linalg.cholesky(V)
    v=np.linalg.solve(L,H@y.T-mu[:,None])
    return -.5*np.sum(v*v,axis=0)-np.log(np.diag(L)).sum()
def score(stats,idx,sep=False):
    m={k:extract(v,idx,sep) for k,v in stats.items()}
    return np.mean([affinity(m['E'],m[h]) for h in m if h!='E'])
def select(d,train):
    t=np.array([float(r['bjd']) for r in d])
    v=np.array([float(r['berv']) for r in d])
    parts={}
    key=np.array([r['calendar'] for r in d])
    early=np.flatnonzero(key<'2027-06')
    year=np.flatnonzero((key>'2027-07')&(key<'2028-06'))
    pairs=[]
    for i in year:
        j=abs(t-t[i]-365.25).argmin()
        if abs(t[j]-t[i]-365.25)<2.5 and abs(v[j]-v[i])<.75:pairs.append([i,j])
    stats={k:covm(val,60.) for k,val in train.items()}
    def maximize(pool,n,cut,paired=False):
        def use(seq):return sorted(sum([pool[i] for i in seq],[]))
        def value(seq):
            idx=use(seq)
            if min(np.diff(t[idx]))<cut:return -1.
            x=score(stats,idx)
            if paired and len(idx)==6:x=.65*x+.35*score(stats,idx,True)
            return x
        ids=list(range(len(pool)))
        if paired:seq=[max((value([i]),i) for i in ids)[1]]
        else:seq=list(max((value([i,j]),(i,j)) for i in ids for j in ids if j>i)[1])
        while len(seq)<n:seq.append(max((value(seq+[i]),i) for i in ids)[1])
        for _ in range(5):
            prior=value(seq)
            for a in range(n):
                seq.pop(a);seq.insert(a,max((value(seq+[i]),i) for i in ids)[1])
            if value(seq)<prior+.00001:break
        return use(seq)
    out={'immediate4':maximize([[i] for i in early],4,8.),
         'season6':maximize([[i] for i in year],6,10.),
         'repeat6':maximize(pairs,3,12.,True)}
    dates=t[year]
    out['uniform6']=[year[np.argmin(abs(dates-x))] for x in np.linspace(dates.min(),dates.max(),6)]
    return out
def dates():
    rng=np.random.default_rng(828457)
    pool=[r for r in sy.rows('site.csv') if float(r['hours'])>2. and float(r['alt'])>45.]
    # Preserve a 365-day pair even across leap day.
    t=np.array([float(r['bjd']) for r in pool]);sel=sorted(set(list(range(0,len(t),4))+[int(abs(t-y-365.25).argmin()) for y in t[::4]]))
    pool=[pool[i] for i in sel];t=t[sel]
    print('n dates',len(pool),flush=True)
    def make(r,n):
        orbitals={};ctrl={};sky={}
        for k in ['E','C','CC','EC','null']:
            vec=mixdraw(k,r,n,rng)
            y=project(np.r_[T,t],vec,k,rng)[:,len(T):]
            orbitals[k]=(y[:,:,2].copy(),vec[1][:,4].copy());sky[k]=y[:,:,:2].copy()
        for k in ['annual','short','long','halfyear']:
            mu,j,ess=synthetic_control(k,r,t,n,rng)
            print(k,'ESS',round(ess,2),flush=True)
            ctrl[k]=(mu,j)
        return {**orbitals,**ctrl},sky
    train,_=make(0,3072);del _
    schedules=select(pool,train)
    print(schedules,flush=True)
    test,sky=make(1,6144);results=[];out=[];diff=[]
    for name,idx in schedules.items():
        for j,i in enumerate(idx):
            ref=idx[0]
            if name=='repeat6' and j>=3:ref=idx[j-3]
            for k,(val,jit) in test.items():
                r=dict(plan=name,index=j+1,model=k,**pool[i])
                put(r,'velocity',val[:,i]);put(r,'difference',val[:,i]-val[:,ref])
                r['reference']=pool[ref]['calendar'];r['delta_berv']=float(pool[i]['berv'])-float(pool[ref]['berv'])
                if k in sky:
                    for m,lab in enumerate(['east','north']):
                        put(r,lab,sky[k][:,i,m]);put(r,'d'+lab,sky[k][:,i,m]-sky[k][:,ref,m])
                out.append(r)
        for error in [35.,60.,100.,150.]:
            stats={k:covm(v,error) for k,v in train.items()}
            val={k:a[:,idx]+rng.normal(size=(len(a),len(idx)))*np.hypot(b[:,None],error) for k,(a,b) in test.items()}
            for sep in ([False,True] if name=='repeat6' else [False]):
                s={k:extract(v,idx,sep) for k,v in stats.items()}
                for k in test:
                    if k=='E':continue
                    def vote(y):return logpdf(y,s['E'])-logpdf(y,s[k])
                    a,b=vote(val['E']),vote(val[k])
                    p=(a>0.).mean();q=(b<0.).mean();n=len(a)
                    auc=(rankdata(np.r_[a,b])[:n].sum()-n*(n+1.)/2.)/(n*n)
                    results.append(dict(plan=name,n_dates=len(idx),epoch_error=error,offset_count=1+int(sep),
                       test=k,n=n,sensitivity=p,specificity=q,balanced=.5*(p+q),auc=auc,
                       mc_se=.5*np.sqrt((p*(1.-p)+q*(1.-q))/n)))
    save('schedule.csv',out);save('prospects.csv',results)
if __name__=='__main__':summary();dates()
