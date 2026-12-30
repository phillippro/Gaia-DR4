"""Localize a prescribed astrometric orbit with the newly reduced HD 206893 night.

The eight combinations that impose a signal in the primary RVs need an
inclination integral sharply peaked at the two poles. Explicitly integrate
each sign with probability 1/2. Models 0 and 15 are physical B vs A.
The 14 intermediate masks are for decomposing the log likelihood contrast.
All use identical observations and refit the nuisance and wide orbits.
"""
from poles import *
from replaced import replace,directory
assert os.environ.get('BD_LINKS')=='flex'
k='206893'
bands=['base','segment_470_540','fixed277']
# Assign first jobs to physical endpoints. Make task numbering independent
# of whether the remaining two bands are scheduled.
order=[0,15,1,4,3,8,2,7,11,14,13,5,6,9,10,12]
cases_full=[(b,p) for b in order for p in ([1,-1] if b&4 else [0])]
def folder(g,b,p):return 'apport_%d_%02d_%s'%(g,b,('m' if p<0 else 'p' if p>0 else 's'))
def activate(mask,pole,rep):
    if mask&4:
        assert pole
        setcase(mask,pole,rep)
        return Pole
    assert not pole
    sample.Posterior=Signal;Signal.mask=mask
    return Signal
def verify():
    d=replace();m=Model(k,data=d)
    rows=[];rng=np.random.default_rng(728016)
    for g,band in enumerate(bands):
        typ=activate(0,0,0);s=typ(m,'B',1.,band)
        U=rng.uniform(.34,.66,(48,s.dim))
        z,x=s.batch(U,True);x=x[np.isfinite(z)][:10]
        assert len(x)
        err,diff=validate(m,x)
        m0=m.predict(x[0,:m.nw+7],'B')[0]
        for b,p in cases_full:
            cls=activate(b,p,g);T=cls(m,'B',1.,band,s.chart)
            v=T.verify()
            setlinks(m,b)
            y=m.predict(x[0,:m.nw+7],'B')[0]
            delta=np.max(abs((m0-y)[m.icol][np.repeat(d['bb'],2)]))
            assert delta<1.e-7
            rows.append(dict(band=band,mask=b,pole=p,err=err,full=diff,jac=v,rel=delta))
        print(g,err,diff,len(rows),flush=True)
    write('apportion_checked',rows)
def fit(idx,rep):
    g,t=divmod(idx,len(cases_full));b,p=cases_full[t]
    cls=activate(b,p,rep);pr=bands[g]
    sample.run(k,2,8356170+idx*10+rep,[630,745,925][rep],['rwalk','rslice','rwalk'][rep],
               [1.,.94,1.065][rep],pr,None,folder(g,b,p),.060,78+9*rep,data=replace())
def analyze(g,nrep):
    m=Model(k,data=replace());s=m.nw
    rows=[];vv=[];energies={};refdir=directory(k,'bracket',0)
    _,_,_,null,bZ,bE=load(k,0,[refdir],3)
    for b in order:
        z=[];q=[];x=[];W=[]
        for u,p in cases_full:
            if b!=u:continue
            X,M,w,l,Z,E=load(k,2,[folder(g,b,p)],nrep)
            assert len(Z)==nrep
            z.append(Z);q.append(E);x.append(X);W.append(np.log(w)+l)
            for j,(r,e) in enumerate(zip(Z,E)):
                rows.append(dict(group=g,band=bands[g],mask=b,pole=p,rep=j,lnZ=r,err=e,null=null,repnull=bZ[j]))
        X=np.concatenate(x);w=probability(np.concatenate(W))
        val=np.array(z)
        logs=logsumexp(val,axis=0)-np.log(len(z));allz=logsumexp(logs)-np.log(nrep)
        r=dict(group=g,band=bands[g],mask=b,lnZ=allz,ln0=allz-null,spread=np.ptp(logs),
               sigma=np.linalg.norm(q)/val.size,ess=ess(w),maxw=w.max(),nrep=nrep)
        for j,l in enumerate(logs):r['rep%d'%j]=l
        f=np.exp(X[:,s+1]);mA=f*scale(X,s);mB=f*X[:,13];P=np.exp(X[:,s])
        alpha=f*X[:,15]*np.cbrt((X[:,13]/MJ)*(P/YR)**2)
        sini=np.sqrt(1.-X[:,s+3]**2);K=2.*np.pi*alpha*AU/(X[:,15]*P*86400.)*sini/np.sqrt(1.-X[:,s+2]**2)
        r.update(above13=w@(mA>13.),north=w@(X[:,s+3]>0),under1deg=w@(sini<np.sin(np.pi/180.)))
        for a,v in [('P',P),('A',mA),('B',mB),('alpha',1000.*alpha),('K',K),('pole',np.rad2deg(np.arcsin(sini))),('year',X[:,s+11])]:
            for name,value in zip(['16','50','84'],quant(v,w,[.16,.5,.84])):r[a+name]=value
        energies[b]=allz;vv.append(r)
        print(g,b,round(allz,2),round(np.ptp(logs),3),flush=True)
    write('apportion_runs_%d'%g,rows);write('apportion_mask_%d'%g,vv)
if __name__=='__main__':
    if sys.argv[1]=='test':verify()
    if sys.argv[1]=='fit':fit(*map(int,sys.argv[2:]))
    if sys.argv[1]=='analyze':analyze(*map(int,sys.argv[2:]))
