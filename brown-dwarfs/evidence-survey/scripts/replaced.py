"""Replace a published GRAVITY epoch with the same photons reduced here.

Raw-split controls have no independent multiplicity. The anchor run uses the
empirical local DIT/file covariance plus the half-bracket reference shift.
The global-alias moment, nominal published covariance and even/odd split are
sensitivity cases. Each run includes its own corresponding no-extra fit.
"""
from sample import *
from draws import load,quant,ess,probability,resamp,write
from omissions import add
import sys
from scipy.special import logsumexp
from nbody import translation,direct,rebound
era=os.environ.get('BD_LINKS')=='flex'
if era:from hierarchy import change
def replace(k='206893',label='bracket',targets=None,seasonal=None):
    d=config(k)
    if targets is None:targets=['60127']
    if seasonal is None:seasonal=era
    for night in targets:
        with open(D/'gravity'/'astrometry'/('empirical_'+str(night)+'.csv')) as f:
            v=next(a for a in csv.DictReader(f) if a['mode']==('bracket' if label=='precise' else label))
        xy=np.array([v['east'],v['north']],float)
        x,y,r=map(float,[v['eE'],v['eN'],v['rho']])
        cv=np.array([[x*x,r*x*y],[r*x*y,y*y]])
        t=float(v['mjd'])
        # Keep the original rounded timestamp for previously published visits
        # to retain an exact matched-rows comparison. New times use the midpoint.
        old=np.flatnonzero((d['ti'].astype(int)==int(t))&(d['cams']=='GRAVITY')&(d['bb']==(night!='60127c')))
        if len(old):
            i,=old;sl=slice(2*i,2*i+2);d['xy'][sl]=xy
            if label!='precise':d['ci'][sl,sl]=cv
        else:
            assert label!='precise' and night!='60127'
            add(d,t,xy,cv,isB=night!='60127c')
    if seasonal:d.update(era=True,free_era=True)
    return d
def tasks():
    return [(j,'base') for j in range(5)]+[(2,'fixed277'),(2,'segment_470_540')]
def directory(k,label,idx,variant=''):
    return 'replace_%s_%s_%s_%d%s'%(k,'year' if era else 'usual',label,idx,variant)
def estimate(i,label='bracket'):
    rep,idx=divmod(i,len(tasks()))
    j,p=tasks()[idx]
    high=1 if era else 0
    k='206893';seed=2736000+high*38000+i
    run(k,j,seed,[680,768,1024][rep],['rwalk','rslice','rwalk'][rep],[1.,.94,1.04][rep],p,None,
        directory(k,label,idx),.058,78+rep*8,data=replace(k,label))
def diagnose(k,m,X,M,w,z,Z,E,name,idx,j,p,method='kepler'):
    d=dict(hd=k,model=j,method=method,case=name,slot=idx,preset=p,logz=z,spread=np.ptp(Z),nominal=(E@E)**.5/len(E),
           n=len(Z),ess=ess(w),maxweight=w.max())
    d.update({'z%d'%(i+1):v for i,v in enumerate(Z)})
    h=HOSTS[j];end=m.nw+7*len(h)
    vals={'G':X[:,end]}
    if era:vals.update(year=X[:,end+4])
    for a in range(len(h)):
        i=m.nw+7*a
        if h[a]!='B':continue
        days=np.exp(X[:,i])
        vals['mass']=np.exp(X[:,i+1])*X[:,13 if k=='206893' else 7]
        vals['period']=days
        d.update(near277=w@(abs(days/277.59-1.)<.05),peak=w@((days>=470.)&(days<=540.)))
    for key,y in vals.items():
        for q,v in zip([16,50,84,95],quant(y,w,[.16,.50,.84,.95])):d[key+str(q)]=v
    return d
def summary(i,label='bracket',n=3072):
    j,p=tasks()[i];k='206893'
    tag='year' if era else 'usual';h=HOSTS[j]
    m=Model(k,data=replace(k,label));end=m.nw+7*len(h)
    X,M,w,z,Z,E=load(k,j,[directory(k,label,i)],minruns=2)
    rows=[diagnose(k,m,X,M,w,z,Z,E,label,i,j,p)]
    # Importance update of the new inferred covariance and centroid. The
    # kepler likelihood for each alternate is recomputed on identical rows.
    l0=m.batch(X,h,False)[0]
    for mode in ['cluster','global','precise','equal','split','published']:
        s=Model(k,data=replace(k,targets=[]) if mode=='published' else replace(k,mode))
        delta=s.batch(X,h,False)[0]-l0
        lw=np.log(w)+delta
        r=diagnose(k,s,X,M,probability(lw),z+logsumexp(lw),Z,E,mode,i,j,p,'update')
        r.update(delta=logsumexp(lw),eligible=int(r['ess']>400 and r['maxweight']<.02))
        rows.append(r)
    rng=np.random.default_rng(15040+i+20*int(era))
    ix=resamp(w,n,rng)
    x0,delta,base,rem=translation(m)
    new=X[ix].copy();new[rng.random(n)<.75,:m.nw]+=delta
    lw=np.full(n,-np.inf);test=0.;skips=0
    for a,x in enumerate(new):
        q=x[:end];noise=x[end:]
        L,R=m.score(q,h,noise)
        if L<-1.e90:skips+=1;continue
        alt=q.copy();alt[:m.nw]-=delta
        den=np.logaddexp(L+np.log(.25),m.score(alt,h,noise)[0]+np.log(.75))
        y=m.predict(q,h)[0]
        try:d=direct(m,q,h)
        except (rebound.Encounter,rebound.Escape):skips+=1;continue
        W,ld=m.whiten(noise);r=W@(d-m.y)
        dk=change(m,y,noise)[0] if era else 0.
        dn=change(m,d,noise)[0] if era else 0.
        lw[a]=L-den+.5*(R[14:17].sum()-r@r)+dn-dk
        if a<16:
            test=max(test,abs(L-m.chi(q,noise,h)[2]-dk),abs(lw[a]-(R[20]-.5*(ld+r@r)+dn-den)))
            assert test<2.e-5,(a,test)
    delta=logsumexp(lw)-np.log(n)
    chunks=[logsumexp(a)-np.log(len(a)) for a in np.array_split(lw,8)]
    r=diagnose(k,m,new,M[ix],probability(lw),z+delta,Z,E,label,i,j,p,'ias15')
    r.update(delta=delta,chunk_se=np.std(chunks,ddof=1)/np.sqrt(8.),test=test,skips=skips,draws=n)
    rows.append(r)
    for r in rows:r.update(noise=tag)
    write('replacement_%s_%02d'%(tag,i),rows)
    print(rows[0],rows[-1],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='summary':summary(int(sys.argv[2]))
    elif sys.argv[1]=='check':
        for mode in ['global','cluster','bracket','precise','equal','split']:
            d=replace(label=mode)
            m=Model('206893',data=d)
            i=np.flatnonzero(d['ti']==60127.218)[0]
            q=m.icol
            assert (d['ti']==60127.218).sum()==1 and len(d['ti'])==27
            p=Posterior(m,'B')
            print(mode,d['xy'][2*i:2*i+2],p.verify(),flush=True)
    else:estimate(int(sys.argv[1]))

