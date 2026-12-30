"""Direct integration of the predicted transit velocity, and blind
predictions of held-out velocities. Includes all per-site noise scales
at each semi-amplitude under the same covariance conventions.
"""
from rvtransit import *
from copy import copy
def folds(d,kind):
    # Same partitions for treatments that combine the ESPRESSO data
    # and split the data by pipeline version. Preserve all nights.
    ids={}
    for r in d.rows:
        site='ESP'+r['version'].split('.')[1]if r.get('cfg','')=='ESP'else r['site']
        night=int(r['bjd']+.1)
        ids.setdefault(site,{}).setdefault(night,[]).append(r['src'])
    chart={}
    for k,g in ids.items():
        for j,x in enumerate(sorted(g)):
            for a in g[x]:chart[a]=int(5*j/len(g))if kind in ('block','interval')else j%5
    if kind in ('night','interval'):
        # Anchor visits on the same date to the same fold, prioritizing
        # the optical time series. A different instrument cannot reveal
        # an epoch held out for the other. Use no RV or line strengths.
        col={}
        for r in sorted(d.rows,key=lambda s:s['site'] in ('NIR','Gaia')):
            col.setdefault(int(r['bjd']+.1),chart[r['src']])
        chart={r['src']:col[int(r['bjd']+.1)]for r in d.rows}
    return chart
def select(d,kind,number):
    chart=folds(d,kind)
    keep=np.array([chart[a['src']]!=number for a in d.rows])
    q=copy(d)
    q.t=d.t[keep];q.v=d.v[keep];q.exposure=d.exposure[keep];q.orig=d.orig[keep]
    q.n=sum(keep);q.rows=[r for r,t in zip(d.rows,keep)if t]
    # Use the original covariates and their standardization, then take
    # covariance submatrices. No withheld velocity enters a training fit.
    q.groups=[];i=0
    for g in d.groups:
        m=keep[g.sl]
        h=copy(g);h.t=g.t[m];h.n=sum(m)
        assert h.n>=2,(kind,g.name,h.n)
        h.rows=[r for r,t in zip(g.rows,m)if t];h.err=g.err[m]
        h.configure(g.C[np.ix_(m,m)],g.R[np.ix_(m,m)],d.tags)
        h.sl=slice(i,i+h.n);i+=h.n
        q.groups.append(h)
    assert i==q.n
    return q
def gaussian(k,loc,sd):
    return -.5*((k-loc)/sd)**2-np.log(sd)-.5*np.log(T)
def integrate(d,case,rep,kind,number,power):
    seed=nums(f'Kfull_v1{case}_{rep}_{kind}_{number}')
    rg=np.random.default_rng(seed)
    g=Orb(d)
    n=1<<power
    u=qmc.Sobol(11,seed=seed).random_base2(power)
    # SciPy's 30-bit engine includes the lower boundary on rare
    # scrambles. Replace only an exact zero by the bin midpoint.
    if (u==0.).any():
        print('endpoint',case,rep,kind,number,np.argwhere(u==0.),flush=True)
        u[u==0.]=2.**-31
    z,logq,center,chol=proposal(g,u)
    ts=timing('main',rep,n,rg)
    K=ndtri(u[:,8])
    amp=np.select([u[:,7]<.40,u[:,7]<.8],[1.00+.57*K,.99*K],default=2.5*K)
    p=logsumexp([np.log(w)+gaussian(amp,m,s)for w,m,s in [(.4,1.,.57),(.4,0.,.99),(.2,0.,2.5)]],axis=0)
    pr=g.logp(z)-logq
    valid=np.flatnonzero(np.isfinite(pr));L0=pr.copy();L1=pr.copy()
    err=0.;qerr=0.
    for s in chunks(valid):
        j=valid[s]
        v=d.v-rv(d.t,g.decode(z[j]))
        x=addition(d.t,d.exposure,ts[j],np.zeros(len(j)),np.zeros(len(j)))
        r=v-x*amp[j,None]
        L0[j]+=d.loglike(v)
        L1[j]+=d.loglike(r)
        if not s.start:
            test,err,qerr=d.loglike(r[:6],check=True)
    logs=dict(null=L0,positive=L1+np.where(amp>0.,np.log(2.)+gaussian(amp,0.,1.)-p,-np.inf),
              negative=L1+np.where(amp<0.,np.log(2.)+gaussian(amp,0.,1.)-p,-np.inf),
              signed=L1+gaussian(amp,0.,5.)-p)
    if number<0:
        for width in (.3,3.,10.):
            logs['width'+str(width)]=L1+np.where(amp>0.,np.log(2.)+gaussian(amp,0.,width)-p,-np.inf)
    head=dict(case=case,rep=rep,seed=seed,kind=kind,fold=number,n=d.n,groups=len(d.groups),N=n,err=err,rule=qerr)
    z0=logmean(L0);out=[]
    for label,L in logs.items():
        w=norm(L)
        r=dict(**head,term=label,Z=logmean(L),overzero=logmean(L)-z0,ess=1./(w@w),peak=max(w),halves=abs(logmean(L[:n//2])-logmean(L[n//2:])))
        mu=w@amp
        r.update(mean=mu,std=np.sqrt(w@((amp-mu)**2)),prob=w@(amp>0))
        qstats(r,'K',amp,w)
        out.append(r)
    return out
def run(case,rep,tag,power,cv):
    start=time.time();d=dataset('w14',case)
    out=integrate(d,case,rep,'full',-1,power)
    folder=OUT/tag;folder.mkdir(exist_ok=True,parents=True)
    if cv:
        for kind in (['spaced','block'] if cv==1 else ['night','interval']):
            if rep==0:
                chart=folds(d,kind)
                save(folder/(f'folds_{case}_{kind}.csv'),[dict(case=case,kind=kind,src=r['src'],group=r['site'],time=r['bjd'],fold=chart[r['src']])for r in d.rows])
            for j in range(5):
                t=select(d,kind,j)
                out.extend(integrate(t,case,rep,kind,j,power-2))
    for r in out:r['seconds']=time.time()-start
    save(folder/f'fit_{case}_{rep}.csv',out)
    print(case,rep,out[1]['overzero'],out[3]['mean'],out[3]['std'],out[1]['ess'],min(v['ess']for v in out),max(v['peak']for v in out),time.time()-start,flush=True)
if __name__=='__main__':
    tag,conf,power,cv=sys.argv[1:5]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'));c=conf.split(',');rep,j=divmod(i,len(c))
    run(c[j],rep,tag,int(power),int(cv))

