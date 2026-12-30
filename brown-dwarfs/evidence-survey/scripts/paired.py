"""Independent interacting projections for B−A and c−A, B−c, and RV.
Fit errors using season scatter and the unknown-visit marginalization.
Separate nested runs supply the training and validation distributions.
"""
from hierarchy_direct import *
from links import prior
from archival import gaia_anchor
K='206893'
names=['M0','M1','M2','M3','M4','d277','d500','AB500']
def dates():
    with open(D/'inputs'/'campaigns.csv') as f:
        rows=[q for q in csv.DictReader(f) if q['hd']==K]
    assert len(rows)==52 and all(int(r['meets']) for r in rows)
    return rows
def future(task,n=1792):
    rep,i=divmod(task,8)
    k,j,pr,tag,hill=specs()[i]
    assert k==K and tag=='usual'
    m=Model(k,data=setup1(k,tag));h=HOSTS[j];end=m.nw+7*len(h)
    runs=list(list_results(k,j,['scale%02d'%i]))
    path,info=runs[rep]
    seed=519215+task;rng=np.random.default_rng(seed)
    with np.load(path) as f:
        ids=resamp(probability(f['lw']),n,rng)
        X=f['x'][ids]
    t=np.array([float(r['bmjd_tdb']) for r in dates()])
    tt=np.r_[t,60544.15,60545.15,60929.07,m.t0]
    wide,delta,base,rem=translation(m)
    new=X.copy();shift=rng.random(n)<.75;new[shift,:m.nw]+=delta
    refvel=np.zeros((n,m.nr));pred=np.zeros((n,len(tt),6));lw=np.full(n,-np.inf)
    t0=time.time();fail=0;historical=0;test=0.;tmax=0.;kross=0.
    for b,x in enumerate(new):
        p=x[:end];s=x[end:]
        L,R=m.score(p,h,s)
        if L<-1.e90:historical+=1;continue
        back=p.copy();back[:m.nw]-=delta
        den=np.logaddexp(L+np.log(.25),m.score(back,h,s)[0]+np.log(.75))
        y=m.predict(p,h)[0]
        try:actual=direct(m,p,h)
        except (rebound.Encounter,rebound.Escape):
            historical+=1;continue
        W,ld=m.whiten(s);res=W@(actual-m.y)
        dd=change(m,actual,s)[0]
        ell=R[20]-.5*(ld+res@res)+dd
        if b<12:
            check=change(m,y,s)[0]
            test=max(test,abs(ell-L-.5*(R[14:17].sum()-res@res)-dd+check))
            assert test<.00002
        try:
            BA,A,B,cA=direct(m,p,h,tt,with_c=True)
        except (rebound.Encounter,rebound.Escape):fail+=1;continue
        refvel[b]=actual[m.rcol]
        pred[b]=np.column_stack((BA[:,:2],cA[:,:2],B[:,2],A[:,2]))
        lw[b]=ell-den
        if b<4:
            np.testing.assert_allclose(direct(m,p,h,tt)[0],BA,atol=1.e-7)
            # The same luminous A appears in the two measured separations.
            Cstar=cA+A
            tmax=max(tmax,np.max(abs((BA-cA)-(B-Cstar))))
            assert tmax<1.e-7
            # Check the algebra of the planet transfer at the osculation epoch.
            P,Q,T=predict(m,p,h,[m.t0])
            np.testing.assert_allclose(P[0],BA[-1],rtol=1.e-9,atol=1.e-7)
            if 'A' in h:
                no=p[:m.nw].copy()
                if 'B' in h:
                    ss=m.nw+7*h.index('B')
                    no=np.r_[no,p[ss:ss+7]]
                b2,a2,B2,c2=direct(m,no,'B' if 'B' in h else '',[m.t0],with_c=True)
                kross=max(kross,max(abs((BA[-1]-cA[-1])-(b2[0]-c2[0]))))
                assert kross<1.e-7
        if b%256==0:print(task,b,time.time()-t0,flush=True)
    ok=np.isfinite(lw);v=probability(lw);assert ess(v)>100
    noise=new[:,end:];cf=noise[:,4]
    row=dict(hd=k,model=names[i],rep=rep,seed=seed,fit_seed=info['seed'],n=n,unique=len(set(ids)),
             no_history=historical,failed=fail,ess=ess(v),max_weight=v.max(),delta_lnz=logsumexp(lw)-np.log(n),
             season=quant(cf,v,.5),mass_prior=1.,test=test,algebra=tmax,cancellation=kross,seconds=time.time()-t0)
    matched=np.ones(n)
    if h in ['A','B']:
        matched=prior(new,m.nw,h)
        row.update(mass_prior=v@matched,matched_ess=ess(v*matched))
    if 'B' in h:
        P=np.exp(new[:,m.nw+7*h.index('B')])
        row.update(p500=v@((P>=470)&(P<=540)),p277=v@(abs(P/277.59-1.)<.05))
    # A loose velocity reference for comparison with the off-axis raw spectral
    # diagnostic. The predicted observable in the design uses velocity differences.
    u,v0=gaia_anchor(m,new,h,exact=refvel)
    out=O/'simultaneous';out.mkdir(exist_ok=True)
    np.savez_compressed(out/(names[i]+'_%d.npz'%rep),v=v,y=pred[:,:-1],scale=cf,jitter=noise[:,0],times=tt[:-1],
         ref=u,referr=np.sqrt(v0),matched=matched,ids=ids,shift=shift,seed=seed,source=info['seed'])
    write('paired_run_%02d'%task,[row]);print(row,flush=True)
if __name__=='__main__':future(*map(int,sys.argv[1:]))
