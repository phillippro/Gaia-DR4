"""Linearized resampling by host and observing window. No trial is counted as an independent discovery."""
from inference import *
from forecast import Compressed,design
from scipy.stats import norm
NBOOT=3000

def aggregate(labels,values,all_index):
    j=np.searchsorted(all_index,labels)
    assert np.array_equal(all_index[j],labels)
    return np.stack([np.bincount(j,weights=x,minlength=len(all_index)) for x in values],axis=1)

def clustered(u,obs,sel):
    """Two-column inputs. First column is the null amplitude score, second is the fixed-doubling difference."""
    d=u.data
    o=d.event;s=d.selection
    star=np.zeros(u.n,int);star[d.owner]=o.host
    if d.name=='Gaia':
        # Rare selected events are drawn as Poisson counts. Mock schedule precision is estimated separately.
        w=rng(13,'gaia').poisson(1.,(NBOOT,len(star)))-1
        emp=w@obs.T
        schedules=[r for r in read(D/'schedules.csv') if r['overlap']=='False']
        tags=np.array([int(r['star']) for r in schedules])
        a=aggregate(s.host,sel,tags)
        mc=np.zeros_like(emp)
        group=arr(schedules,'stratum')
        gen=rng('windows',422)
        for g in range(12):
            p=a[group==g]
            w=gen.multinomial(len(p),np.full(len(p),1./len(p)),NBOOT)-1
            mc+=w@p
    else:
        included=np.flatnonzero(d.flags['targets'])
        v=aggregate(star,obs,included)+aggregate(s.host,sel,included)
        surv=np.array([r['primary'] for r in rbase()[0]])[included]
        emp=np.zeros((NBOOT,len(sel)))
        gen=rng('rv',2)
        for label in np.unique(surv):
            a=v[surv==label]
            w=gen.multinomial(len(a),np.full(len(a),1./len(a)),NBOOT)-1
            emp+=w@a
        trial=rbase()[3]
        block=(trial['trial'][d.flags['selected']].astype(int)-NNULL)//(NPRIMARY//4)
        assert min(block)==0 and max(block)==3
        # Block variation of independent scrambled schedules is only a numerical stress test.
        sub=aggregate(s.host*4+block,sel,np.sort((included[:,None]*4+np.arange(4)).ravel()))
        sub=sub.reshape(len(included),4,-1)
        dev=sub-sub.mean(1,keepdims=True)
        cov=np.einsum('ijk,ijl->kl',dev,dev)*4/3
        mc=gen.multivariate_normal(np.zeros(len(sel)),cov,NBOOT)
    return emp,mc

def differential(t,feat,band):
    t.template(feat,band)
    b=t.fit(0.);alt=t.fit(1.)
    v=t.calc(b.b,0.,True);a=t.calc(alt.b,1.,True)
    N=t.ne
    slopes=np.linalg.solve(v['information'],v['cross'])
    obs=np.stack([v['efficient_mark'],a['log_event']-v['log_event']])
    exp=np.stack([-v['selection']*(t.delta[N:]-t.X[N:]@slopes),v['selection']-a['selection']])
    emp,mc=clustered(t,obs,exp)
    return np.array([b.slope,alt.score-b.score]),emp,mc

def run():
    t=main_models(blocks=1,draws=192)
    records=[];pred=[]
    fits=[Compressed(x) for x in t]
    scenarios=[('fixed','planet'),('small_grains','planet'),('grown_grains','planet'),('fixed','heavy'),
               ('fixed','light'),('early','planet'),('fixed','lowhost'),('fixed','jupiter')]
    for feat,band in scenarios:
        shifts={}
        for i,m in enumerate(t):
            if i==0 and band=='jupiter':continue
            shifts[i]=differential(m,feat,band)
        for which in ([[1]] if band=='jupiter' else [[0],[1],[0,1]]):
            fam=[fits[i] for i in which]
            label='+'.join(t[i].data.name for i in which)
            center,host,library=[sum(shifts[i][k] for i in which) for k in range(3)]
            for k,item in enumerate(('local_slope','doubling')):
                total=center[k]+host[:,k]+library[:,k]
                lo,med,hi=np.quantile(total,[.025,.5,.975])
                records.append(dict(sample=label,feature=feat,band=band,statistic=item,estimate=center[k],sd_hosts=np.std(host[:,k]),
                     sd_library=np.std(library[:,k]),sd_combined=np.std(total),lo=lo,median=med,hi=hi,positive=np.mean(total>0),n=NBOOT))
            # Propagate window noise to the compressed score using the identical bin layout and template.
            h,mu,expected,_,I=design(fam,feat,band)
            if I<1e-7:continue
            stresses=[]
            for c in fam:
                v,eff=c.template(feat,band)
                flat=eff[c.kk]*c.w/np.sqrt(I)
                u=c.t
                obs=np.zeros((2,u.n))
                exp=np.stack([flat,flat])
                _,mc=clustered(u,obs,exp)
                if c.field:
                    tw=u.data.flags['tw']
                    from forecast import btags
                    sb=eff[btags(c.tw,True)]*c.contam/np.sqrt(I)
                    # Repeat the exact paired window bootstrap for twins, preserving its covariance with the dark response.
                    sch=[r for r in read(D/'schedules.csv') if r['overlap']=='False']
                    tags=arr(sch,'star').astype(int)
                    grouped=aggregate(tw['star'],[sb],tags)
                    gen=rng('windows',422)
                    for j in range(12):
                        p=grouped[arr(sch,'stratum')==j]
                        w=gen.multinomial(len(p),np.full(len(p),1./len(p)),NBOOT)-1
                        mc+=w@p
                stresses.append(mc[:,0])
            change=sum(stresses);gen=rng('stress',feat,band,label)
            def noise(means):
                return (gen.poisson(means,(NBOOT,len(mu)))-mu)@(h/np.sqrt(I))
            ctl=noise(mu);tst=noise(mu);signal=noise(expected(1.))
            cut=np.quantile(ctl,.95)
            ctrl=ctl-gen.permutation(change)
            test=tst-gen.permutation(change)
            mist=signal-gen.permutation(change)
            lim=np.quantile(ctrl,.95)
            pred.append(dict(sample=label,feature=feat,band=band,uncertainty_sd=np.std(change),fixed_cut=cut,robust_cut=lim,
               uncorrected_false_rate=sum(test>cut)/NBOOT,adjusted_false_rate=sum(test>lim)/NBOOT,
               nominal_power=np.mean(signal>cut),adjusted_power=np.mean(mist>lim),n=NBOOT))
        print(feat,band,'score',round(records[-1]['estimate'],2),'library sd',round(records[-1]['sd_library'],2),'power',round(pred[-1]['adjusted_power'],3),flush=True)
        save(R/'linearized_bootstrap.csv',records);save(R/'power_window_stress.csv',pred)
if __name__=='__main__':run()
