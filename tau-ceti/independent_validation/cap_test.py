"""Validation of a bounded G coefficient. Reuses exactly the same fits and injection search."""
from study import *
from outer_test import detection
from recover import directions
from brightness_test import run as boundary,params,TAGS
from cap_archive import D,reduce,cap_stars
SEED=23122581

def run(batch):
    main=batch=='captest'
    if main:
        stars,lab,tab,v=boundary(D,batch,61,reduce,cap_stars,SEED)
    else:
        assert batch=='brightness'
        stars,lab,tab,v=boundary()
    rng=np.random.default_rng(23122582 if main else 23122583)
    sims=[]
    for i,s in enumerate(stars):
        u=directions(rng,512)
        for m,method in enumerate(METHODS):
            b=np.vstack([params(s,m,k)[0] for k in TAGS])
            hit=detection(s,m,b,u)
            for k,which in enumerate(TAGS):
                sims.append(dict(source_id=s.sid,hip_id=s.hip,method=method,model=which,
                    trials=512,hits=int(hit[k].sum()),fraction=hit[k].mean(),
                    new_vs_raw=int((hit[k]&~hit[0]).sum()),lost_vs_raw=int((~hit[k]&hit[0]).sum())))
        if not (i+1)%10:print(batch,'injections',i+1,'of',len(stars),flush=True)
    keys=['source_id','hip_id','method','model']
    d=v.merge(pd.DataFrame(sims),on=keys,validate='one_to_one',how='left')
    assert d.hits.notna().all() and len(d)==len(sims)
    store_table(batch+'_signals',d)
    result=[]
    for method in METHODS:
        for side in ['all','bright','faint','red','blue','screened','caution','orbit','unknown']:
            x=d[d.method==method].copy()
            if side!='all':x=x[(x.side==side)|(x.tier==side)]
            if x.empty:continue
            p={k:z.set_index('source_id').sort_index() for k,z in x.groupby('model')}
            for baseline,new in [('raw','visits'),('raw','old'),('raw','capped'),('visits','capped'),('old','visits')]:
                w=p[baseline];g=p[new]
                assert list(w.index)==list(g.index)
                t=tab[(tab.method==method)&(tab['sample']==side)&(tab.reference==baseline)&(tab.model==new)].iloc[0]
                close((w.cv-g.cv).median(),t['median'])
                q=(g.fraction-w.fraction).values
                idx=np.random.default_rng(SEED).integers(len(q),size=(BOOT,len(q)))
                lo,hi=interval(q[idx].mean(1))
                result.append(dict(**t.to_dict(),raw_peak_count=int(w.near30.sum()),
                     introduced=int((g.near30&~w.near30).sum()),removed=int((w.near30&~g.near30).sum()),
                     hits_before=int(w.hits.sum()),hits_after=int(g.hits.sum()),trials=int(g.trials.sum()),
                     rate0=w.fraction.mean(),rate1=g.fraction.mean(),change=q.mean(),change_lo=lo,change_hi=hi))
    report=pd.DataFrame(result)
    store_table(batch+'_report',report)
    if main:
        f=report.query("model=='capped' and reference=='raw'").set_index(['method','sample'])
        z=f.loc['median','all'];w=f.loc['weighted','all']
        checks=dict(adequate=bool(z.n>=20 and all(('median',k) in f.index and f.loc[('median',k),'n']>=5 for k in ('blue','red'))),
           positive=z.lo>0,both_colours=all(('median',k) in f.index and f.loc[('median',k),'median']>=0 for k in ('blue','red')),
           weighted=w['median']>=0,recovery=z.change>=-.02,year=z.near30<=z.raw_peak_count)
        dump('captest_decision',dict(conditions=checks,support=all(checks.values()),n=int(z.n),visits=int(lab.visits.sum()),
              groups=int(lab.groups.sum()),ccd=int(lab.ccd.sum())))
        print(checks)
    print(report.query("method=='median' and sample in ['all','bright','faint','blue','red'] and reference=='raw'")[
           ['sample','model','n','median','lo','hi','positive','raw_peak_count','near30','rate0','rate1','change']].round(4).to_string(index=False))
if __name__=='__main__':
    if '--cap' not in sys.argv:run('brightness')
    if '--boundary' not in sys.argv:run('captest')

