"""Conditional sensitivity analysis. Does not change primary decision thresholds."""
from simulation import *
def main():
    assert sha(R/'Matched_plan.md')==(R/'Matched_plan.sha256').read_text().split()[0]
    d=out('simulation_inputs')
    d=d[d.batch.isin(['adjacent','outer'])]
    controls=d.groupby('source_id')
    model=out('simulation_stars')
    original=model[(model.rule=='separate')&(model.batch!='original')].set_index(
                   ['source_id','method','model','background','period','alpha'])
    threshold=out('thresholds').set_index(['method','model']).threshold.to_dict()
    st=monotonic()
    rows=[];cuts=[]
    for j,(sid,a) in enumerate(controls):
        x=a.iloc[0]
        test=simulate(a)
        blank=simulate(a,training=True,N=999,seed=2026122691)
        for (method,key,bg,day,ax),(s,p,t) in test.items():
            z=blank[method,key,'constant',0.,0.][0]
            assert len(z)==999
            cut=np.partition(z,949)[949]
            if bg=='constant' and day==0:cuts.append(dict(source_id=sid,method=method,model=key,threshold=cut))
            base=original.loc[(sid,method,key,bg,day,ax)]
            keep=s>cut
            recovered=abs(1/p-1/day)<=.5/t if day else np.zeros(len(keep),bool)
            near=abs(p-Y)<=30
            assert abs(base.detected-np.mean(s>=threshold[method,key]))<1e-11
            if day:assert abs(base.recovered-np.mean((s>=threshold[method,key])&recovered))<1e-11
            rows.append(dict(source_id=sid,batch=x.batch,colour=x.side,tier=x.tier,method=method,model=key,
               background=bg,period=day,alpha=ax,rule='conditional',tests=len(keep),detected=keep.mean(),
               recovered=(keep&recovered).mean() if day else np.nan,wrong=(keep&~recovered).mean() if day else np.nan,
               near=near.mean(),detected_near=(keep&near).mean()))
        if j%10==0:print(j+1,'/99',round(monotonic()-st,2),flush=True)
    assert len(rows)==len(original)
    tab=save('matched_stars',rows)
    save('matched_thresholds',cuts)
    bootstrap(tab,'matched_intervals')
if __name__=='__main__':main()
