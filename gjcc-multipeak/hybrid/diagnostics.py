"""Supplementary comparisons at a common FP count, descriptive, never used for selection."""
from blind import H,R,E,KEYS,checklock,pd,np
from evaluation import Ranking,_key
import json
OUT=H/'results'
def read():
    results=pd.read_parquet(E/'native.parquet').merge(pd.read_parquet(H/'predictions.parquet').drop(columns=['ml','ml_period']),on=KEYS,validate='1:1')
    keep=pd.read_parquet(OUT/'decisions.parquet')
    return results.merge(keep,on=KEYS+['positive','noise','region','pair'],validate='1:1')
def compare(t,methods,cuts):
    y=t.positive.to_numpy(bool)
    hashes=np.asarray([_key(a,b) for a,b in zip(t.source_id,t.trial)])
    budget=int(t.oo[~y].sum())
    records=[]
    for m in methods:
        p=t[m+'_period'].to_numpy()
        corr=y&(np.abs(p/t.P.to_numpy()-1)<.05)
        raw=t[m].to_numpy()
        if m!='oo':
            obj=Ranking(raw,y,hashes)
            lim,th,*_=obj.cut(budget)
            matched=obj.rank<lim
            deploy=raw>cuts[m]
        else:
            matched=deploy=raw.astype(bool);th=np.nan
        assert sum(matched&~y)==budget
        for protocol,s,cut in [('matched',matched,th),('deploy',deploy,cuts.get(m,np.nan))]:
            if m in ('hy','oo','ml') and protocol+'_'+m in t:assert (s==t[protocol+'_'+m]).all()
            tp=int((s&y).sum());ok=int((s&corr).sum())
            records.append(dict(protocol=protocol,method=m,cut=cut,fp=int((s&~y).sum()),fpr=(s&~y).sum()/(~y).sum(),
              tp=tp,detection=tp/y.sum(),correct=ok,recovery=ok/y.sum(),purity_P=ok/tp if tp else np.nan,raw=int(corr.sum())))
    return pd.DataFrame(records)
def main():
    t=read();lock=checklock()
    masks=compare(t,['hy','local','plain','ml','oo'],lock['cuts'])
    masks.to_csv(OUT/'components.csv',index=False)
    cal=pd.read_parquet(H/'calibration.parquet')
    compare(cal,['hy','local','plain','ml','oo'],lock['cuts']).query('protocol=="deploy"').to_csv(OUT/'calibration_summary.csv',index=False)
    # Source-level composition and raw-peak outcome conditional on selection.
    a=t[t.positive].copy()
    b=t[~t.positive].copy()
    rows=[]
    for tag,g in [('all',a)]+list(a.groupby('hy_peak')):
        rows.append(dict(peak=tag,n=len(g),unfiltered=int(((g.hy_period/g.P-1).abs()<.05).sum()),tp=int(g.matched_hy.sum()),correct=int(g.matched_hy_correct.sum()),
                     oo_correct=int(g.matched_oo_correct.sum()),won=int((g.matched_hy_correct&~g.matched_oo_correct).sum()),
                     lost=int((g.matched_oo_correct&~g.matched_hy_correct).sum())))
    pd.DataFrame(rows).to_csv(OUT/'candidate_choices.csv',index=False)
    counts={}
    for metric in ['','_correct','_correct1']:
        u=a['matched_hy'+metric].astype(bool);v=a['matched_oo'+metric].astype(bool)
        counts[metric or 'detect']=dict(both=int((u&v).sum()),hy_only=int((u&~v).sum()),oo_only=int((~u&v).sum()),none=int((~u&~v).sum()))
    (OUT/'venn.json').write_text(json.dumps(counts,indent=2))
    b[b[['matched_ml','matched_oo','matched_hy','deploy_hy','deploy_ml']].any(axis=1)].to_csv(OUT/'control_audit.csv',index=False)
    t[t.error.ne('')].to_csv(OUT/'native_failures.csv',index=False)
    # Estimate sensitivity to the brightness mix. Preserve the global cut.
    r=t.copy()
    r['weight']=2/r.groupby('source_id').trial.transform('size')
    out=[]
    for m in ('ml','oo','hy'):
        neg=r[~r.positive];pos=r[r.positive]
        out.append(dict(method=m,fpr=np.average(neg['matched_'+m],weights=neg.weight),
           detection=np.average(pos['matched_'+m],weights=pos.weight),recovery=np.average(pos['matched_'+m+'_correct'],weights=pos.weight)))
    pd.DataFrame(out).to_csv(OUT/'star_weight.csv',index=False)
    cond=[]
    for region,chunk in t.groupby('region'):
        for met in ('ml','hy','oo'):
            d=chunk[chunk.positive]
            n=chunk[~chunk.positive]
            cond.append(dict(region=region,method=met,n=len(d),hosts=chunk.source_id.nunique(),fp=n['matched_'+met].sum(),
                             detection=d['matched_'+met].mean(),recovery=d['matched_'+met+'_correct'].mean(),fp_deploy=n['deploy_'+met].sum()))
    pd.DataFrame(cond).to_csv(OUT/'sky.csv',index=False)
    print(masks.to_string(index=False));print(rows);print(counts)
if __name__=='__main__':main()
