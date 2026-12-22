"""Diagnostic subsets, without changing ML4, the OpenOrbit program, or the main global cuts."""
from evaluate import pd,np,base,D,R,threshold
import json

def main():
    b=pd.read_parquet(D/'field_pairs.parquet')
    failed=b[b.status.eq('failed')].copy()
    failed.to_csv(D/'native_rejections.csv',index=False)
    excluded=failed[['source_id','pair']].drop_duplicates()
    b=b[b.kind!=2].copy()
    inp=pd.read_csv(R/'field/selection.csv',usecols=['source_id','ruwe','ipd_frac_multi_peak','ipd_frac_odd_win','phot_variable_best_class'])
    raw=pd.read_csv(R/'observed/scores.csv',usecols=['source_id','ml','ml_period','oo','oo_period'],float_precision='round_trip')
    raw=raw.rename(columns={c:c+'_real' for c in raw if c!='source_id'})
    clean=pd.read_csv(D/'layout.csv',usecols=['source_id','preferred','survey_quality_ok'])
    x=inp.merge(raw,validate='one_to_one').merge(clean,validate='one_to_one')
    assert len(x)==6367
    t=b.merge(x,on='source_id',validate='many_to_one')
    assert len(t)==200000
    sets={'all':t,'synthetic':t[t.noise=='synthetic'],'empirical':t[t.noise=='empirical'],
        'ruwe_le_1.4':t[t.ruwe<=1.4],'preferred':t[t.preferred],
        'obs_oo0':t[t.oo_real.eq(0)],'obs_oo1':t[t.oo_real.eq(1)]}
    sets['empirical_ruwe_le_1.4']=t[(t.ruwe<=1.4)&(t.noise=='empirical')]
    # Paired sensitivity: remove both primary trials if any trial of the
    # family (including the matched luminous variant) failed in native code.
    omit=pd.MultiIndex.from_frame(t[['source_id','pair']]).isin(pd.MultiIndex.from_frame(excluded))
    sets['all_fits_returned']=t[~omit]
    rows=[];cut=base(t)['cut']
    for tag,trial in sets.items():
        a=base(trial,None,'within',tag)
        d=base(trial,cut,'global',tag)
        rows.extend([a,d])
        assert a['fpr_tie_shortfall']==0
    pd.DataFrame(rows).to_csv(D/'controls_sensitivity.csv',index=False)
    neg=t[~t.positive].copy()
    neg['ml_pass']=neg.ml>cut
    neg['relative_to_real_OO']=(neg.ml_period/neg.oo_period_real-1).abs()
    neg['rank']=neg.ml.rank(ascending=False,method='min').astype(int)
    neg.loc[(neg['rank']<=100)|neg.ml_pass|neg.oo.eq(1)].sort_values('rank').to_csv(D/'controls_tail.csv',index=False)
    def stat(h):
        return dict(n=len(h),hosts=h.source_id.nunique(),empirical=int((h.noise=='empirical').sum()),
            ruwe_gt14=int((h.ruwe>1.4).sum()),observed_oo=int(h.oo_real.sum()),
            observed_ml=int((h.ml_real>cut).sum()),both=int((h.oo.eq(1)&h.ml_pass).sum()))
    summary={k:stat(h) for k,h in [('oo_fp',neg[neg.oo==1]),('ml_fp',neg[neg.ml_pass]),('ml_top100',neg.nlargest(100,'ml')),('controls',neg)]}
    (D/'controls_tail.json').write_text(json.dumps(summary,indent=2))
    print(summary)
if __name__=='__main__':main()
