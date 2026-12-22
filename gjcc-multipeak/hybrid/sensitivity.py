"""Post-evaluation checks only. Never select a model or a deployment rule from these diagnostics."""
from diagnostics import read,compare,checklock,pd,np,OUT
def main():
    t=read()
    lock=checklock()
    sel=t.loc[t.positive].copy()
    records=[]
    for by,x in [('m_bin',sel.m_bin),('g_bin',sel.g_bin),('p_bin',sel.p_bin),
            ('snr',np.searchsorted([.1,.3,1,3,10],sel.snr,side='right'))]:
        for k,u in sel.groupby(x):
            row={'dimension':by,'bin':k,'n':len(u),'n_star':u.source_id.nunique(),
                'median_distance_pc':u.distance_pc.median(),'median_m1_msun':u.m1_msun.median(),
                'median_n':u.n_obs.median(),'median_sigma_mas':u.median_sigma.median(),
                'median_a0_mas':u.a0.median(),'median_snr':u.snr.median(),'frac_snr_lt_1':(u.snr<1).mean()}
            for m in ['hy','oo','ml']:
                row[m+'_detection']=u['matched_'+m].mean()
                row[m+'_recovery']=u['matched_'+m+'_correct'].mean()
            records.append(row)
    pd.DataFrame(records).to_csv(OUT/'strength.csv',index=False)
    rows=[]
    for basis,y in [('all',t),('excluding_paired_failed_cases',None)]+[('drop_'+r,t.loc[t.region!=r]) for r in sorted(t.region.unique())]:
        if y is None:
            f=t.error.ne('').groupby([t.source_id,t.pair]).transform('any')
            y=t.loc[~f].copy()
        assert len(y)==2*y.positive.sum() and not y.duplicated(['source_id','trial']).any()
        # Recalibrate matched thresholds for each subset. Only frozen deployment flags transfer.
        if basis!="all":y=y.drop(columns=[k for k in y if k.startswith("matched_")])
        cmp=compare(y,['hy','oo','ml'],lock['cuts'])
        cmp['sample']=basis
        cmp['n_pos']=len(y)//2
        rows.append(cmp)
    pd.concat(rows).to_csv(OUT/'leave_region.csv',index=False)
    tail=[]
    for key,u in t.loc[~t.positive].groupby('noise'):
        for tag in ['hy','ml','oo']:
            s=u.loc[u['matched_'+tag]]
            tail.append(dict(noise=key,method=tag,n_neg=len(u),fp=len(s),fp_hosts=s.source_id.nunique(),
                fp_regions=s.region.nunique(),max_fp_per_host=int(s.source_id.value_counts().max()) if len(s) else 0,
                ml4_gt_9995=int((u.ml>.9995).sum()),fp_deploy=int(u['deploy_'+tag].sum())))
    pd.DataFrame(tail).to_csv(OUT/'control_hosts.csv',index=False)
    print(pd.DataFrame(tail).to_string(index=False))

def grade_counts():
    flags=pd.read_parquet(OUT/'decisions.parquet')
    pred=pd.read_parquet(OUT.parent/'predictions.parquet')
    z=flags.merge(pred,on=['source_id','trial'],validate='one_to_one')
    score=z[['r_raw','r_clean','r_oo']].max(axis=1)
    rows=[]
    for p in ('matched','deploy'):
        for label,cut in [('A',.95),('AB',.8),('ABC',.5),('all',0)]:
            mask=z[p+'_hy'] & (score>=cut)
            n=int((z.positive & mask).sum())
            f=int((~z.positive & mask).sum())
            k=int((z[p+'_hy_correct'] & mask).sum())
            rows.append(dict(protocol=p,grades=label,score_at_least=cut,fp=f,tp=n,correct=k,fpr=f/(~z.positive).sum(),
                detection=n/z.positive.sum(),recovery=k/z.positive.sum(),correct_given_positive_selected=k/n if n else None))
    pd.DataFrame(rows).to_csv(OUT/'grade_counts.csv',index=False)
if __name__=='__main__':
    main()
    grade_counts()
