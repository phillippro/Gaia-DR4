"""Paired complementary detections and a sensitivity analysis for the true field's composition."""
from evaluate import *
def join(k):
    a=pd.read_parquet(D/f'{k}_pairs.parquet')
    b=pd.read_parquet(D/f'{k}_decisions.parquet')
    z=a.merge(b,on=['source_id','trial'],validate='one_to_one')
    assert len(z)==200000
    if k=='field':assert z.kind.lt(2).all()
    return z
def breakdown(z,name):
    a=z[z.positive]
    only=a[a.ml_correct & ~a.oo_correct]
    converse=a[~a.ml_correct & a.oo_correct]
    def stats(t):
        return dict(n=len(t),oo_selected=int(t.oo.sum()),ml_selected=int(t.ml_selected.sum()),
            ml_period_match=int(t.ml_period_match.sum()),oo_period_match=int(t.oo_period_match.sum()),
            oo_rejected_match=int((t.oo_period_match&(t.oo==0)).sum()),
            oo_reject_pre=int((t.triage_pass==0).sum()),reasons=t.reason.value_counts().to_dict())
    obj=dict(ML_only_correct=stats(only),OO_only_correct=stats(converse),
        ML_wrong_period=stats(a[a.ml_selected&~a.ml_period_match]),
        OO_wrong_period=stats(a[(a.oo==1)&~a.oo_period_match]),
        OO_correct_period_rejected=stats(a[a.oo_period_match&(a.oo==0)]))
    (D/f'{name}_failure.json').write_text(json.dumps(obj,indent=2))
def additional(z):
    # Each unique physical template gets equal total weight, and each noise experiment half.
    z=z.copy();blocks=z.groupby('source_id').trial.transform('size')
    z['w']=2/blocks;neg=z[~z.positive];a=z[z.positive]
    assert np.isclose(a.w.sum(),6367)
    def summarize(x,g):
        p=x[x.positive];n=x[~x.positive];d={'group':g,'stars':p.source_id.nunique(),'n':len(p)}
        for m in ['oo','ml']:
            take='oo' if m=='oo' else 'ml_selected'
            d[m+'_fpr']=np.average(n[take],weights=n.w);d[m+'_recovery']=np.average(p[m+'_correct'],weights=p.w)
            d[m+'_detection']=np.average(p[take],weights=p.w)
        return d
    aux=[summarize(z,'field_all')]
    for col in ['g_bin','noise']:
        for k,v in z.groupby(col):aux.append(summarize(v,f'{col}_{k}'))
    pd.DataFrame(aux).to_csv(D/'star_weighted.csv',index=False)
    # Independent blocks for spectral stages and the three-way performance grid.
    extra=[]
    for i,group in a.groupby('g_bin'):
        for j,v in group.groupby('m_bin'):
            extra.append(dict(g_bin=i,m_bin=j,n=len(v),ml_det=v.ml_selected.mean(),oo_det=v.oo.mean(),ml_rec=v.ml_correct.mean(),oo_rec=v.oo_correct.mean(),
                alpha_mas=v.a0.median(),snr=v.snr.median(),d_med_pc=v.distance_pc.median()))
    pd.DataFrame(extra).to_csv(D/'g_mass.csv',index=False)
    # Same source, pair, different background. No changes to the global operating point.
    c=a[a.noise=='synthetic'].copy();d=a[a.noise=='empirical'].copy()
    # pair indexes reset per host, within-host order is guaranteed by the generator.
    for part in (c,d):part['slot']=part.groupby('source_id').pair.rank(method='first').astype(int)
    b=c.merge(d,on=['source_id','slot'],validate='one_to_one',suffixes=('_s','_e'))
    for col in ['P','m2_mj','e','cos_i','a0']:assert (b[col+'_s']==b[col+'_e']).all()
    assert len(b)==50000
    for key in ['ml_correct','oo_correct']:
        u=b[key+'_s'];w=b[key+'_e'];print('paired',key,'lost',int((u&~w).sum()),'gained',int((~u&w).sum()))
def real():
    th=pd.read_csv(D/'field_summary.csv',float_precision='round_trip').iloc[0]['cut']
    v=pd.read_csv(R/'observed/scores.csv',dtype={'source_id':'int64','region':str},float_precision='round_trip')
    assert len(v)==6405 and v.oo_error.isna().all()
    v['g_bin']=np.searchsorted([12.,14.,15.],v.G,side='right')
    v['ml_pass']=v.ml>th
    v['both']=v.ml_pass&(v.oo==1)
    v['agreement']=v.both&(abs(v.ml_period/v.oo_period-1)<.05)
    v['ML_only']=v.ml_pass&(v.oo==0)
    v['OO_only']=(~v.ml_pass)&(v.oo==1)
    v['conditional']=v.ML_only&((v.ml_period/v.oo_period-1).abs()<.05)
    rows=[]
    for k,t in [('all',v)]+list(v.groupby('g_bin')):
        rows.append(dict(group=k,n=len(t),cut=th,**{label:int(t[label].sum()) for label in ['ml_pass','oo','both','agreement','ML_only','OO_only','conditional']}))
    pd.DataFrame(rows).to_csv(D/'observed_summary.csv',index=False)
    v[v.ml_pass|(v.oo==1)].sort_values(['both','ml'],ascending=False).to_csv(D/'observed_candidates.csv',index=False)
    print(rows[0])
if __name__=='__main__':
    k=sys.argv[1] if len(sys.argv)>1 else 'field'
    z=join(k)
    breakdown(z,k)
    if k=='field':additional(z);real()
