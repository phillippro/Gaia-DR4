"""Supplementary checks of multiplicity, solution flags, sky and peak selection."""
from paths import *
from scipy.stats import fisher_exact,binomtest
def multiple():
    multi=[]
    for k in ['multi_m','multi_s']:
        t=inp(k)
        t=t[t.solution_type.str.startswith('OrbitalAlternative')].copy()
        t['solution_origin']='nss_multiple_orbits'+('_supp' if k=='multi_s' else '')
        multi.append(t)
    x=pd.concat(multi,ignore_index=True)
    v=pd.concat([inp('val1'),inp('val2')],ignore_index=True)
    keys=['source_id','solution_type','solution_origin']
    q=x.merge(v[keys+['model_type','strict_sample']],how='left',on=keys,validate='one_to_one',indicator=True)
    q['match']=q._merge.eq('both')
    missing=v[~v.set_index(keys).index.isin(x.set_index(keys).index)]
    assert q.match.sum()+len(missing)==len(v)
    assert not set(missing.source_id)&set(out('bright_nss').source_id)
    save('unmatched_validation',missing[keys+['model_type','periodogram_period']])
    rows=[]
    for (origin,tag),t in q.groupby(['solution_origin','solution_type']):
        for sample,d in [('all',t),('G<4',t[t.phot_g_mean_mag<4]),('4-6',t[t.phot_g_mean_mag.between(4.,6.,inclusive='left')])]:
            a=d[window(d.period)|window(d.period2)]
            h=d[central(d.period)|central(d.period2)]
            rows.append(dict(origin=origin,solution_type=tag,sample=sample,n=len(d),match=d.match.sum(),
                window=len(a),window_match=a.match.sum(),central=len(h),central_match=h.match.sum(),
                central_strict=int(h.strict_sample.eq(True).sum()) if tag=='OrbitalAlternativeMultiple' else np.nan))
    save('multiple_flags',rows)
def signatures():
    h=out('orientation')
    z=out('oa_covariance')
    s=out('orientation_scores')
    d=h.merge(z,on='source_id',validate='one_to_one')
    assert len(d)==147
    d['axis_snr']=d.source_id.map(out('targets').set_index('source_id').eval('semi_major_axis / semi_major_axis_error'))
    d['sector']=(d.source_id.map(
        out('constant_response').set_index('source_id').lon)//90).astype(int)+(d.source_id.map(
        out('constant_response').set_index('source_id').lat)>0).astype(int)*4
    rows=[]
    for sample,t in [('all',d),('external',d[d.external]),('strict',d[d.strict_sample]),
                     ('5sigma',d[d.axis_snr>=5.]),('finite',d[d.used_y]),('blue',d[d.color<.545]),
                     ('in_colour',d[Czone(d.color)]),('red',d[d.color>1.545])]:
        for run,q in t.groupby('run'):
            for bright in [3.81,4.]:
                for group,a in [('central',q[q.middle]),('shoulder',q[~q.middle])]:
                    b=a[a.G<bright];f=a[a.G>=4]
                    x=int((b.cos_minus>0).sum());y=int((f.cos_minus>0).sum())
                    cx=np.array([[x,len(b)-x],[y,len(f)-y]])
                    r=dict(sample=sample,run=run,band=group,boundary=bright,bright=len(b),pos_b=x,fainter=len(f),pos_f=y,
                           b_sectors=b.sector.nunique(),b_usable=int(b.used_y.sum()),
                           b_stable_sign=int((b.cos_q05>0).sum()),f_usable=int(f.used_y.sum()),
                           f_stable_sign=int((f.cos_q05>0).sum()))
                    if len(b):r['sign_p']=binomtest(x,len(b)).pvalue
                    if len(f) and len(b):r['odds'],r['fisher_p']=fisher_exact(cx)
                    rows.append(r)
    save('sign_sensitivity',rows)
    # Each of these is a same-data diagnostic. No independent validation claim.
    blue=h[h.eligible&h.middle]
    gamma=[]
    for sample,v in [('all',blue),('external',blue[blue.external]),('strict',blue[blue.strict_sample])]:
        for (method,key),p in s[s.source_id.isin(v.source_id)].groupby(['method','model']):
            r=dict(sample=sample,method=method,model=key,n=len(p))
            for kind in ['fixed','signed','free']:
                x=p['gain_'+kind].values
                for nm,data in [('median',np.median(x)),('min',min(x)),('max',max(x)),('improve',(x>0).sum())]:
                    r[kind+'_'+nm]=data
            gamma.append(r)
    save('eligible_checks',gamma)
def population():
    m=out('bright_nss')
    x=out('epoch_statistics')
    x=x.merge(inp('bright6')[['source_id','astrometric_n_good_obs_al']],on='source_id',validate='one_to_one')
    assert np.all(x.published_good==x.astrometric_n_good_obs_al)
    print('accepted vs source table',np.sum(x.used==x.published_good),len(x),x.used.sum(),x.published_good.sum())
    bs=m[['source_id','middle']].drop_duplicates()
    print('both centre and shoulders',bs.source_id.duplicated().sum())
    print(out('sign_sensitivity').query("run=='supp' and sample=='all' and band=='central'").to_string(index=False))
if __name__=='__main__':
    multiple();signatures();population()

