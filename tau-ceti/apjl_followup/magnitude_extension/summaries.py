"""Compare the orientation and parallax projections. Summarize the field cohort."""
import sys
from select_sample import BASE, DATA, RAW, ROOT, read, save, np, pd, G_BINS
from detector_pairs import order_stat, SKY, METHODS, contrasts
from directions import counts, labels
from scipy.stats import spearmanr
sys.path.insert(0,str(BASE))
from orbit_check import cosine

def corr(x,y):
    return float(spearmanr(x,y)[0]) if len(x)>=5 else np.nan

def bright_scans():
    vis=read(BASE/'out/scans.tsv')
    ori=read(BASE/'out/orientation.tsv').set_index('source_id')
    cols=read(DATA/'colour_orbits.tsv').set_index('source_id')
    out=[]
    for sid,q in vis[vis.source_id.isin(ori.index)].groupby('source_id'):
        z=q[SKY].to_numpy()
        v=q.template.to_numpy()
        c=cosine(z,v)
        np.testing.assert_allclose(c,ori.loc[sid,'cos_minus'],atol=1e-9)
        est=np.linalg.lstsq(z,v,rcond=None)[0]
        v4=v-z[:,:4]@np.linalg.lstsq(z[:,:4],v,rcond=None)[0]
        v5=v-z@est
        loss=1.-v5@v5/(v4@v4)
        out.append(dict(source_id=sid,visits=len(v),accepted=q.ccd.sum(),C=c,C_color=cols.loc[sid,'C_color'],
                        loss=loss,parallax_oa_minus_single_pred_uas=-est[-1],status='ok'))
    z=pd.DataFrame(out)
    assert len(z)==147 and z.source_id.is_unique
    return z

def alignments():
    a=read(DATA/'parallax_sample.tsv')
    b=bright_scans()
    x=read(DATA/'orbit_stars.tsv')
    assert len(x)==576
    d=pd.concat([b,x[list(b.columns)]],ignore_index=True)
    assert set(d.source_id)==set(a.source_id) and d.source_id.is_unique
    a=a.merge(d,on='source_id',validate='one_to_one')
    a['measured_difference_uas']=1.e3*a.delta
    a['model_residual_uas']=a.measured_difference_uas-a.parallax_oa_minus_single_pred_uas
    a['same_sign']=(a.C>0)==(a.S>0)
    a.loc[a.C.isna(),'same_sign']=False
    save('alignments',a)
    a=a[a.status=='ok']
    rows=[]
    for run,x in list(a.groupby('run'))+[('both_bright',a[a.G<6])]:
        groups=labels(x) if run!='both_bright' else [('G<6',x)]
        for label,g in groups:
            for period,k in [('central',g.center),('adjacent',~g.center),('350_380',g.near)]:
                t=g[k]
                if len(t)==0:continue
                assert t.C.notna().all()
                s=counts('C',t)
                y=t.measured_difference_uas
                u=t.parallax_oa_minus_single_pred_uas
                rows.append(dict(run=run,band=label,period=period,**s,
                    agree=int(t.same_sign.sum()),pos_s=int((t.S>0).sum()),rho=corr(t.S,t.C),
                    median_abs_C=t.C.abs().median(),median_abs_S=t.S.abs().median(),
                    n_near=int(t.near.sum()),
                    ccolor_n=t.C_color.notna().sum(),ccolor_pos=(t.C_color>0).sum(),
                    rho_difference=corr(y,u),rho_D_C=corr(t.abs_D,t.C),rho_D_loss=corr(t.abs_D,t.loss),
                    med_diff=y.abs().median(),med_proj=u.abs().median(),med_abs_resid=(y-u).abs().median(),
                    med_loss=t.loss.median(),delta_pos=int((y>0).sum()),matches=int((y*u>0).sum())))
    t=pd.DataFrame(rows)
    save('alignment_summary',t)
    print(t[t.period=='central'][['run','band','pos','n','frac','median','agree','rho','rho_difference','med_diff','med_proj']].round(3).to_string(index=False))

def fields():
    a=read(DATA/'field_stars.tsv')
    c=read(DATA/'field_roster.tsv')
    assert len(a)==475 and set(a.source_id)==set(c[c.use].source_id)
    assert set(a.source_id).isdisjoint(read(DATA/'parallax_sample.tsv').source_id)
    rows=[]
    for band in G_BINS:
        t=a[a.band==band]
        g=t[t.status=='ok']
        for m in METHODS:
            k=m+'_'
            y=g[k+'offset']
            inside=lambda x: (x>=310.)&(x<410.)
            before=inside(g[k+'peak'])
            after=inside(g[k+'fit_peak'])
            lo,hi=order_stat(y)
            rows.append(dict(band=band,method=m,requested=int((c.band==band).sum()),selected=len(t),
                n=len(g),failed=len(t)-len(g),n_two=int((t.params==3).sum()),
                used_two=int((g.params==3).sum()),visits=g.visits.sum(),accepted=g.accepted.sum(),
                negative=int((y<0).sum()),median=y.median(),lower=lo,upper=hi,q25=y.quantile(.25),q75=y.quantile(.75),
                med_error=g[k+'offset_se'].median(),sat=g.f_sat.median(),gate4=g.f_gate4.median(),
                free_n=g.offset_color.notna().sum(),free=g.offset_color.median(),
                before=before.sum(),after=after.sum(),both=(before&after).sum(),
                left=(before&~after).sum(),entered=(~before&after).sum()))
    t=pd.DataFrame(rows)
    save('faint_field_summary',t)
    print(t[t.method=='median'].round(2).to_string(index=False))

def compare_fields():
    """Repeat the pair test on the disjoint, fainter field sample."""
    s=read(DATA/'field_stars.tsv')
    s=s[s.status=='ok'].set_index('source_id')
    v=read(DATA/'field_visits.tsv')
    sets=[]
    assert set(v.source_id)==set(s.index)
    for sid,d in v.groupby('source_id',sort=True):
        q=s.loc[sid]
        for row in contrasts(d.sort_values('year_offset',kind='stable')):
            sets.append(dict(source_id=sid,band=q.band,G=q.G,**row))
    a=pd.DataFrame(sets)
    assert len(a)==2*len(s)
    save('faint_pairs',a)
    rec=[]
    for (b,m),t in a.groupby(['band','method']):
        for name in ['all_pairs','first_1','first_2','same_row','triplet','common','contrast','contrast_rows']:
            y=t[name].dropna()
            if len(y)==0:continue
            low,high=order_stat(y)
            rec.append(dict(band=b,method=m,stat=name,stars=len(t),n=len(y),positive=int((y>0).sum()),
                median=y.median(),lower=low,upper=high,q25=y.quantile(.25),q75=y.quantile(.75),
                pairs=int(t.all_pairs_n.sum()),pairs_used=int(t.loc[t.all_pairs.notna(),'all_pairs_n'].sum())))
    result=pd.DataFrame(rec)
    save('faint_pair_summary',result)
    print(result.query("method=='median' and stat=='all_pairs'").round(2).to_string(index=False))

def narrow():
    a=read(DATA/'sky_directions.tsv')
    rows=[]
    for run,q in a.groupby('run'):
        for label,g in labels(q):
            near=g.period.ge(350.)&g.period.lt(380.)
            for period,z in [('central',g[g.center]),('adjacent',g[~g.center]),('350_380',g[near]),
                             ('other_central',g[g.center&~near])]:
                if len(z):
                    rows.append(dict(run=run,band=label,period=period,**counts('S',z),
                        changed=int(((z.S>0)!=(z.S_512>0)).sum())))
    save('sky_intervals',pd.DataFrame(rows))
if __name__=='__main__':
    narrow()
    alignments()
    fields()
    compare_fields()
