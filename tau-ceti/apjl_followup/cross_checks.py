"""Independent projection implementation and velocity sensitivities, from reduced tables."""
from paths import *
import orbit_check as ck
import rvs
from scipy.stats import binomtest
from kepler import unit_rv

def geometry():
    visits={k:v for k,v in out('scans').groupby('source_id')}
    comp=out('constant_cases')
    res=[]
    for sample,tab in [('family',out('oa_elements')),('case',out('orbits'))]:
        compare=comp[comp['sample']==sample].set_index('label')
        assert compare.index.is_unique
        for r in tab.itertuples():
            v=visits[r.source_id];t=v.year_offset.values
            X=v[['east','north','mu_e','mu_n','pf']].values
            args=ck.rowargs(r._asdict())
            z=ck.measure(t,X,*args)
            y=ck.prediction(t,X,*args)
            if sample=='family':np.testing.assert_allclose(y,v.template,atol=1.e-7)
            ref=compare.loc[r.label]
            delta=np.array([z['C']-ref.cosine,z['equivalent_AL_offset']+ref.offset_uas,z['circular_offset_power_at_period']-ref.at_P,z['circular_offset_power_at_year']-ref.R_year])
            assert np.max(abs(delta))<1e-7
            def weighted(group):
                inv=1/v.groupby(group)['source_id'].transform('size')
                return ck.cosine(X,y,inv)
            z['grouped']=weighted('group');z['balanced_fov']=weighted('fov')
            for f in [1,2]:
                i=v.fov.values==f
                z['fov'+str(f)]=ck.cosine(X[i],y[i]) if i.sum()>=10 and np.linalg.matrix_rank(X[i])==5 else np.nan
            vals=[]
            for g in v.group.unique():
                i=v.group.values!=g
                vals.append(ck.cosine(X[i],y[i]))
            z.update(omit_min=min(vals),omit_max=max(vals),n_flips=int(sum(np.sign(vals)!=np.sign(z['C']))),
                     abs_delta_C=abs(delta[0]),abs_delta_offset=abs(delta[1]),abs_delta_power=np.max(abs(delta[2:])))
            res.append(dict(sample=sample,label=r.label,source_id=r.source_id,**z))
    table=save('projection_checks',res,15)
    merged=out('orientation').merge(table[table['sample']=='family'],on='source_id',validate='one_to_one')
    rows=[]
    for name,q in [('extreme',merged[merged.G<3.81]),('bright',merged[merged.G<4]),
                    ('fainter',merged[(merged.G>=4)&(merged.run=='supp')]),('external',merged[merged.external&(merged.G<3.81)])]:
        for b,d in q.groupby('middle'):
            for k in ['C','balanced_fov','grouped','fov1','fov2','omit_min','omit_max']:
                s=d[k].dropna()
                rows.append(dict(sample=name,middle=b,key=k,total=len(d),n=len(s),pos=(s>0).sum(),median=s.median(),low=s.min(),high=s.max()))
    p=save('projection_sensitivity',rows)
    print('Maximum differences',table[['abs_delta_C','abs_delta_offset','abs_delta_power']].max().to_numpy())
    print(p[(p['sample']=='extreme')&p.middle].round(3).to_string(index=False))

def spectroscopy():
    orient=out('orientation')
    tab=out('rvs_fits').query("sample=='family' and selection=='keep' and noise=='profile'").copy()
    rv=out('rvs_rows')
    summ=tab.merge(orient[['source_id','HIP','G','cos_minus','run','middle','gclass','strict_sample','external']],on='source_id')
    assert len(summ)==len(tab)
    rows=[]
    rec={t.source_id:t for t in out('oa_elements').itertuples()}
    for x in summ.itertuples():
        r=rec[x.source_id]
        d=rvs.data(rv,r.source_id)
        u=unit_rv(d.t.to_numpy(),r)
        g=np.r_[0,np.cumsum(np.diff(d.t)>7.)]
        w=[]
        for group in np.unique(g):
            k=g!=group
            if sum(k)<3 or np.ptp(u[k])<1.e-7:continue
            jit,cost,b,err,sig=rvs.solve(np.column_stack([np.ones(k.sum()),u[k]]),
                                        d.rv.values[k],d.sigma.values[k])
            w.append(b[-1])
        row=dict(source_id=r.source_id,min_delete=np.min(w) if w else np.nan,max_delete=np.max(w) if w else np.nan,n_delete=len(w))
        rows.append(row)
    allstars=summ.merge(pd.DataFrame(rows),on='source_id')
    allstars['fixed_minus_null']=allstars.dev_null-allstars.dev_fixed
    allstars['strong_coverage']=(allstars.n>=10)&(allstars.groups>=6)&(allstars.span>=allstars.period)
    save('rvs_checks',allstars)
    comp=orient.merge(allstars[['source_id','n','strong_coverage','fixed_minus_null','upper_t','K']],how='left',on='source_id')
    cat=[]
    for (run,G,mid),part in comp.groupby(['run','gclass','middle']):
        for sel in ['usable','coverage']:
            d=part[part.n.notna() if sel=='usable' else part.strong_coverage.eq(True)]
            cat.append(dict(run=run,gclass=G,middle=mid,selection=sel,total=len(part),compared=len(d),
                            preferred=(d.fixed_minus_null>0).sum(),upper_below=(d.upper_t<d.K).sum(),positive_c=(d.cos_minus>0).sum()))
    save('rvs_summary',cat)
    sub=allstars[allstars.middle&(allstars.G<4)]
    print(sub[['label','G','cos_minus','K','b','se_group','min_delete','max_delete','fixed_minus_null']].round(2).to_string(index=False))

if __name__=='__main__':
    geometry()
    spectroscopy()

