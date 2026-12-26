"""Embed reduced scan geometry and each displayed model in a local browser viewer."""
from paths import *
import json
TAG={'Tau Ceti':'τ Ceti','Delta Pav':'δ Pav','Beta Hyi':'β Hyi','Tabit':'π³ Ori','Rana':'δ Eri','Alpha Cir':'α Cir'}
ORDER=['Tau Ceti','Delta Pav','Beta Hyi','Tabit','Rana','HIP 112724','HIP 68895','HIP 83000',
       'Beta Hyi OA','Alpha Cir','HD 33564','HD 113337','HD 128198','HD 82747',
       'Delta Pav OA','Tabit OA','Alpha Cir OA','HD 33564 OA']
def main():
    samples={}
    stats=out('epoch_statistics').set_index('source_id')
    full=out('joint_fixed').query("method=='median' and variant=='base'")
    data=out('joint_points').query("method=='median' and variant=='base'")
    rv=out('velocity_test').query("series=='primary' and not slope").set_index('label')
    space=out('rvs_fits').query("sample=='case' and noise=='profile' and selection=='keep'").set_index('label')
    projections=out('projection_checks').set_index(['sample','label'])
    field={}
    for key,q in out('magnitude_orbits').groupby(['sample','label']):
        assert len(q)==6 and not q.duplicated(['method','k']).any()
        field[key]=q[['method','k','prediction','catalog','raw_gain','corrected_gain','base_gain','G_min','G_max','inside']].to_dict(orient='records')
    sid_set=set(projections.reset_index().source_id)
    for sid,d in out('scans').groupby('source_id'):
        if sid not in sid_set:continue
        samples[sid]=dict(G=round(stats.loc[sid].G,4),visits=d[['year_offset','east','north','mu_e','mu_n','pf']].round(13).values.tolist(),
                          ids=d.transit_id.to_list())
    options=[]
    for key,group in [('orbits','case'),('oa_elements','family')]:
        a=out(key)
        if group=='case':a=a.set_index('label').loc[ORDER].reset_index()
        else:
            a['G']=a.source_id.map(stats.G)
            a=a.sort_values('G')
        for j,r in enumerate(a.itertuples()):
            sid=r.source_id;cmp=projections.loc[(group,r.label)]
            name=TAG.get(r.label.removesuffix(' OA'),r.label.removesuffix(' OA'))
            if r.label=='HIP 80816':name='β Herculis (HIP 80816)'
            kind={'Kervella A.8':'K26','OA supp':'OA supplementary','OA main':'OA main',
                 'Orbital supp':'Orbital supplementary','OA Jerk main':'OA + jerk'}[r.origin]
            rec=dict(name=name,label=r.label,HIP=str(int(r.HIP)) if pd.notna(r.HIP) else '',
                     HD=str(int(r.HD)) if pd.notna(r.HD) else '',sid=sid,origin=kind,source=group,P=r.P,e=r.e,t0=r.t0,i=r.inc,
                     O=r.node,w=r.omega,alpha=r.alpha*1.e3,C=cmp.C,plx=r.plx,K=r.K,loss=cmp.parallax_loss,
                     yr=cmp.circular_offset_power_at_year,at=cmp.circular_offset_power_at_period,
                     offset=cmp.equivalent_AL_offset,models={},field=field[group,r.label])
            if group=='case':
                rec['fit']=j+1
                q=full[full.label==r.label]
                use=data[data.label==r.label]
                c=rv.loc[r.label] if r.label in rv.index else space.loc[r.label]
                rec['B']=c.b;rec['se']=c.se if r.label in rv.index else c.se_group
                for m in q.itertuples():
                    outm=dict(extrapolated=bool(m.extrapolated),K=m.K,alpha=m.alpha_mas,i=m.inc,hip=m.hipversion,sign=m.node_sign,blocks={})
                    for mode,block in use[use.model==m.model].groupby('block'):
                        z=block.sort_values('t')
                        outm['blocks'][mode]=z[['t','value','error','fixed','common']].round(8).values.tolist()
                    rec['models'][m.model]=outm
            options.append(rec)
    assert len(options)==165
    archive=out('annual_orbits').set_index('source_id')
    assert len(archive)==147
    archive=archive.astype(object).where(archive.notna(),None).to_dict(orient='index')
    content=json.dumps(dict(cases=options,samples=samples,annual=archive),separators=(',',':'),allow_nan=False,ensure_ascii=False)
    template=(R/'inspector.template').read_text()
    assert template.count('__DATA__')==1
    document=template.replace('__DATA__',content.replace('<',r'\u003c'))
    (R/'Inspector.html').write_text(document)
    print('Offline viewer with',len(options),'tracks on',len(samples),'sources.',len(document.encode()),'bytes')
if __name__=='__main__':main()
