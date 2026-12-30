"""Summarize the paired substitutions. Each trial has one initial orbit
and two integrations. Fractions shown describe sampled states only."""
from robust_summary import *
from collections import Counter
def outcomes(g,sub):
    n=len(g)
    z=dict(sub,n=n)
    z.update(pairs=len({(r['seed'],r['trial'])for r in g}),n_rep=len(set(floats(g,'rep'))))
    assert n==z['pairs']
    join(z,g,'P alpha ecc q mA mB ac ec relA relB A_planned_yr A_wide_cycles B_wide_cycles')
    for k in 'AB':
        tags=['retained','large_change','unbound','pericentre','escape','close']
        num=Counter(r[k+'_status'] for r in g)
        assert set(num)<=set(tags)
        for t in tags:z[k+'_'+t]=num[t]
        fine=[r for r in g if r[k+'_fine']]
        z[k+'_refined']=len(fine)
        z[k+'_same_fine']=sum((r[k+'_fine']=='retained')==(r[k+'_status']=='retained')for r in fine)
        z[k+'_max_de']=max(floats(g,k+'_de'))
        z[k+'_retained_max_de']=max((float(r[k+'_de']) for r in g if r[k+'_status']=='retained'),default=0.)
        z[k+'_max_fine_de']=max(floats(fine,k+'_fine_error'),default=0.)
        z[k+'_fraction']=num['retained']/n
        z[k+'_short']=sum(r[k+'_short']=='retained'for r in g)
        z[k+'_truncated']=sum(r[k+'_partial_span']=='True'for r in g)
        z[k+'_geom']=sum(int(r['geom'+k]) for r in g)
        z[k+'_miss']=sum(int(r['geom'+k])==0 and r[k+'_status']=='retained' for r in g)
        z[k+'_fail']=sum(int(r['geom'+k])==1 and r[k+'_status']!='retained' for r in g)
        z[k+'_stopped_c']=sum(r[k+'_event']=='c'for r in g)
        v=[sum(r[k+'_status']=='retained' for r in t)/len(t) for _,t in sorted(group(g,'rep').items())]
        z[k+'_frac_lo']=min(v);z[k+'_frac_hi']=max(v)
    for label,a,b in [('both',1,1),('onlyA',1,0),('onlyB',0,1),('neither',0,0)]:
        z[label]=sum((r['A_status']=='retained')==a and (r['B_status']=='retained')==b for r in g)
    assert z['both']+z['onlyA']==z['A_retained'] and z['both']+z['onlyB']==z['B_retained']
    z['diff']=(z['onlyB']-z['onlyA'])/n
    return z
def run(part=False):
    data=stack('tables/tdynamics_*csv')
    result=[];strata=[];steps=[]
    for (window,source),g in sorted(group(data,'window source').items()):
        assert max(floats(g,'vector_check'))<2.e-9 and max(floats(g,'sky_check'))<2.e-7
        for col in ('delta_check','stellar_check','prior_check','inversion'):assert max(floats(g,col))<1.e-5
        cycles='40' if window=='common' else '100'
        assert all(r['planned_cycles']==cycles for r in g)
        v=dict(key=g[0]['key'],case=g[0]['case'],window=window,source=source,cycles=cycles)
        row=outcomes(g,v);result.append(row)
        if not part:assert len(g)==(144 if cycles=='40' else 256)
        if window=='common':assert row['A_geom']==row['B_geom']==len(g)
        for (rep,),sample in sorted(group(g,'rep').items()):
            assert len(sample)==(72 if window=='common' else 128)
            steps.append(outcomes(sample,dict(v,rep=rep,seed=sample[0]['seed'])))
        for field in ['ecc','relA','relB']:
            for a,b in ([(0.,.3),(.3,.6),(.6,.81)] if field=='ecc' else [(0.,40.),(40.,140.),(140.,180.00001)]):
                sub=[r for r in g if a<=float(r[field])<b]
                if not sub:continue
                strata.append(outcomes(sub,dict(v,field=field,lo=a,hi=b)))
    if not part:
        assert len(result)==15 and len(steps)==30 and len(data)==3504
        assert len(set(r['seed'] for r in data))==30
    name=('partial_' if part else '')+'assign_orbits'
    summary(name,result);summary(name+'_runs',steps);summary(name+'_by_orbit',strata)
if __name__=='__main__':run('--part' in sys.argv)
