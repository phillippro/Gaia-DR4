"""Audit held field residuals and injection tests on HD 164507 B.
No catalogue period or orbit quality entered the control selection.
"""
from window_view import *
def nearby():
    P=W+'fieldMain/'
    C=read(W+'comparison.csv');cache=read(W+'control_counts.csv')
    assert len(C)==len(cache)==96
    sid0=names()['w27']['b_id']
    index={r['source_id']:r for r in C}
    assert len(index)==96 and sid0 not in index
    allowed={r['source_id'] for r in cache if int(r['keep'])>=20}
    assert len(allowed)==87 and sum(floats(cache,'keep'))==5089
    y=stack(P+'period*csv')
    assert len(y)==180 and len(y)==len(group(y,'source_id version'))
    coord=read(P+'coherent.csv')
    prox=read(P+'proxy.csv')
    assert len(coord)==2 and len(prox)==67
    assert {r['transit_id']for r in prox}=={r['transit_id']for r in read('results/hd164507_windows.csv')}
    assert all(int(v['n'])==87 and int(v['visits'])==sum(int(x['keep']) for x in cache if x['source_id']in allowed)for v in coord)
    assert set(r['source_id']for r in y)==allowed|{sid0}
    for x in y:
        target=x['source_id']==sid0
        x['target']=int(target)
        if not target:
            for k,v in index[x['source_id']].items():
                if k!='source_id':x['control_'+k]=v
        assert int(x['sims'])==8192 and all(0.<float(x[k])<=1. for k in ('wild','unit','unit_fixed','wild_fixed'))
    q=[r for r in y if r['target']]
    out=[]
    for label in ('unadjusted','local'):
        g=[v for v in y if v['version']==label and not v['target']]
        u,=[t for t in q if t['version']==label]
        assert len(g)==87
        for title,z in [('all',g),('closer',sorted(g,key=lambda x:float(x['control_distance']))[:40]),
                        ('quiet',[r for r in g if r['control_ruwe']and float(r['control_ruwe'])<1.35 and int(r['control_ipd_frac_multi_peak']or 0)<5])]:
            a=dict(version=label,panel=title,n=len(z),near=sum(floats(z,'near')))
            for k in ('fixed','fixed_unit','peak','peak_unit','logZ025','logZ100','wild_fixed','unit_fixed','wild','unit'):
                q0=float(u[k])
                stronger=sum(v<=q0 if k.startswith(('unit','wild'))else v>=q0 for v in floats(z,k))
                a[k]=q0;a['above_'+k]=stronger;a['rank_'+k]=(1.+stronger)/(1.+len(z))
            out.append(a)
    summary('hd164507_comparison',y)
    summary('hd164507_field_tests',q)
    summary('hd164507_field_rank',out)
    summary('hd164507_shared',coord)
    summary('hd164507_proxies',prox)
    for k in ('local_catalog','local_hits','local_sidebands','control_counts'):
        summary('gaia_'+k,read(W+k+'.csv'))
def recovery():
    rows=stack(W+'sLight/light*.csv')
    assert len(rows)==9*244
    list0=[];rings=[]
    for ix,g in labels(rows,'model how'):
        assert len(g)==244 and len(set(a['seed']for a in g))==1
        assert all(int(t['null'])==16384 and int(t['grid'])==5184 for t in g)
        for r in [x for x in g if x['source']!='ring']:
            n=int(r['sims'])
            assert n==16384
            for k in ('lost','crossed','detected','located','loose'):
                p=int(r[k])/n;r['frac_'+k]=p
            r['delta_f']=float(r['recovered'])-float(r['measured'])
            list0.append(r)
        for ir,k in labels([v for v in g if v['source']=='ring'],'sep f'):
            assert len(k)==20==len(set(t['angle']for t in k)) and all(int(t['sims'])==512 for t in k)
            v=dict(**ix,**ir,orientations=len(k),trials=sum(floats(k,'sims')),p=k[0]['p'])
            for a in ('detected','crossed','located','lost','loose'):
                S=sum(floats(k,a));p=S/v['trials']
                v[a]=p
                v['min_'+a]=min(floats(k,a))/512.;v['max_'+a]=max(floats(k,a))/512.
            join(v,k,'expected med_error formal sigma')
            rings.append(v)
    assert len(list0)==36 and len(rings)==108
    summary('hd164507_light_injections',list0)
    summary('hd164507_light_recovery',rings)
if __name__=='__main__':
    recovery()
    if '--recovery'not in sys.argv:nearby()
