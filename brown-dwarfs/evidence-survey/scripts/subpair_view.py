"""Analytic line-profile comparison on small Gaia doubles.

Use only held-out log scores from matched measurements. The sums on
the complete test sets, the five disjoint omission groups and the two
half-by-half tests are alternative diagnostics of one sequence.
"""
from pair_views import *
def positions():
    out=[];track=[];vis=[]
    for tag,num in [('subTest',6),('subPanel',14),('subFull',31),('ab33',36)]:
        s=rows(tag,'solution');assert len(s)==num
        bound(s,'grad',1.e-5)
        t=group(rows(tag,'track'),'key model')
        d=group(rows(tag,'visit'),'key model')
        for r in s:
            key=(r['key'],r['model'])
            z=t[key];v=d[key]
            assert len(z)>=5
            assert len(v)==len(set(x['tid']for x in v))==int(r['n'])
            assert sum(floats(v,'n'))==int(r['nccd'])
            out.append(dict(source=tag,**r))
            if tag=='ab33':
                track.extend(z)
                if r['model']in ('field_strip_default_arc_origin','field_strip_cal_drift_arc_origin'):vis.extend(v)
    summary('analytic_pair',out);summary('analytic_tracks',track);summary('analytic_visits',vis)
def cv():
    out=[];sets=[]
    for tag,n in [('foldMain',94),('absFold',89)]:
        g=rows(tag,'cv')
        bound(g,'grad',1.e-5);bound(g,'repeat',.0001)
        refs=group(g,'fold model')
        assert len(refs)==56
        case=defaultdict(list)
        for (fold,model),z in refs.items():
            assert all(int(r['test'])==len(z)and int(r['train'])+len(z)==n for r in z)
            assert sum(floats(z,'n'))==int(z[0]['nccd']) and len(set(r['tid']for r in z))==len(z)
            prefix=model.split('_origin')[0].removeprefix('field_strip_') if hasattr(str,'removeprefix')else model.split('_origin')[0][len('field_strip_'):]
            case[fold,prefix]=z
            case['omit' if fold.startswith('hold')else 'halves',prefix].extend(z)
        pairs=[('mono','arc'),('aniso_widtime_mono','arc'),('static','arc'),('line','arc'),('arc','jerk'),
               ('cal_drift_aniso_widtime_mono','cal_drift_arc')]
        for (f,m),z in case.items():
            if f in ('omit','halves'):
                assert len(z)==n==len(set(r['tid']for r in z))
            else:
                sets.append(dict(tag=tag,fold=f,name=m,**{k:z[0][k]for k in 'model train test nccd nfree grad repeat ratio sep pmE pmN beta width bound'.split()}))
            for ref,trial in pairs:
                if m!=trial:continue
                comp={v['tid']:v for v in case[f,ref]};assert len(comp)==len(z)
                assert all(comp[r['tid']]['n']==r['n']for r in z)
                for k in 'abs_gauss abs_robust abs_diffuse abs_heavy shape_gauss shape_robust shape_diffuse shape_heavy'.split():
                    v=[float(r[k])-float(comp[r['tid']][k]) for r in z]
                    out.append(dict(tag=tag,fold=f,model=m,reference=ref,score=k,n=len(v),gain=sum(v),
                        remove_best=sum(v)-max(v),med=median(v),worst=min(v),best=max(v),wins=sum(t>0. for t in v)))
    summary('analytic_folds',sets);summary('analytic_predict',out)
if __name__=='__main__':
    positions();cv()
