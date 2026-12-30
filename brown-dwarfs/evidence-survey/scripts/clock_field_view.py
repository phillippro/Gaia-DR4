"""HIP 54597 transit timing, joint noise integral and validation.

Kept separate from activity_view.py (stellar survey of other systems).
Each log prediction is a full-data log integral minus the actual
training-only log integral with exactly matching prior measure.
"""
from rvfield_view import *
from collections import defaultdict
prefix='cold/rvfield/'
def mixqa(g):
    q=qa(g)
    q.update(range_z=spread(g,'Z'),err=max(floats(g,'err')),halves=max(floats(g,'halves')))
    assert len(g)==5==len(set(r['rep']for r in g))
    assert q['least_ess']>300 and q['err']<1.e-6 and q['rule']<1.e-6 and q['peak']<.04,q
    return q
def direct(common=True):
    src=stack(prefix+'direct/fit_*.csv')
    charts=stack(prefix+'direct/folds*.csv')
    assert len(src)==5025
    tab={(r['case'],r['rep'],r['term']):r for r in src if r['kind']=='full'}
    if common:
        add=stack(prefix+'common/fit_*.csv')
        assert len(add)==19*5*47
        for r in add:
            if r['kind']=='full':
                # Same seeds on the unchanged full problem.
                t=tab[r['case'],r['rep'],r['term']]
                assert all(abs(float(t[k])-float(r[k]))<1.e-7 for k in ('Z','mean','prob','seed'))
                assert abs(float(t['ess'])/float(r['ess'])-1.)<1.e-6
            else:src.append(r)
        charts+=stack(prefix+'common/folds*.csv')
    held={}
    for (a,b),g in sorted(group(charts,'case kind').items()):
        chart={r['src']:int(r['fold'])for r in g}
        assert len(chart)==len(g)==150
        if b not in held:held[b]=chart
        assert chart==held[b]
        if b in ('night','interval'):
            assert len({(int(float(r['time'])+.1),r['fold']) for r in g})==127
    visits=group(charts,'case kind fold')
    orig={r['model']:r for r in read('results/hip54597_rv.csv')}
    preliminary={(r['model'],r['width']):r for r in read('results/hip54597_transit_rv.csv')if r['timing']=='main'}
    score={};rows=[];curve=[]
    full=group(list(tab.values()),'case')
    for (a,b,c),g in sorted(group(src,'case kind fold').items()):
        label=(a,b,c)
        v=group(g,'term')
        n=int(g[0]['n'])
        checks={k:mixqa(z)for (k,),z in v.items()}
        row=dict(model=a,kind=b,fold=c,n=n,groups=int(g[0]['groups']))
        for (k,),z in v.items():
            row[k]=avg(z,'Z')
            if k!='null':
                row['lr_'+k]=row[k]-avg(v['null',],'Z')
        row.update(least_ess=min(q['least_ess'] for q in checks.values()),peak=max(q['peak']for q in checks.values()),
            range_z=max(q['range_z']for q in checks.values()),err=max(q['err']for q in checks.values()),rule=max(q['rule']for q in checks.values()))
        score[label]=row
        if b=='full':
            assert abs(row['null']-float(orig[a]['logZ']))<.002
            q=dict(model=a,n=n,groups=row['groups'],signed=median(floats(v['signed',],'mean')),
                   sd=median(floats(v['signed',],'std')),prob_pos=median(floats(v['signed',],'prob')))
            quant(q,v['positive',],'K')
            for term,width in [('positive','1.0'),('width0.3','0.3'),('width3.0','3.0'),('width10.0','10.0')]:
                ref=preliminary[a,width]
                delta=row['lr_'+term]-float(ref['logb'])
                q['difference_'+width]=delta
                q['original_warning_'+width]=int(ref['unstable'])
                if a in ('check','base'):assert abs(delta)<.03
            q.update(**{('logZ_'+k if k in checks else k):v for k,v in row.items()if k not in ['fold','kind']})
            assert abs(q['signed'])<4.
            q['log_sign']=q['lr_positive']-q['lr_negative']
            q['bf']=exp(q['lr_positive'])
            q['range_ratio']=spread(v['positive',],'overzero')
            rows.append(q)
    assert len(rows)==35
    summary('hip54597_direct',rows)
    for (a,b,c),r in sorted(score.items()):
        if b=='full':continue
        s=score[a,'full','-1']
        group0=visits[a,b,c]
        assert len(group0)==s['n']-r['n']
        assert s['groups']==r['groups']
        row=dict(model=a,kind=b,fold=c,n=len(group0),nights=len({int(float(v['time'])+.1)for v in group0}),least_ess=r['least_ess'],peak=r['peak'],range_z=r['range_z'])
        for k in ('positive','null','negative','signed'):row[k]=s[k]-r[k]
        row['gain']=row['positive']-row['null']
        row['sign_gain']=row['positive']-row['negative']
        curve.append(row)
    summary('hip54597_vel_folds',curve)
    o=[]
    for (a,b),g in sorted(group(curve,'model kind').items()):
        assert len(g)==5 and sum(r['n']for r in g)==150
        q=dict(model=a,kind=b,n=sum(r['n']for r in g),nights=sum(r['nights']for r in g))
        for k in ('positive','null','negative','signed','gain','sign_gain'):q[k]=sum(r[k]for r in g)
        q.update(wins=sum(r['gain']>0. for r in g),worst=min(floats(g,'gain')),best=max(floats(g,'gain')),least_ess=min(floats(g,'least_ess')))
        o.append(q)
    for _,g in group(o,'kind').items():
        assert len(g)==19
        ref=next(x for x in g if x['model']=='check')
        for k in ('positive','null'):
            top=max(floats(g,k))
            for x in g:
                x[k+'_minus_check']=x[k]-ref[k]
                x[k+'_minus_best']=x[k]-top
    summary('hip54597_vel_scores',o)
def activity():
    g=stack(prefix+'tracers/p_*.csv')
    assert len(g)==58 and len(group(g,'mode field range'))==58
    for r in g:
        assert abs(float(r['permutation'])-(int(r['tail'])+1)/(int(r['N'])+1))<1.e-8
    summary('hip54597_tracers',g)
    g=stack(prefix+'diskbound/*.csv')
    assert len(g)==768 and max(floats(g,'gap'))<1.e-6
    for _,v in group(g,'frame base jitter').items():
        s=sorted(v,key=lambda t:float(t['radius']))
        assert len(s)==8 and min(floats(s,'df'))==4
        assert all(float(a['p_bound'])<=float(b['p_bound'])+1.e-7 for a,b in zip(s,s[1:]))
    summary('hip54597_disks',g)
    f=stack(prefix+'clock/test_*.csv')
    d=group(stack(prefix+'clock/influence*.csv'),'case')
    h=stack(prefix+'clock/groups*.csv')
    assert len(f)==504 and len(d)==21 and len(h)==84
    out=[]
    for (k,e),v in sorted(group(f,'case epoch').items()):
        assert len(v)==8
        r={key:v[0][key]for key in list(v[0])[:list(v[0]).index('blocks')]}
        for a in v:
            r['one_'+a['blocks']]=a['one']
            r['two_'+a['blocks']]=a['two']
        if e=='primary':
            b=d[k,];assert len(b)==int(r['n'])
            r.update(drop_min=min(floats(b,'without')),drop_max=max(floats(b,'without')),
                     max_change=max(map(abs,floats(b,'change'))))
        out.append(r)
    summary('hip54597_clock',out)
    summary('hip54597_clock_split',h)
def sweep():
    g=stack(prefix+'sweep/blind*.csv')+stack(prefix+'other/blind*.csv')
    out=[]
    for v in g:
        if 'band'not in v:v.update(band=v['range'],p=v['period'],ngrid=v['steps'],span=v['tspan'])
    for (k,a,b),sub in sorted(group(g,'key model band').items()):
        assert len(set(v['seed']for v in sub))==len(sub)==(12 if k=='w14'else 8)
        r=dict(key=k,model=a,band=b,runs=len(sub),N=sum(floats(sub,'sim')))
        for name in ['p','power','K','n','span','dense','ngrid','std']:
            assert spread(sub,name)<1.e-5
            r[name if name!='p'else 'period']=median(floats(sub,name))
        for t in ('_site',''):
            if 'tail'+t in sub[0]:
                r['tail'+t]=sum(floats(sub,'tail'+t))
                r['p'+t]=(1.+r['tail'+t])/(r['N']+1.)
        out.append(r)
    summary('stellar_velocity_scan',out)
if __name__=='__main__':
    direct('--part' not in sys.argv);activity();sweep()

