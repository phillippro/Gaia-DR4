"""Verify and summarize orbit-projected tests. Keep new samples of the same
data and different reductions as explicit robustness checks, outside fold means.
"""
from absolute_tables import *
def make():
    paths=sorted(S.glob('mode_*_nulls.csv'))
    assert len(paths)==14
    checks=[];alt=[];direct=[];projection=[]
    for p in paths:
        k=p.stem.split('_')[1];a=S/f'mode_{k}_alternate.csv'
        g=read(p)
        if a.exists():alt.extend(read(a))
        v=read(S/f'mode_{k}_rates.csv')
        q=read(S/f'mode_{k}_projection.csv')
        for vec in g:
            assert float(vec['train_max'])<=float(vec['train_cap'])+1.e-7
            assert int(vec['df'])+int(vec['n_modes'])=={'two':17,'three':25}[vec['program']]-4*int(vec['season'])
            assert float(vec['interp'])<1.e-6
        assert len(v)==63*sum(r['train_cap']=='5.0'for r in g)
        checks.extend(g);projection.extend(q)
        keys='hd program season sA sR period mass'
        for tag in (0,1):
            for x,xs in group([t for t in v if int(t['rep']=='-1')==tag],keys).items():
                r=dict(zip(keys.split(),x))
                assert len(xs)==(2 if tag else (4 if k in ('984','206893','190406','182488','4747','72946') else 6))
                assert len(xs)==len({(w['rep'],w['star']) for w in xs})
                assert max(float(w['check'])for w in xs)<1.e-7
                for t in xs:
                    assert 0<=int(t['shared'])<=int(t['accepted'])<=int(t['hill'])<=int(t['n'])
                    for col in 'valid_B same_B same_A'.split():
                        if t[col]!='':assert 0<=float(t[col])<=1.0000001
                n=sum(int(t['n'])for t in xs)
                accepted=sum(int(t['accepted'])for t in xs)
                matched=sum(int(t['shared'])for t in xs)
                r.update(alternate=tag,df_min=min(int(t['df'])for t in xs),df_max=max(int(t['df'])for t in xs),
                        n=n,min_valid=min(int(t['accepted']) for t in xs),min_pair=min(int(t['shared'])for t in xs),
                        eligible=accepted/n,matched=matched/n,hill=average(xs,'hill')*len(xs)/n,
                        alpha=average(xs,'alpha'),copy_mass=average(xs,'twin'),
                        unrestricted=aggregate(xs,'all_B'),power=aggregate(xs,'valid_B','accepted'),
                        noA=aggregate(xs,'valid_B','accepted','0'),planet=aggregate(xs,'valid_B','accepted','1'),
                        twinA=aggregate(xs,'same_A','shared'),twinB=aggregate(xs,'same_B','shared'))
                for field,label in [('valid_B','power'),('same_A','twinA'),('same_B','twinB')]:
                    x=[float(v[field]) for v in xs if v[field]!='']
                    r[label+'_min']=min(x) if x else '';r[label+'_max']=max(x) if x else ''
                direct.append(r)
    assert len(alt)==14 and len(checks)==2328 and len(direct)==21168,(len(alt),len(checks),len(direct))
    save(S/'modes_cases.csv',direct);save(S/'modes_check.csv',checks);save(S/'modes_alt.csv',alt)
    save(S/'modes_project.csv',projection)
def present():
    checks=read(S/'modes_check.csv')
    tab=read(S/'modes_cases.csv')
    alt=read(S/'modes_alt.csv')
    orig={r['id']:r['name']for r in read(D/'results'/'all_targets.csv')}
    def put(name,rows):
        for r in rows:r['system']=orig[r['hd']]
        save(D/'results'/('sum14_modes_'+name+'.csv'),rows)
    assert len(tab)==21168
    lookup={}
    for r in read(D/'results'/'sum14_power.csv'):
        if r['timing']!='sync' or r['plan'] not in ('two','three'):continue
        lookup[(r['hd'],r['plan'],r['season'],r['sA'],r['sR'],r['period'],r['mass'])]=r
    for r in tab:
        if r['alternate']=='1':continue
        ref=lookup[tuple(r[k]for k in 'hd program season sA sR period mass'.split())]
        for k in ('min_valid','min_pair','eligible','matched','alpha','copy_mass','n'):
            assert r[k]==ref[k],(r,k,ref[k])
    put('power',tab);put('checks',checks);put('alternate',alt)
    keys='hd program season sA sR train_cap'
    out=[];ident={}
    for k,g in group(checks,keys).items():
        main=[z for z in g if z['rep']!='-1'];ex=[z for z in g if z['rep']=='-1']
        vals=lambda h,v:[float(z[v]) for z in h]
        t=dict(zip(keys.split(),k))
        t.update(modes_min=int(min(vals(main,'n_modes'))),modes_max=int(max(vals(main,'n_modes'))),
                 mean_fp=average(main,'fp'),max_fp=max(vals(main,'fp')),outside_max=max(vals(main,'outside')),
                 residual_max99=max(vals(main,'test_99')),alt_fp=max(vals(ex,'fp')) if ex else '',
                 alt_99=max(vals(ex,'test_99')) if ex else '')
        out.append(t);ident[k]=t
    put('nulls',out)
    summary=[];compact=[]
    keys='hd program season sA sR period'
    for k,g in group(tab,keys).items():
        main=sorted([t for t in g if t['alternate']=='0'],key=lambda t:float(t['mass']))
        extra=[t for t in g if t['alternate']=='1']
        assert len(main)==9 and len(extra) in (0,9)
        info=dict(zip(keys.split(),k))
        shift=ident[k[:-1]+('5.0',)]
        for label in ('modes_min','modes_max','max_fp','alt_fp'):info[label]=shift[label]
        for mass,label in [('0.4','04'),('1.0','1')]:
            r,=[u for u in main if u['mass']==mass]
            for field in ('eligible','matched','min_valid','min_pair','alpha','copy_mass','power','power_min','power_max','noA','planet','twinA','twinB'):
                info[field+label]=r[field]
            info['alternate'+label]=next((t['power'] for t in extra if t['mass']==mass),'')
        for target in (50,80,90):
            valid=[t for t in main if float(t['eligible'])>=.5 and int(t['min_valid'])>=500
                          and t['power_min'] and float(t['power_min'])>=target/100.]
            info['first'+str(target)]=valid[0]['mass'] if valid else ''
        summary.append(info)
        if k[1:5]==('three','0','30','30'):compact.append(info)
    assert len(compact)==98 and len(summary)==1764
    put('summary',summary);put('focus',compact)
if __name__=='__main__':
    if sys.argv[1]=='gather':make()
    else:present()
