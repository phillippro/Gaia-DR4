"""Verify held-out counts, paired calendar comparisons and retained operators."""
from absolute_tables import *
def build(write=False,contrast=False):
    names={r['id']:r['name']for r in read(D/'results'/'all_targets.csv')}
    ids=list(dict.fromkeys(r['hd']for r in read(D/'inputs'/'sum_extended.csv')))
    assert len(ids)==14
    if contrast:ids=['206893']
    src='contrast_alias_' if contrast else 'alias_'
    out='contrast_calendar_' if contrast else 'sum14_calendar_'
    files=lambda label:[r for k in ids for r in read(S/f'{src}{k}_{label}.csv')]
    tests=files('tests')
    trials=files('trials')
    # 72 physical sets x 8 cases, plus 14 alternatives x 5 ungrouped plans.
    assert len(tests)==(42 if contrast else 646) and len(trials)==len(tests)*16
    keys='hd plan rep season star'.split()
    C={tuple(r[k] for k in keys):r for r in tests}
    assert len(C)==len(tests)
    for r in tests:
        assert int(r['n'])==8192 and int(r['n_cal'])==65536
        assert int(r['multi_k'])==46 and int(r['single_k'])==655
        assert 0<=int(r['fp14'])<=int(r['fp'])<=8192
        assert 0<=float(r['max_train'])<=5.+1.e-7 and 0<=float(r['dense_err'])<1.e-9
        assert int(r['df'])+int(r['n_modes'])==25+int(contrast)-int(r['season'])*(6 if r['plan'].endswith('4')else 4)
        assert float(r['sigma'])==30
        r['alternate']=int(r['rep']=='-1')
    origins={}
    for a in trials:
        u=tuple(a[k]for k in ('hd','rep','season','star','period','mass'))
        if a['plan']=='three':
            assert u not in origins;origins[u]=a
    for r in trials:
        a=origins[tuple(r[k]for k in ('hd','rep','season','star','period','mass'))]
        assert int(r['n'])==8192 and r['kept']==a['kept']and r['matched']==a['matched']
        t=C[tuple(r[k]for k in keys)]
        r['alternate']=int(r['rep']=='-1')
        assert 0<=int(r['matched'])<=int(r['kept'])<=8192
        for label in ('','14'):
            assert int(r['right'+label])-int(a['right'+label])==int(r['wins'+label])-int(r['losses'+label])
            assert 0<=int(r['right'+label])<=int(r['flag'+label])<=int(r['kept'])
            assert int(r['stellar'+label])<=int(t['fp'+label])
            if int(r['matched'])==8192:assert r['stellar'+label]==t['fp'+label]
        assert sum(int(r[k])for k in ['right','alias','harmonic'])<=int(r['flag'])
        assert int(r['right14'])<=int(r['right'])
    def count(rows,k):return sum(int(r[k])for r in rows)
    def ratio(rows,k,scale='kept'):
        return count(rows,k)/count(rows,scale) if count(rows,scale)else ''
    def groups(rows,kk):
        for key,g in group(rows,kk).items():
            w=dict(zip(kk.split(),key))
            assert len(g)==len(set((r['star'],r['rep']) for r in g))in ((2,) if w['alternate']==1 else (4,6))
            w['system']=names[w['hd']]
            w['n']=count(g,'n')
            yield w,g
    null=[];summary=[];focus=[]
    for r,g in groups(tests,'hd plan alternate season'):
        distinct=[a for a in g if a['star']=='0']
        for a in ('fp','fp14','beyond'):r[a]=ratio(g,a,'n')
        for a in ('validate','validate_multi'):r[a]=ratio(distinct,a,'n_cal')
        r.update(modes_min=min(int(a['n_modes'])for a in g),modes_max=max(int(a['n_modes'])for a in g),
            max_test99=max(float(a['test99'])for a in g),tail_max=max(int(a['beyond'])/8192 for a in g))
        null.append(r)
    for r,g in groups(trials,'hd plan alternate season period mass'):
        r.update(eligible=ratio(g,'kept','n'),supported=ratio(g,'matched','n'),
             min_valid=min(int(a['kept'])for a in g),min_pair=min(int(a['matched'])for a in g))
        for a in 'energy flag right flag14 right14 alias harmonic wins losses wins14 losses14'.split():r[a]=ratio(g,a)
        for a in 'stellar stellar14 twin_right twin_flag'.split():r[a]=ratio(g,a,'matched')
        for star,tag in [('0','noA'),('1','planet')]:
            r[tag]=ratio([v for v in g if v['star']==star],'right')
        r['given']=ratio(g,'right','flag')
        for tag in ('','14'):
            diff=[(int(t['wins'+tag])-int(t['losses'+tag]))/int(t['kept']) for t in g if int(t['kept'])]
            r['change'+tag]=r['wins'+tag]-r['losses'+tag] if diff else ''
            r['change_min'+tag]=min(diff) if diff else ''
            r['change_max'+tag]=max(diff) if diff else ''
        summary.append(r)
        if not r['alternate'] and r['season']=='0' and r['mass']=='0.4'and r['period']in ('band','171.4'):focus.append(r)
    assert (len(null),len(summary),len(focus))==((13,208,10) if contrast else (147,2352,140))
    if write:
        for name,t in [('nulls',null),('summary',summary),('focus',focus)]:
            save(D/'results'/(out+name+'.csv'),t)
    else:
        for name,t in [('nulls',null),('summary',summary),('focus',focus)]:
            x=read(D/'results'/(out+name+'.csv'))
            assert len(t)==len(x)
            for r,y in zip(t,x):
                for k,v in r.items():
                    assert str(v)==y[k] or abs(float(v)-float(y[k]))<1.e-8,(name,k,v,y[k])
    print('Checked',len(tests),'held-out controls and',len(trials),'paired tests')
    return summary
if __name__=='__main__':build('--write' in sys.argv,'--contrast' in sys.argv)
