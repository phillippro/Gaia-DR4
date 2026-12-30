"""Aggregate fresh-epoch blind searches on proposed LP 312-49 dates.

Trials draw hypothetical orbits and noise, never new observations.
Repeated visits of a single resampled orbit are not independent objects.
"""
from robust_summary import *
from statistics import mean,pstdev
from datetime import datetime,timedelta
root='cold/keck_joint/design/'
metrics='any selectA selectB location wrong recovered exact daily otherAlias'.split()
def validate(r):
    n=int(r['n'])
    assert all(0<=int(r[k])<=n for k in metrics)
    assert int(r['any'])==int(r['selectA'])+int(r['selectB'])
    assert int(r['exact'])<=int(r['recovered'])<=int(r['location'])
    assert int(r['location'])==sum(int(r[k])for k in ('recovered','daily','otherAlias'))
    if r['signal']not in ('validation','single5','setup5','OU','long'):
        assert int(r['location'])+int(r['wrong'])==int(r['any'])
def sets():
    pat=stack(root+'patterns_*.csv');assert len(pat)==32
    meta={r['plan']:r for r in pat}
    slots=stack(root+'slots_*.csv')
    for (plan,),g in group(slots,'plan').items():
        r=meta[plan]
        assert len(g)==int(r['n'])and len(set(t['date']for t in g))==int(r['nights'])
        a=set(t['i']for t in g);assert len(a)==len(g)
        for t in g:
            f=lambda k:datetime.strptime(t[k],'%Y-%m-%dT%H:%MZ')
            assert f('end_utc')-f('start_utc')==timedelta(hours=2)
            assert f('mid_utc')-f('start_utc')==timedelta(hours=1)
            assert min(floats(g,'min_alt'))>=40 and max(floats(g,'max_sun'))<=-18 and min(floats(g,'min_moon'))>=25
        if r['style']=='spread':assert set(t['date']for t in g)==set(t['date']for t in slots if t['plan']=='transit'+r['n'])
    summary('keck_windows',sorted(pat,key=lambda x:(int(x['n']),x['style'])))
    summary('keck_blocks',slots)
    labels=[]
    for r in slots:
        if r['plan']not in ('spread12','spread16','spread20','spread24'):continue
        f=lambda k:datetime.strptime(r[k],'%Y-%m-%dT%H:%MZ')
        local=lambda t:(f(t)-timedelta(hours=10)).strftime('%Y-%m-%d %H:%M')
        s=dict(option=r['plan'],sequence=r['seq'],evening=r['local_evening'],start_HST=local('start_utc'),end_HST=local('end_utc'),
               start_UTC=r['start_utc'],mid_UTC=r['mid_utc'],end_UTC=r['end_utc'],bjd_tdb=r['bjd'])
        s.update({k:round(float(r[k]),2)for k in 'min_alt max_sun min_moon berv'.split()})
        labels.append(s)
    summary('keck_options',labels)
    return meta
def ensemble(meta):
    fs=list(sorted(D.glob(root+'trials/rv*csv')))
    assert len(fs)==284,len(fs)
    d=[];seeds=set()
    for f in fs:
        g=read(f)
        a=g[0];assert a['seed']not in seeds
        seeds.add(a['seed'])
        assert int(a['slots'])==int(meta[a['plan']]['n'])
        assert all(t['seed']==a['seed']for t in g)
        for r in g:validate(r)
        d+=g
    out=[]
    fields='plan style slots nights noise method signal subset'
    for t,q in sorted(group(d,fields).items()):
        row=dict(zip(fields.split(),t))
        assert len(q)==(4 if row['noise']=='main'else 3)
        n=sum(int(x['n'])for x in q)
        a=meta[row['plan']]
        row.update(runs=len(q),trials=n,per_grid=q[0]['nfreq'],hours=2*int(row['slots']),daily_window=a['daily'],span=q[0]['span'],
                   threshold=median(floats(q,'threshold')),calibrations=sum(int(x['cal'])for x in q))
        for name in metrics:
            y=sum(int(x[name])for x in q)
            row['n_'+name]=y;row[name]=y/n
        row['exact_sd']=pstdev(float(r['exact'])/int(r['n'])for r in q)
        row['any_sd']=pstdev(float(r['any'])/int(r['n'])for r in q)
        out.append(row)
    summary('keck_cadence_cells',[r for r in out if r['subset']!='all'])
    full=[r for r in out if r['subset']=='all']
    summary('keck_cadence',full)
    # Do not interpret calibrated false alarms under known white noise
    # as a guarantee when the covariance changes or the setup slips.
    columns={}
    for (plan,noise,method),v in group(full,'plan noise method').items():
        q={r['signal']:r for r in v};z=q['validation']
        assert .007<z['any']<.013
        p={k:z[k]for k in 'plan style slots nights hours noise method threshold daily_window span'.split()}
        for label,u in q.items():
            if label in ('validation','long','single5','setup5','OU'):
                p['false_'+label]=u['any'];p['falseB_'+label]=u['selectB']
            else:p['exact_'+label]=u['exact'];p['located_'+label]=u['location']
        for label in ('post','mix','pre','star'):
            for k in ('wrong','daily','otherAlias','exact_sd'):p[k+'_'+label]=q[label][k]
        columns[plan,noise,method]=p
    for (plan,noise,method),row in columns.items():
        if row['style']=='spread':
            for k in ('pair','regular','transit'):
                rival=columns.get((k+row['slots'],noise,method))
                if rival:
                    for label in ('post','mix','pre'):row['gain_'+k+'_'+label]=row['exact_'+label]-rival['exact_'+label]
    overall=sorted(columns.values(),key=lambda x:(x['noise'],x['method'],int(x['slots']),x['style']))
    summary('keck_programs',overall)
    print('validation',min(r['false_validation']for r in overall),max(r['false_validation']for r in overall))
def physical():
    z=stack(root+'physical/dynamics_Nbody_*.csv')
    assert len(z)==8192 and set(q['status']for q in z)=={'ok'}
    out=[]
    for (law,),g in group(z,'law').items():
        assert len(set(q['i']for q in g))==4096
        a=dict(law=law,rows=len(g),n_date=g[0]['n'],energy=max(floats(g,'energy')),unique=len(group(g,'parent row')))
        for k in 'rms amp ret drift'.split():
            s=sorted(floats(g,k))
            for t,q in (('50',.50),('95',.95),('99',.99),('max',1.)):a[k+t]=s[int((len(s)-1)*q)]
        out.append(a)
    summary('keck_epoch_dynamics',out)
    g=stack(root+'physical/compare_Nbody_*.csv')
    assert len(g)==48*4*6
    fields='plan n nights law noise method truth'
    cells=[]
    for z,q in sorted(group(g,fields).items()):
        r=dict(zip(fields.split(),z))
        assert len(q)==4
        n=sum(int(x['N'])for x in q)
        r.update(orbits=int(q[0]['N']),repeats=len(q),calibration=q[0]['threshold'])
        for k in metrics+['lost','gained']:r[k]=sum(int(t[k])for t in q)/n
        r['delta']=r['gained']-r['lost']
        cells.append(r)
    for key,q in group(cells,'plan law noise method').items():
        ref=next(r for r in q if r['truth']=='kepler')
        for r in q:assert abs(r['exact']-ref['exact']-r['delta'])<1.e-8
    summary('keck_epoch_search',cells)
    print('largest absolute change in success rate',max(map(abs,floats(cells,'delta'))))
if __name__=='__main__':
    ensemble(sets())
    if '--part'not in sys.argv:physical()
