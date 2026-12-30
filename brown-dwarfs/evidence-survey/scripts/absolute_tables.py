"""Process the 14-system host-cancelling forecasts and in-sample diagnostics.
One forecast is a model-based power for detecting astrometric structure.
The same planet, calendar and orbital posterior appear in multiple rows.
"""
from pathlib import Path
import sys,collections,csv,itertools,statistics as st,math
D=Path(__file__).resolve().parents[1];S=D/'tables'/'sum'
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def save(p,z):
    keys=list(z[0])
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,keys);w.writeheader()
        for r in z:
            assert set(r)==set(keys)
            w.writerow({k:('%.10g'%v if type(v)==float else v) for k,v in r.items()})
    print(p.name,len(z),flush=True)
def group(x,keys):
    g=collections.defaultdict(list)
    for r in x:g[tuple(r[k] for k in keys.split())].append(r)
    return g
def average(z,k):
    return st.mean(float(t[k]) for t in z)
def aggregate(g,k,t='n',star=None):
    rows=[(float(r[k]),int(r[t]))for r in g if r[k]!='' and star in (None,r['star'])]
    if not rows:return ''
    return sum(p*n for p,n in rows)/sum(n for p,n in rows)
def runs(k,pilot):
    def get(s):return read(S/(('initial' if pilot else 'tested')+'_'+k+'_'+s+'.csv'))
    bank=get('draws')
    checks=get('nulls')
    scores=get('rates')
    n=len(bank)
    assert n in (4,6) and len({(r['rep'],r['planet']) for r in bank})==n
    assert all(int(x['n'])==(384 if pilot else 8192) for x in bank)
    assert max(float(x['projection']) for x in checks)<1.e-6
    assert max(float(x['interpolation']) for x in checks)<1.e-6
    assert max(float(x['check']) for x in scores)<1.e-7
    tests='hd plan timing season date_count df sA sR'
    nulls=[];result=[]
    for key,g in group(checks,tests).items():
        assert len(g)==n and len({(x['rep'],x['star']) for x in g})==n
        r=dict(zip(tests.split(),key))
        r.update(nfold=n//2,joint_sigma=g[0]['joint_sigma'],base_cut=g[0]['base_cut'])
        for field in ['cut','raw_fp','centered_fp','trained_fp','unremoved','left50','left99','remaining99']:
            x=[float(t[field])for t in g]
            r[field]=st.mean(x);r[field+'_min']=min(x);r[field+'_max']=max(x)
        r['planet']=aggregate([dict(x,n=1)for x in g],'trained_fp',star='1')
        r['noA']=aggregate([dict(x,n=1)for x in g],'trained_fp',star='0')
        nulls.append(r)
    assert len(scores)==len(checks)*(2 if pilot else 63)
    for key,g in group(scores,tests+' period mass').items():
        r=dict(zip((tests+' period mass').split(),key))
        assert len(g)==n and len({(x['rep'],x['star']) for x in g})==n
        for t in g:
            assert 0<=int(t['shared'])<=int(t['accepted'])<=int(t['hill'])<=int(t['n'])
            assert bool(t['valid_B'])==bool(int(t['accepted']))
            assert bool(t['same_A'])==bool(t['same_B'])==bool(int(t['shared']))
        total=sum(int(t['n'])for t in g)
        accepted=sum(int(t['accepted'])for t in g);both=sum(int(t['shared']) for t in g)
        r.update(n=total,valid=accepted,pair=both,min_valid=min(int(t['accepted']) for t in g),min_pair=min(int(t['shared'])for t in g),eligible=accepted/total,matched=both/total,
                 hill=average(g,'hill')*n/total,alpha=average(g,'alpha'),copy_mass=average(g,'twin'),
                 unrestricted=aggregate(g,'all_B'),power=aggregate(g,'valid_B','accepted'),
                 noA=aggregate(g,'valid_B','accepted','0'),planet=aggregate(g,'valid_B','accepted','1'),
                 twinA=aggregate(g,'same_A','shared'),twinB=aggregate(g,'same_B','shared'))
        for field,label in [('valid_B','power'),('same_A','twinA'),('same_B','twinB')]:
            x=[float(v[field]) for v in g if v[field]!='']
            r[label+'_min']=min(x) if x else '';r[label+'_max']=max(x) if x else ''
        result.append(r)
    return bank,checks,nulls,result
def gather():
    ids=list(dict.fromkeys(r['hd'] for r in read(D/'inputs'/'sum_dates.csv')))
    assert len(ids)==14
    banks=[];details=[];nulls=[];results=[]
    for k in ids:
        a,b,c,z=runs(k,True)
        a,b,c,z=runs(k,False)
        banks.extend(a);details.extend(b);nulls.extend(c);results.extend(z)
    assert len(banks)==72 and len(nulls)==576 and len(results)==36288
    save(S/'all_draws.csv',banks);save(S/'all_checks.csv',details);save(S/'all_nulls.csv',nulls)
    for kind,g in group(results,'plan timing season').items():
        p,t,a=kind
        save(S/('compact_'+p+'_'+t+'_'+a+'.csv'),g)
def present():
    def put(l,z):save(D/'results'/('sum14_'+l+'.csv'),z)
    checks=read(S/'all_checks.csv');nulls=read(S/'all_nulls.csv')
    z=[r for path in sorted(S.glob('compact_*.csv'))for r in read(path)]
    assert len(z)==36288 and len(nulls)==576
    assert len(group(z,'hd plan timing season period mass sA sR'))==len(z)
    assert len(group(nulls,'hd plan timing season sA sR'))==len(nulls)
    sources={r['id']:r['name']for r in read(D/'results'/'all_targets.csv')}
    for r in z+nulls+checks:r['system']=sources[r['hd']]
    put('draws',read(S/'all_draws.csv'));put('nulls',nulls);put('checks',checks)
    put('power',z)
    keys='hd system plan timing season sA sR period'
    summary=[]
    for key,g in group(z,keys).items():
        r=dict(zip(keys.split(),key));g.sort(key=lambda x:float(x['mass']))
        assert len(g)==9
        q,=[t for t in g if t['mass']=='1.0']
        u,=[t for t in g if t['mass']=='0.4']
        r.update(fraction=q['eligible'],alpha=q['alpha'],stellar_equiv=q['copy_mass'],
                 power1=q['power'],planet1=q['planet'],noA1=q['noA'],power04=u['power'],
                 twinA04=u['twinA'],twinB04=u['twinB'],matched04=u['matched'],
                 twinA1=q['twinA'],twinB1=q['twinB'],matched1=q['matched'])
        # Require a majority of the geometric draws and a minimum of 500
        # per fold before quoting a mass threshold. Check every stellar
        # scenario and orbit integration independently using their minimum.
        for goal in (50,80,90):
            x=[t for t in g if float(t['eligible'])>=.5 and int(t['min_valid'])>=500 and t['power_min'] and float(t['power_min'])>=goal/100.]
            r['first'+str(goal)]=x[0]['mass'] if x else ''
        summary.append(r)
    put('summary',summary)
    key=[r for r in summary if r['plan']=='three' and r['timing']=='sync' and r['season']=='0'
                and r['sA']==r['sR']=='30']
    assert len(key)==98
    put('focus',key)
if __name__=='__main__':
    if sys.argv[1]=='gather':gather()
    elif sys.argv[1]=='present':present()
    else:raise ValueError(sys.argv[1])
