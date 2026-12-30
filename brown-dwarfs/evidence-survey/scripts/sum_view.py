"""Reduce simultaneous absolute-position tests; never infer a host from
a comparison that tests only a change in measurement dispersion.
"""
from pathlib import Path
import csv,collections,statistics as st,itertools,math
D=Path(__file__).resolve().parents[1]
P=D/'spectral'/'profiles'/'sum'
def read(f):
    with f.open(newline='') as g:return list(csv.DictReader(g))
def pile(mask):
    return [r for f in sorted(P.glob(mask+'.csv')) for r in read(f)]
def groups(rows,k):
    d=collections.defaultdict(list)
    for x in rows:d[tuple(x[j] for j in k.split())].append(x)
    return d
def put(name,z):
    with (D/'results'/('cd_sum_'+name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,list(z[0]));w.writeheader();w.writerows(z)
    print(name,len(z),flush=True)
def reduce(rows,by,cols,span=''):
    out=[]
    for key,z in groups(rows,by).items():
        rec=dict(zip(by.split(),key))
        assert len(z)==2 and {r['rep']for r in z}=={'3','4'},key
        for c in cols.split():
            v=[float(x[c])for x in z]
            rec[c]=st.mean(v)
            if c in span.split():
                rec[c+'_lo']=min(v);rec[c+'_hi']=max(v)
        out.append(rec)
    return out
def calendar():
    ranks=pile('choice_ranks');sel=pile('choice_fixed')
    z=groups(pile('choice_train_*'),'visits')
    assert len(sel)==6 and len(ranks)==3432 and len(z)==4719
    def prob(v):
        a=z[(' '.join(v),)]
        assert sorted(x['rep']for x in a)==['0','1','2']
        return st.mean(float(r['mean'])for r in a)
    for r in ranks:
        v=r['visits'].split()
        assert len(v)==int(r['n']) and min(map(int,v))>=2
        q=[(prob([j for j in v if j!=i]),int(i)) for i in v]
        assert abs(min(q)[0]-float(r['low']))<1.e-12 and min(q)[1]==int(r['lost'])
        assert abs(prob(v)-float(r['full']))<1.e-12
    out=[]
    dates=read(D/'results'/'cd_design_dates.csv')
    for r in sel:
        assert {k:v for k,v in r.items()if k!='program'} in ranks
        pr=r['program']
        if pr.startswith('protected'):assert int(r['low_rank'])==1
        if pr.startswith('complete'):assert int(r['full_rank'])==1
        for i in r['visits'].split():
            q=dates[int(i)]
            assert i==q['i']
            out.append(dict(program=pr,n=r['n'],training_worst=int(r['lost']==i),
                       **{k:q[k]for k in 'i date utc bjd worst_alt worst_sun moon_sep_min airmass'.split()}))
    assert len({r['visits'] for r in sel})==5
    assert next(r['visits'] for r in sel if r['program']=='protected7')==next(r['visits'] for r in sel if r['program']=='spectral7')
    put('visits',out)
def main():
    calendar()
    key='case program lost lag fit df'
    info=pile('run_*_info');assert len(info)==240
    for r in info:
        assert float(r['replay'])<2e-5 and float(r['identity'])<1e-6
        assert float(r['interp'])<1.e-7
        assert int(r['n'])==24576
        if r['lag']=='0.0':
            assert float(r['stellar99'])<1e-6
            if r['fit']=='quadratic':assert float(r['wide99'])<1.
    put('errors',info)
    nums=' '.join(n+q for n in ('wide','stellar','satellite','copy','mass') for q in ('50','90','99'))
    put('leakage',reduce(info,key,'n nA nmass '+nums,'stellar90 satellite50'))
    rates=reduce(pile('run_*_rates'),key+' truth sA sR','combined mean A noA p90 oracle classify','mean A noA')
    assert len(rates)==1440
    put('lag',rates)
    put('precision',reduce(pile('run_*_precision'),key+' desired','total equal','total equal'))
    draw=reduce(pile('guard_*_analytic'),'program v lost case truth degrees error',
                'average A noA calibrated','average calibrated A noA')
    check=reduce(pile('guard_*_noise'),'program v case truth k subsets degrees error bad extra','p c A noA','p c')
    assert len(draw)==1998 and len(check)==540
    put('conditional',draw)
    put('unknown',check)
    results=[]
    keys='program v case truth error'
    for group,q in groups(draw,keys).items():
        rec=dict(zip(keys.split(),group))
        full,=[r for r in q if r['lost']=='-1']
        subset=[r for r in q if r['lost']!='-1']
        assert sorted(r['lost'] for r in subset)==sorted(full['v'].split())
        for field in ('average','A','noA','calibrated'):
            rec[field]=full[field]
            for eh in ('_lo','_hi'):rec[field+eh]=full[field+eh]
            rec[field+'_min']=min(r[field] for r in subset)
            rec[field+'_avg']=st.mean(r[field] for r in subset)
            rec[field+'_max']=max(r[field] for r in subset)
        rec['worst_date']=min(subset,key=lambda r:r['average'])['lost']
        rec['joint_dof']=full['degrees']
        results.append(rec)
    assert len(results)==270
    for r in check:
        if int(r['k'])==int(r['bad'])==0:
            u,=[x for x in results if all(x[k]==r[k] for k in keys.split())]
            assert abs(r['p']-u['average'])<.015 and abs(r['c']-u['calibrated'])<.015
    put('summary',results)
if __name__=='__main__':main()
