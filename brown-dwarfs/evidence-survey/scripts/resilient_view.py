"""Check the design search and summarize held-out CD−35 2722 simulations.

Uses only standard library and compact trial records. No extra fit to the
data, no ranking by test power. Index = fixed design and exogenous loss.
"""
from pathlib import Path
import csv,math,collections,statistics as st,itertools
D=Path(__file__).resolve().parents[1]
R=D/'spectral'/'profiles'/'risk'
def read(f):
    with open(f,newline='') as fp:return list(csv.DictReader(fp))
def load(name):return read(R/(name+'.csv'))
def save(tag,rows):
    file=D/'results'/('cd_risk_'+tag+'.csv')
    with file.open('w',newline='') as fp:
        w=csv.DictWriter(fp,list(rows[0]));w.writeheader();w.writerows(rows)
    print(file.name,len(rows),flush=True)
def by(rows,key):
    a=collections.defaultdict(list)
    for z in rows:a[z[key]].append(z)
    return a
def avg(z,k):return st.mean(x[k] for x in z)
def calendar():
    ranks=load('ranks')
    x=load('programs')
    assert len(x)==4 and len(ranks)==3432
    for n in (6,7):
        rows=[r for r in ranks if int(r['n'])==n]
        assert len(rows)==1716
        assert {tuple(map(int,r['visits'].split())) for r in rows}==set(itertools.combinations(range(2,15),n))
        for r in rows:
            assert float(r['full'])==min(float(r[k]) for k in ('response','steady'))
            assert float(r['worst'])<=float(r['mean'])<float(r['full'])
            assert r['lost'] in r['visits'].split()
        for field in ['worst','full']:
            assert all(int(r[field+'_rank'])==i for i,r in enumerate(sorted(rows,key=lambda z:(-float(z[field]),-float(z['full' if field=='worst' else 'worst']),z['visits'])),1))
    for z in x:
        assert {k:v for k,v in z.items() if k!='program'} in ranks
        if z['program']!='balanced':assert int(z[z['program'][:-1]+'_rank'])==1
    q={r['i']:r for r in read(D/'results'/'cd_design_dates.csv')}
    out=[]
    for r in x:
        for i in r['visits'].split():
            d=q[i]
            assert float(d['worst_alt'])>=40 and float(d['worst_sun'])<=-18
            assert float(d['moon_sep_min'])>35
            out.append(dict(program=r['program'],visits=r['visits'],**{k:d[k] for k in
                 'i date utc bjd berv airmass worst_alt worst_sun moon_sep_min'.split()}))
    save('visits',out)
    return x
def validate():
    checks=by(load('checks'),'index');sets={}
    assert set(checks)==set(map(str,range(404)))
    for i,r in checks.items():
        assert sorted(x['case'] for x in r)==['coupled','response','shift','steady','target']
        assert max(float(x['max_error']) for x in r)<1e-7
        sets[i]={k:v for k,v in r[0].items() if k not in ['case','max_error']}
        assert all(all(x[k]==v for k,v in sets[i].items())for x in r)
        assert sets[i]['lost'] not in sets[i]['visits'].split()
    return sets
def process(z,rows):
    modes=[0,200,500,1000,2700,-100,-400] if int(z['contam']) else [0]
    assert len(rows)==len(modes)*30
    cond=[];limits=[]
    for c,g in by(rows,'cal').items():
        assert c in ('3','4')
        limits.append(dict(index=z['index'],**{k:g[0][k] for k in 'cal test threshold endpoint limit shape bad astar'.split()}))
        assert all(all(r[k]==v for k,v in limits[-1].items()) for r in g)
        assert int(c)+int(g[0]['test'])==7 and float(g[0]['threshold'])>=float(g[0]['endpoint'])
        assert int(g[0]['bad']) in modes and int(g[0]['bad'])>=0
        expected=set(itertools.product(['response','steady','target','coupled','shift'],['empirical','flat','coherent'],modes))
        for r in g:
            e=int(r['err']);k=r['truth'];w=r['world']
            expected.remove((k,w,e))
            n,na,p,pa,raw,rawa=[int(r[j]) for j in ['n','nA','passed','A','raw','rawA']]
            assert n==49152 and na>3500 and n-na>3500
            assert 0<=pa<=rawa<=na and 0<=p-pa<=raw-rawa<=n-na
            cond.append(dict(truth=k,world=w,error=e,cal=c,rate=p/n,noA=(p-pa)/(n-na),withA=pa/na,
                            raw=raw/n,raw_noA=(raw-rawa)/(n-na),raw_withA=rawa/na,se=float(r['se'])))
        assert not expected
    assert len(limits)==2
    def fp(g,plain=False):
        return max((t[('raw_' if plain else '')+k],' '.join(str(t[v]) for v in ['truth','world','error','cal'])+' '+k)
             for t in g if t['truth'] in ['steady','response'] for k in ('noA','withA'))
    def pick(label,e=0,world='empirical'):
        data=[t for t in cond if (label==t['truth'] and t['world']==world and t['error']==e)]
        assert len(data)==2
        return data
    def worst(g):
        return min((t[k],' '.join(str(t[v]) for v in ['world','error','cal'])+' '+k) for t in g if t['truth']=='target' for k in ['noA','withA'])
    v=[x for x in cond if x['error']>=0]
    base=pick('target')
    value,which=fp(v)
    w,wu=worst(v)
    d=dict(z,peak_false=value,limiting=which,peak_endpoint=fp(v,True)[0],
         target=avg(base,'rate'),lo=min(a['rate'] for a in base),hi=max(a['rate'] for a in base),
         target_noA=avg(base,'noA'),target_A=avg(base,'withA'),worst=w,minimum=wu,
         endpoint=avg(base,'raw'),se=max(a['se'] for a in base),
         coupled=avg(pick('coupled'),'rate'),shift=avg(pick('shift'),'rate'),
         coherent=avg(pick('target',0,'coherent'),'rate'),flat=avg(pick('target',0,'flat'),'rate'))
    s=[]
    for e in modes:
        a=[x for x in cond if x['error']==e];key=pick('target',e)
        s.append(dict(index=z['index'],error=e,guarded_fp=fp(a)[0],endpoint_fp=fp(a,True)[0],
            recovery=avg(key,'rate'),endpoint=avg(key,'raw'),noA=avg(key,'noA'),withA=avg(key,'withA'),
            worst=worst(a)[0],limiting=fp(a)[1],min_case=worst(a)[1]))
    for e in (200,500,1000,2700,-100,-400):
        g=next((r for r in s if r['error']==e),{})
        d['p_'+str(e)]=g.get('recovery','');d['fp_'+str(e)]=g.get('guarded_fp','')
    return d,s,limits
def main():
    programs=calendar()
    checks=validate()
    path=sorted(R.glob('trials_*.csv'))
    assert len(path)==51
    summaries={};scenario=[];thresholds=[]
    for j,p in enumerate(path):
        for i,r in by(read(p),'index').items():
            assert i not in summaries and int(i)%51==j
            summaries[i],s,u=process(checks[i],r)
            scenario.extend(s);thresholds.extend(u)
    assert set(summaries)==set(checks)
    out=sorted(summaries.values(),key=lambda z:int(z['index']))
    groups=collections.defaultdict(list)
    for x in out:
        key=tuple(x[k] for k in 'program model data fit star sigv'.split())
        groups[key].append(x)
    compare=[]
    for (label,*rest),g in groups.items():
        full,=[r for r in g if r['lost']=='-1'];missing=[r for r in g if r['lost']!='-1']
        assert sorted(int(r['lost']) for r in missing)==list(map(int,full['visits'].split()))
        assert len(missing)==int(next(v['n'] for v in programs if v['program']==label))
        assert all(r['visits'].split()==[i for i in full['visits'].split() if i!=r['lost']] for r in missing)
        x={k:full[k] for k in 'index program model data fit star sigv visits n'.split()}
        for k in ['target','target_noA','target_A','coupled','shift','coherent','flat','worst','endpoint','p_500','p_2700']:
            if full[k]=='':
                x[k]=x[k+'_min']=x[k+'_avg']=x[k+'_max']=''
            else:
                y=[r[k] for r in missing]
                x.update({k:full[k],k+'_min':min(y),k+'_avg':st.mean(y),k+'_max':max(y)})
        for k in ['peak_false','peak_endpoint','fp_-100','fp_-400']:
            x[k]=full[k];x[k+'_max']=max(r[k] for r in g)
        x['worst_date']=min(missing,key=lambda r:r['target'])['lost']
        compare.append(x)
    assert len(compare)==54
    save('summary',compare);save('tested',out)
    save('scenarios',sorted(scenario,key=lambda z:int(z['index'])))
    save('thresholds',sorted(thresholds,key=lambda z:int(z['index'])))
if __name__=='__main__':main()
