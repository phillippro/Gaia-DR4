"""Small standard-library summary tables for reading, plotting and comparison."""
from collections import defaultdict
from pathlib import Path
import argparse
import csv
import json
import math
from statistics import median

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
DATA = HERE/'results'
BENCH = .179275
TARGET = 214.48
MAIN = ('target95','blind95','recovery95')
LAWS = ('grouped','mixture')
BINS = (10,20,40,80,120,160,200,250,300,350,400)


def read(path):
    with path.open(encoding='utf-8') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def write(path,rows):
    with path.open('w',encoding='utf-8',newline='') as f:
        wr = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        wr.writeheader()
        for r in rows:
            wr.writerow({k:format(x,'.10g') if isinstance(x,float) else x for k,x in r.items()})


def key(r):
    return r['variant'],float(r['ecc']),int(r['id']),r['host'],r['law']


def primary(row):
    return row['variant']=='joint' and float(row['ecc'])==0.


def extent(values,fn=max):
    z = list(values)
    return fn(map(float,z)) if z and '' not in z else ''


def grid(data,limits,bench):
    rows = []
    for x in limits.values():
        if not primary(x) or x['law']!=LAWS[0]:
            continue
        v,e,idx,h,_ = key(x)
        a = [limits[v,e,idx,h,law] for law in LAWS]
        b = [bench[v,e,idx,h,law] for law in LAWS]
        r = {k:x[k] for k in ('id','period_d','host','axis_au','per_mj_mas','n')}
        r['landmark'] = int(float(x['period_d']) in data['landmarks_d'])
        for field in MAIN:
            for side,fn in [('min',min),('max',max)]:
                r[field+'_'+side] = extent([y[field] for y in a],fn)
        for field in ('target_guard','blind_guard'):
            r[field] = extent([y[field] for y in a])
        val = extent([r['target_guard'],r['blind_guard']])
        r['guard_mj'] = val
        # The benchmark was tested on all grids. Check it AND all larger grid masses.
        r['benchmark_guard_pass'] = int(val!='' and val<=BENCH+1.e-12)
        r['benchmark_max_upper'] = max(float(y[z+'_upper']) for y in b for z in ('target','blind'))
        rec = [int(y['recovered'])/int(y['n']) for y in b]
        r.update(benchmark_recovered_min=min(rec),benchmark_recovered_max=max(rec))
        rows.append(r)
    return sorted(rows,key=lambda r:(int(r['id']),r['host']))


def attach_envelope(rows,root):
    checked = {(int(q['id']),q['host']):q for q in read(root/'envelope.tsv')}
    if len(checked)!=len(rows):
        raise ValueError('Incomplete full-model checks')
    for r in rows:
        a = checked[int(r['id']),r['host']]
        if not math.isclose(float(a['base_mj']),r['blind95_max'],rel_tol=1.e-8):
            raise ValueError('Full-model test used a different primary mass')
        r['robust_blind_mj'] = float(a['robust_blind_mj']) if a['robust_blind_mj'] else ''
        r['robust_benchmark'] = a['benchmark_status']


def bands(rows):
    out = []
    for h in 'AB':
        for left,right in zip(BINS,BINS[1:]):
            z = [r for r in rows if r['host']==h and left<=float(r['period_d'])
                 and (float(r['period_d'])<right or float(r['period_d'])==right==BINS[-1])]
            if not z:
                continue
            k = dict(host=h,from_d=left,to_d=right,n_periods=len(z),
                     benchmark_guard_pass=sum(r['benchmark_guard_pass'] for r in z))
            for test in MAIN+('guard',):
                field = test+'_max' if test!='guard' else 'guard_mj'
                vals = [r[field] for r in z]
                worst = extent(vals)
                k[test+'_best'] = extent(vals,min)
                k[test+'_worst'] = worst
                k[test+'_worst_d'] = next((r['period_d'] for r in z if r[field]==worst),'')
            tight = 'robust_blind_mj'
            worst = extent(r[tight] for r in z)
            k['robust_blind_best'] = extent([r[tight] for r in z],min)
            k['robust_blind_worst'] = worst
            k['robust_blind_worst_d'] = next((r['period_d'] for r in z if r[tight]==worst),'')
            k['robust_benchmark_pass'] = sum(r['robust_benchmark']=='pass' for r in z)
            out.append(k)
    return out


def sensitivity(rows,limits):
    by_id = defaultdict(list)
    for row in limits.values():
        by_id[row['id'],row['host']].append(row)
    out = []
    for r in rows:
        if not r['landmark']:
            continue
        a = by_id[r['id'],r['host']]
        for e in (0.,.5):
            models = [x for x in a if float(x['ecc'])==e]
            if not models:
                continue
            k = dict(id=r['id'],period_d=r['period_d'],host=r['host'],ecc=e,
                     models=len(models)//len(LAWS))
            for test in MAIN:
                vals = [x[test] for x in models]
                k[test+'_min'] = extent(vals,min)
                v = extent(vals)
                k[test+'_max'] = v
                worst = next((x for x in models if x[test]!='' and float(x[test])==v),None)
                k[test+'_model'] = worst['variant'] if worst else ''
                k[test+'_law'] = worst['law'] if worst else ''
            k['max_guard_mj'] = extent([x[t+'_guard'] for x in models for t in ('target','blind')])
            k['benchmark_all_pass'] = int(k['max_guard_mj']!='' and k['max_guard_mj']<=BENCH+1.e-12)
            out.append(k)
    return out


def compare(limits):
    previous = {(x['law'],x['host'],x['test']):x for x in read(PARENT/'results/limits.tsv')
                if x['variant']=='joint'}
    f814 = {(float(x['period_d']),x['law'],x['host']):x
            for x in read(PARENT.parent/'refit/results/limits.tsv') if x['variant']=='primary'}
    out,earlier = [],[]
    for x in limits.values():
        if not primary(x):
            continue
        p,law,h = float(x['period_d']),x['law'],x['host']
        if p==TARGET:
            for name,old in zip(MAIN,('target','blind','recovered')):
                z = previous[law,h,old]
                overlap = max(float(z['low_mj']),float(x[name+'_lo']))<=min(
                        float(z['high_mj']),float(x[name+'_hi']))
                out.append(dict(law=law,host=h,metric=name,previous_mj=z['limit_mj'],
                                previous_lo=z['low_mj'],previous_hi=z['high_mj'],
                                current_mj=x[name],current_lo=x[name+'_lo'],current_hi=x[name+'_hi'],
                                intervals_overlap=int(overlap)))
        f = f814.get((p,'cluster' if law=='grouped' else law,h))
        if f:
            row = dict(period_d=p,host=h,law=law)
            for new,old in [('blind95','pc95'),('recovery95','blind95')]:
                row[new+'_f814w'] = f[old]
                row[new+'_joint'] = x[new]
                row[new+'_ratio'] = float(x[new])/float(f[old]) if f[old] and x[new] else ''
            earlier.append(row)
    return out,earlier


def validation_summary(root):
    """Equal weight per tested period within each host, law, statistic and location."""
    cohorts = defaultdict(list)
    metrics = {'validation':('target_pass','blind_pass','recovery_pass',
                             'target_guard_weak','blind_guard_weak'),
               'midpoints':('blind_pass','recovery_pass','blind_guard_weak'),
               'benchmark':('target_false_exclusions','blind_false_exclusions')}
    for name,fields in metrics.items():
        for a in read(root/(name+'.tsv')):
            if not primary(a):
                continue
            p = float(a['mid_d' if name=='midpoints' else 'period_d'])
            for field in fields:
                if a[field]=='':
                    continue
                rate = int(a[field])/int(a['n'])
                if field.endswith('_weak') or field.endswith('_exclusions'):
                    rate = 1-rate
                test = field.replace('_false_exclusions','_coverage').replace('_weak','_pass')
                cohorts[name,a['host'],a['law'],test].append((rate,p))
    reports = []
    for (name,host,law,test),z in sorted(cohorts.items()):
        z.sort()
        rates = [r for r,_ in z]
        reports.append(dict(source=name,host=host,law=law,metric=test,periods=len(z),
                            mean=sum(rates)/len(z),minimum=z[0][0],minimum_d=z[0][1],
                            p025=rates[round((len(z)-1)*.025)],median=median(rates),
                            p975=rates[round((len(z)-1)*.975)],maximum=z[-1][0]))
    return reports


def diagnostics(data,rows):
    for h in 'AB':
        a = [x for x in rows if x['host']==h]
        print(h,'guarded benchmark',sum(x['benchmark_guard_pass'] for x in a),'of',len(a))
        for field in ('target95_max','blind95_max','recovery95_max','guard_mj','robust_blind_mj'):
            values = [x for x in a if x[field]!='']
            if len(values)!=len(a):
                print(h,field,'missing',len(a)-len(values))
            if not values:
                continue
            best = min(values,key=lambda x:x[field])
            worst = max(values,key=lambda x:x[field])
            print(h,field,'min',best[field],'at',best['period_d'],'max',worst[field],'at',worst['period_d'])
        miss = [float(r['period_d']) for r in a if not r['benchmark_guard_pass']]
        print(h,'longest period failing benchmark guard',max(miss,default='none'))
        fails = [float(r['period_d']) for r in a if r['robust_benchmark']!='pass']
        print(h,'all-model benchmark',len(a)-len(fails),'of',len(a),
              'last without certification',max(fails,default='none'))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results',type=Path,default=DATA)
    args = ap.parse_args()
    root = args.results
    data = json.loads((root/'summary.json').read_text())
    limits = {key(r):r for r in read(root/'limits.tsv')}
    bench = {key(r):r for r in read(root/'benchmark.tsv')}
    rows = grid(data,limits,bench)
    if len(rows)!=2*data['period_count']:
        raise ValueError('Missing periods or hosts')
    attach_envelope(rows,root)
    a,b = compare(limits)
    if len(a)!=12 or len(b)!=64:
        raise ValueError('Missing release comparisons')
    write(root/'grid.tsv',rows)
    write(root/'bands.tsv',bands(rows))
    write(root/'sensitivity.tsv',sensitivity(rows,limits))
    write(root/'reference_214.tsv',a)
    write(root/'validation_summary.tsv',validation_summary(root))
    write(root/'comparison_f814w.tsv',b)
    diagnostics(data,rows)


if __name__=='__main__':
    main()
