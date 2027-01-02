"""Verify the published period grid from counts and previous releases, standard library only."""
import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import gzip
import hashlib
import json
import math
from pathlib import Path
from statistics import NormalDist

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
LAWS = ('grouped','mixture')
HOSTS = 'AB'
BENCH = .179275
TARGET = 214.48
LANDMARKS = [10.,15.,20.,28.31,30.,40.,45.90605839,60.,62.29,80.,100.,125.,150.,
             182.625,TARGET,250.,300.,335.,365.25,400.]
MODELS = ('joint','independent','drift','rho50','clean','combined')
LAYER = [(v,0.) for v in MODELS]+[('joint',.5),('combined',.5)]
MAIN = ('target95','blind95','recovery95')
ANGULAR = [.09,.145,.185,.215,.245,.275,.305,.335,.37,.41,.45,.50,.56,.62,.68,.74,
           .80,.86,.92,1.,1.10,1.25,1.50,1.90]
STATS = dict(target95=('target_over',.95),blind95=('blind_over',.95),
             recovery95=('recovered',.95),recovery90=('recovered',.9),
             recovery50=('recovered',.5),detection95=('blind_detect',.95),
             target_detect95=('target_detect',.95))


def check(ok,message):
    if not ok:
        raise ValueError(str(message))


def close(x,y,tol=2.e-8):
    if x=='' or y=='':
        check(x==y,(x,y))
        return
    check(math.isclose(float(x),float(y),rel_tol=tol,abs_tol=tol),(x,y))


def rows(path):
    op = gzip.open if path.suffix=='.gz' else open
    with op(path,'rt',encoding='utf-8',newline='') as stream:
        for row in csv.DictReader(stream,delimiter='\t'):
            check(None not in row and None not in row.values(),f'Ill-formed row in {path}')
            yield row


def key(r):
    return r['variant'],float(r['ecc']),int(r['id']),r['host'],r['law']


def table(root,name,by=key):
    result = {}
    for r in rows(root/(name+'.tsv')):
        k = by(r)
        check(k not in result,(name,'duplicate',k))
        result[k] = r
    return result


def sha(path):
    f = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda:stream.read(1024*128),b''):
            f.update(chunk)
    return f.hexdigest()


def checksums(root):
    values = {r['file']:r for r in rows(root/'checksums.tsv')}
    paths = {p.name:p for p in root.iterdir() if p.is_file() and p.name!='checksums.tsv'
             and not p.name.startswith('.')}
    check(set(values)==set(paths),'Unexpected or missing release files')
    for name,p in paths.items():
        check(values[name]['sha256']==sha(p) and int(values[name]['bytes'])==p.stat().st_size,name)


@lru_cache(None)
def left_tail(k,n,p):
    """P(X<=k). Sum down from the reported boundary in log-scaled units."""
    if k<0:
        return 0.
    if k==n:
        return 1.
    check(0<p<1 and k<n,p)
    lp = (math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)
          +k*math.log(p)+(n-k)*math.log1p(-p))
    term = total = 1.
    for i in range(k,0,-1):
        term *= i/(n-i+1)*((1-p)/p)
        total += term
        if term<total*1.e-15:
            break
    return math.exp(lp)*total


def crossing(mass,hits,n,level):
    below = [i for i,k in enumerate(hits) if k/n<level]
    if not below:
        return '','below'
    i = max(below)
    if i==len(mass)-1:
        return '','above'
    return mass[i]+(mass[i+1]-mass[i])*((level*n-hits[i])/(hits[i+1]-hits[i])),'ok'


def grid():
    freqs = [1/400+i*(.1-1/400)/959 for i in range(960)]
    return sorted(set([round(1/f,9) for f in freqs]+LANDMARKS+list(range(10,401,10))+[214.]))


def sources(doc):
    for base,names in [(HERE,'source_sha256'),(PARENT,'parent_sha256')]:
        for name,digest in doc[names].items():
            check(sha(base/name)==digest,'Analysis source mismatch for '+name)
    old = json.loads((PARENT/'results/summary.json').read_text())
    check(tuple(doc['landmarks_d'])==tuple(LANDMARKS),'Landmarks')
    check(doc['angles_mas']==ANGULAR,'Amplitude grid')
    check(doc['period_count']==1008 and doc['blind_frequencies']==960,'Grid size')
    check(doc['min_power']==NormalDist().cdf(-1.),'Minimum power')
    check(doc['floor_tests']==2228 and doc['mass_test_bound']==229600,'Family sizes')
    close(doc['mass_alpha'],.025/229600,1.e-16)
    close(doc['floor_alpha'],.025/2228,1.e-16)
    check(doc['profiles_per_injection']==19 and doc['starts_per_fit']==2,'Fit counts')
    for v in MODELS:
        a = doc['fit'][v]
        b = old['fits'][v]
        check(a['input_sha']==b['input_sha'],v+' input files')
        for field in ('span_days','peak_gain','peak_days'):
            close(a[field],b[field])
        check(a['peak_host']==b['peak_host'],v)
        close(a['parallax_mas'],b['null']['parameters']['plx'])
        for i in range(2):
            close(a['mass_mj'][i],b['null']['mass_mj'][i])
            close(a['scores_at_214'][i],b['fixed'][i])


def nulls(root,doc,periods):
    calibration = table(root,'calibration',lambda r:(r['variant'],int(r['id']),r['law']))
    old = table(PARENT/'results','calibration',lambda r:(r['variant'],r['test'],r['law']))
    check(len(calibration)==2228,'Calibration count')
    for (v,idx,law),c in calibration.items():
        check(v in MODELS and law in LAWS and -1<=idx<len(periods),'Calibration key')
        name = 'blind' if idx==-1 else 'target'
        p = '' if idx==-1 else periods[idx]
        close(c['period_d'],p)
        check(c['test']==name,'Calibration type')
        if idx>=0:
            close(c['score'],max(float(c['score_A']),float(c['score_B'])))
        else:
            close(c['score'],doc['fit'][v]['peak_gain'])
        n,m = int(c['n']),int(c['holdout'])
        size = (8000,2000) if v!='joint' else ((20000,5000) if idx<0 or p in LANDMARKS
                                              else (6000,2000))
        check((n,m)==size,'Calibration counts')
        close(c['reference'],max(float(c['score']),float(c['floor'])))
        close(c['guard_ref'],max(float(c['score']),float(c['guard_floor'])))
        close(c['null_tail'],(int(c['above'])+1)/(n+1))
        close(c['alarm_rate'],int(c['alarms'])/m)
        rank = int(c['guard_rank'])
        q = 1-doc['min_power']
        check(left_tail(n-rank,n,q)<=doc['floor_alpha']<left_tail(n-rank+1,n,q),rank)
        check(float(c['guard_floor'])>=float(c['floor']),'Guard floor')
        if idx<0 or p==TARGET:
            ref = old[v,name,law]
            for x,y in [('score','observed'),('floor','floor'),('alarms','alarms'),
                        ('cut99','cut99'),('null_tail','null_tail'),('above','above')]:
                close(c[x],ref[y])
    legacy = list(rows(PARENT/'results/scan.tsv'))
    check(len(legacy)==960,'Original frequency scan')
    for r in legacy:
        p = float(r['period_d'])
        i = min(range(len(periods)),key=lambda k:abs(periods[k]-p))
        close(periods[i],p)
        for law in LAWS:
            here = calibration['joint',i,law]
            for h in HOSTS:
                close(here['score_'+h],r['profile_'+h],2.e-6)
    total = 0
    batches = set()
    for r in rows(root/'null_fits.tsv'):
        k = r['variant'],r['grid'],int(r['start']),r['law'],r['stage']
        check(k not in batches,k)
        batches.add(k)
        check(int(r['max_iterations'])<40000,'Unfinished exact fits')
        check(int(r['alternatives'])==2*int(r['periods'])*int(r['n']),'Null count')
        total += int(r['alternatives'])
    check(len(batches)==224 and total==doc['recalibrated_wave_fits']==37616000,'Recalibration count')
    check(doc['reused_nulls_including_holdout']==150000,'Null reuse')
    return calibration


def verify_curve(k,r,lim,doc,cal):
    v,e,i,h,law = k
    p = float(lim['period_d'])
    fit = doc['fit'][v]
    m = fit['mass_mj'][HOSTS.index(h)]
    au = ((p/365.25)**2*m/1047.35)**(1/3)
    alpha = au*fit['parallax_mas']/m
    close(lim['axis_au'],au)
    close(lim['per_mj_mas'],alpha)
    close(lim['target_ref'],cal[v,i,law]['reference'])
    close(lim['blind_ref'],cal[v,-1,law]['reference'])
    close(lim['cut99'],cal[v,-1,law]['cut99'])
    n = int(lim['n'])
    check(n==(2000 if v=='joint' and e==0. and p in LANDMARKS else 800),'Grid trials')
    mass = [float(a['mass_mj']) for a in r]
    expected = sorted([a/alpha for a in ANGULAR if abs(a-alpha*BENCH)>.006]+[BENCH])
    check(len(expected)==len(mass)==int(lim['levels']),k)
    check(mass.count(BENCH)==1,k)
    close(mass[0],lim['grid_min'])
    close(mass[-1],lim['grid_max'])
    fields = set([q for q,_ in STATS.values()]+['target_guard_weak','blind_guard_weak',
                                                'wrong_host','alias'])
    for j,(x,y) in enumerate(zip(mass,expected)):
        close(x,y)
        a = r[j]
        close(a['period_d'],p)
        check(int(a['n'])==n and all(0<=int(a[f])<=n for f in fields),k)
        check(int(a['blind_detect'])==sum(int(a[f]) for f in ('alias','wrong_host','recovered')),k)
        for t in ('target','blind'):
            check(n-int(a[t+'_over'])<=int(a[t+'_guard_weak']),k)
    for field,(z,level) in STATS.items():
        val,status = crossing(mass,[int(a[z]) for a in r],n,level)
        close(lim[field],val)
        check(lim[field+'_status']==status,(k,field))
        if field in MAIN:
            reps = int(lim['reps'])
            check(reps==(2000 if p in LANDMARKS else 1000),'Resamples')
            b,t = int(lim[field+'_below']),int(lim[field+'_above'])
            check(0<=b+t<=reps,k)
            low,high = lim[field+'_lo'],lim[field+'_hi']
            check((low=='' or high=='' or float(low)<=float(high)),(k,field))
            for q,endpoint in ((.025,low),(.975,high)):
                pos = round(q*(reps-1))
                check((endpoint=='')==(pos<b or pos>=reps-t),(k,field,q))
    top = int(lim['guard_k'])
    check(left_tail(top,n,.05)<doc['mass_alpha']<=left_tail(top+1,n,.05),'Mass guard cutoff')
    for test in ('target','blind'):
        last = max((j for j,a in enumerate(r) if int(a[test+'_guard_weak'])>top),default=-1)
        check(int(lim[test+'_guard_index'])==last+1,k)
        close(lim[test+'_guard'],mass[last+1] if last+1<len(mass) else '')


def curves(root,doc,periods,cal):
    limits = table(root,'limits')
    expected = {(v,e,i,h,law) for v,e in LAYER for i,p in enumerate(periods)
                if (v,e)==('joint',0.) or p in LANDMARKS for h in HOSTS for law in LAWS}
    check(set(limits)==expected,'Missing entries in the limit surface')
    data = defaultdict(list)
    last = None
    finished = set()
    count = 0
    total = 0
    for row in rows(root/'curves.tsv.gz'):
        k = key(row)
        if last is not None and last!=k:
            verify_curve(last,data.pop(last),limits[last],doc,cal)
            finished.add(last)
        check(k not in finished,'Unsorted curves')
        last = k
        data[k].append(row)
        count += 1
        total += int(row['n'])
    verify_curve(last,data[last],limits[last],doc,cal)
    finished.add(last)
    check(finished==expected and total==doc['training'],'Missing curves')
    check(count*2<=doc['mass_test_bound'],'Mass guard multiplicity')
    audit = table(root,'audit')
    exp = table(root,'expected')
    check(set(audit)==set(exp)==expected,'Incomplete audit')
    for k,l in limits.items():
        v,e,i,h,law = k
        close(l['period_d'],periods[i])
        a = audit[k]
        n = int(l['n'])*int(l['levels'])
        check(int(a['n'])==n and int(a['hypotheses'])==19*n,k)
        check(0<int(a['max_iters'])<40000,k)
        for f in ('P_changed','parallax_changed','noise_changed','frame_changed'):
            check(.99*n<=int(a[f])<=n,(k,f))
        for f,idx in [('target',i),('blind',-1)]:
            check(exp[k][f+'_n']==cal[v,idx,law]['holdout'],k)
            vals = [float(exp[k][f+'_'+x]) for x in ('025','16','50','84','975') if exp[k][f+'_'+x]]
            check(vals==sorted(vals),(k,'expected quantiles'))
    print('Verified',count,'mass points and',len(limits),'limit curves')
    return limits


def guard(limits,v,e,i,h):
    vals = [limits[v,e,i,h,law][z+'_guard'] for law in LAWS for z in ('target','blind')]
    return '' if '' in vals else max(map(float,vals))


def check_outcomes(a,n,mid):
    active = 0
    for t in (('blind','recovery') if mid else ('target','blind','recovery')):
        if a[t+'95']=='':
            check(a[t+'_pass']=='',t)
            continue
        active += 1
        z = int(a[t+'_pass'])
        check(0<=z<=n and float(a[t+'_lo'])-1.e-8<=z/n<=float(a[t+'_hi'])+1.e-8,t)
    if a['guard']:
        active += 1
        for t in (('blind',) if mid else ('target','blind')):
            check(0<=int(a[t+'_guard_weak'])<=n,'Guard count')
    active += int(not mid)
    check(int(a['n'])==n and int(a['total'])==n*active,'Validation counts')
    for f in ('P_changed','frame_changed','noise_changed'):
        check(.99*n*active<=int(a[f])<=n*active,'Refit activity '+f)
    check(0<int(a['max_iters'])<40000,'Validation fits')


def validate(root,doc,periods,limits):
    vals = table(root,'validation')
    tests = table(root,'benchmark')
    mids = table(root,'midpoints')
    check(set(limits)==set(vals)==set(tests),'Incomplete validation')
    check(set(mids)=={('joint',0.,i,h,l) for i in range(1007) for h in HOSTS for l in LAWS},
          'Missing midpoints')
    for k,lim in limits.items():
        v,e,i,h,law = k
        n = (2000 if periods[i] in LANDMARKS else 800) if (v,e)==('joint',0.) else 400
        a,b = vals[k],tests[k]
        check_outcomes(a,n,False)
        for name in MAIN:
            close(a[name],lim[name])
        close(a['guard'],guard(limits,v,e,i,h))
        check(int(b['n'])==n and float(b['mass_mj'])==BENCH,k)
        check(int(b['blind_detect'])==sum(int(b[f]) for f in ('wrong_host','alias','recovered')),k)
        for test in ('target','blind'):
            z = int(b[test+'_weak'])
            close(b[test+'_p'],(z+1)/(n+1))
            q = float(b[test+'_upper'])
            if z==n:
                close(q,1.)
            else:
                close(left_tail(z,n,q),.05,2.e-6)
            close(b[test+'_coverage'],1-int(b[test+'_false_exclusions'])/n)
    for k,m in mids.items():
        v,e,i,h,law = k
        check_outcomes(m,400,True)
        close(m['period_d'],periods[i])
        close(m['right_d'],periods[i+1])
        close(m['mid_d'],2./(1./periods[i]+1./periods[i+1]))
        check(float(m['period_d'])<float(m['mid_d'])<float(m['right_d']),k)
        for name in ('blind95','recovery95'):
            vals2 = [limits[v,e,j,h,law][name] for j in (i,i+1)]
            close(m[name],'' if '' in vals2 else sum(map(float,vals2))/2)
        guards = [guard(limits,v,e,j,h) for j in (i,i+1)]
        close(m['guard'],'' if '' in guards else max(guards))
    grouped = defaultdict(Counter)
    for x in rows(root/'orientation.tsv'):
        k = key(x)
        check(periods[k[2]] in LANDMARKS,k)
        grouped[k,x['test']].update({f:int(x[f]) for f in
                                     ['n','target_over','blind_over','blind_detect','recovered']})
    for k,b in tests.items():
        if periods[k[2]] not in LANDMARKS:
            continue
        n = int(b['n'])
        d = grouped[k,'benchmark']
        check(d['n']==n and d['recovered']==int(b['recovered']),k)
        for name in ('guard','recovery95'):
            if vals[k][name]:
                check(grouped[k,name]['n']==n,(k,name))
        for t in ('target','blind'):
            check(d[t+'_over']==n-int(b[t+'_weak']),k)
    check(sum(int(r['total']) for r in vals.values())==doc['validation'],'Validation total')
    check(sum(int(r['total']) for r in mids.values())==doc['midpoints'],'Midpoint total')
    by_model = doc['by_model']
    for v,e in LAYER:
        tag = v+('_eccentric' if e else '_circular')
        cells = [k for k in limits if k[:2]==(v,e)]
        check(by_model[tag]['periods']*4==len(cells),tag)
        check(sum(int(limits[k]['n'])*int(limits[k]['levels']) for k in cells)==by_model[tag]['training'],tag)
        check(sum(int(vals[k]['total']) for k in cells)==by_model[tag]['validation'],tag)
    check(doc['training']+doc['validation']+doc['midpoints']==doc['injections'],'Total injections')
    check(doc['injections']*19+doc['recalibrated_wave_fits']==doc['new_simulation_profiles'],'Total fits')
    print('Verified',doc['injections'],'injections including independent trials and midpoints')
    return tests


def overview(root,periods,limits,tests):
    lookup = table(root,'grid',lambda r:(int(r['id']),r['host']))
    check(len(lookup)==2016,'Grid')
    for (i,h),x in lookup.items():
        close(x['period_d'],periods[i])
        a = [limits['joint',0.,i,h,law] for law in LAWS]
        b = [tests['joint',0.,i,h,law] for law in LAWS]
        for r in a:
            for label in ('axis_au','per_mj_mas','n'):
                close(x[label],r[label])
        for t in MAIN:
            z = [r[t] for r in a]
            for side,fn in (('min',min),('max',max)):
                close(x[t+'_'+side],'' if '' in z else fn(map(float,z)))
        g = guard(limits,'joint',0.,i,h)
        close(x['guard_mj'],g)
        check(int(x['benchmark_guard_pass'])==int(g!='' and g<=BENCH+1.e-12),'Guard decision')
        close(x['benchmark_max_upper'],max(float(r[t+'_upper']) for r in b for t in ('target','blind')))
    for r in rows(root/'bands.tsv'):
        x,y = float(r['from_d']),float(r['to_d'])
        subset = [a for (i,h),a in lookup.items() if h==r['host'] and
                  (x<=periods[i]<y or periods[i]==y==400.)]
        check(len(subset)==int(r['n_periods']),'Band count')
        a = [q['robust_blind_mj'] for q in subset]
        for side,fn in (('best',min),('worst',max)):
            close(r['robust_blind_'+side],'' if '' in a else fn(map(float,a)))
        check(int(r['robust_benchmark_pass'])==sum(q['robust_benchmark']=='pass' for q in subset),
              'Band robustness counts')
        check(int(r['benchmark_guard_pass'])==sum(int(q['benchmark_guard_pass']) for q in subset),
              'Band benchmark counts')
        for name in MAIN+('guard',):
            field = name+('_max' if name!='guard' else '_mj')
            if all(q[field] for q in subset):
                close(r[name+'_worst'],max(float(q[field]) for q in subset))
                close(r[name+'_best'],min(float(q[field]) for q in subset))
    controls = list(rows(root/'sensitivity.tsv'))
    check(len(controls)==80,'Sensitivity grid')
    for r in controls:
        z = [x for (v,e,i,h,law),x in limits.items()
             if i==int(r['id']) and e==float(r['ecc']) and h==r['host']]
        check(2*int(r['models'])==len(z),'Sensitivity count')
        for name in MAIN:
            if all(a[name] for a in z):
                close(r[name+'_max'],max(float(a[name]) for a in z))
    prev = table(PARENT/'results','limits',lambda r:(r['variant'],r['law'],r['host'],r['test']))
    comp = list(rows(root/'reference_214.tsv'))
    check(len(comp)==12,'Previous comparison')
    for r in comp:
        test = r['metric']
        lab = dict(zip(MAIN,('target','blind','recovered')))[test]
        close(r['previous_mj'],prev['joint',r['law'],r['host'],lab]['limit_mj'])
        close(r['current_mj'],limits['joint',0.,periods.index(TARGET),r['host'],r['law']][test])
    single = {(r['host'],float(r['period_d']),r['law']):r for r in
              rows(PARENT.parent/'refit/results/limits.tsv') if r['variant']=='primary'}
    entries = list(rows(root/'comparison_f814w.tsv'))
    check(len(entries)==len(single)==64,'F814W comparison')
    for r in entries:
        p = float(r['period_d'])
        lab = 'cluster' if r['law']=='grouped' else r['law']
        prev = single[r['host'],p,lab]
        for name,field in [('blind95','pc95'),('recovery95','blind95')]:
            close(r[name+'_f814w'],prev[field])
            close(r[name+'_joint'],limits['joint',0.,periods.index(p),r['host'],r['law']][name])
            if r[name+'_ratio']:
                close(r[name+'_ratio'],float(r[name+'_joint'])/float(r[name+'_f814w']))


def stress(root,periods,limits,tests):
    grid = table(root,'validation')
    mid = table(root,'midpoints')
    summary = table(root,'validation_summary',lambda r:(r['source'],r['metric'],r['host'],r['law']))
    check(len(summary)==40,'Validation report')
    cells = table(root,'spotcheck',lambda r:(r['location'],r['test'],r['host'],r['law']))
    check(len(cells)==40,'Large-sample checks')
    plan = json.loads((root/'spotcheck.json').read_text())
    check(plan['block']==200 and plan['n']==10000 and len(plan['cases'])==40,'Repeat plan')
    for file,digest in plan['source'].items():
        check(sha(HERE/file)==digest,file)
    for j,case in enumerate(plan['cases'],1):
        cell = cells[case['location'],case['test'],case['host'],case['law']]
        check(case['stage']==177+10000*j,'Repeat seed')
        for key_name,num in case.items():
            if isinstance(num,str):
                check(cell[key_name]==num,key_name)
            else:
                close(cell[key_name],num)
    stages = set()
    for (loc,test,h,law),r in cells.items():
        stages.add(int(r['stage']))
        high = loc=='midpoint'
        check(loc in ('grid','midpoint') and h in HOSTS and law in LAWS,'Stress-test key')
        if high:
            check(test in ('blind','blind_guard','recovery'),'Midpoint rule')
        else:
            check(test in ('target','blind','recovery','target_guard','blind_guard',
                           'target_coverage','blind_coverage'),'Grid rule')
        data = mid if high else grid
        scores = []
        for i in range(len(periods)-int(high)):
            k = ('joint',0.,i,h,law)
            a = data[k]
            n = int(a['n'])
            if test.endswith('_coverage'):
                m = BENCH
                miss = int(tests[k][test.split('_')[0]+'_false_exclusions'])
            elif test.endswith('_guard'):
                if not a['guard']:
                    continue
                m = float(a['guard'])
                miss = int(a[test+'_weak'])
            else:
                if not a[test+'95']:
                    continue
                m = float(a[test+'95'])
                miss = n-int(a[test+'_pass'])
            scores.append((miss/n,-i,miss,n,m))
        frac,neg,miss,n,m = max(scores)
        source = 'midpoints' if high else ('benchmark' if test.endswith('_coverage') else 'validation')
        field = test if source=='benchmark' else test+'_pass'
        review = summary[source,field,h,law]
        success = sorted(1-fail[0] for fail in scores)
        check(len(success)==int(review['periods']),'Validation sample')
        close(review['minimum'],success[0])
        close(review['maximum'],success[-1])
        close(review['mean'],sum(success)/len(success))
        for k,q in [('p025',.025),('p975',.975)]:
            close(review[k],success[round((len(success)-1)*q)])
        close(review['median'],.5*(success[len(success)//2]+success[(len(success)-1)//2]))
        close(review['minimum_d'],r['period_d'])
        i = -neg
        check(i==int(r['id']) and miss==int(r['first_misses']) and n==int(r['first_n']),r)
        close(frac,r['first_rate'])
        close(m,r['mass_mj'])
        close(r['period_d'],periods[i] if not high else 2/(1/periods[i]+1/periods[i+1]))
        count,j = int(r['n']),int(r['misses'])
        check(count==10000 and 0<=j<=count and int(r['noise_changed'])>=.99*count,r)
        close(j/count,r['rate'])
        if j<count:
            close(left_tail(j,count,float(r['upper95'])),.05,2.e-6)
            close(left_tail(j,count,float(r['family_upper'])),.05/40,2.e-6)
    check(len(stages)==len(cells),'Duplicate validation seeds')
    print('Verified 400000 independent repetitions at the weakest validation cells')


def envelope(root,doc,periods,limits,cal):
    """Independently replay all-model stopping decisions and the simulation error budget."""
    info = json.loads((root/'envelope.json').read_text())
    for file,digest in info['source_sha256'].items():
        check(sha(HERE/file)==digest,file)
    mult = [2.10,1.65,1.45,1.30,1.15,1.]
    order = [('combined',.5),('joint',.5),('rho50',0.),('combined',0.),
             ('drift',0.),('independent',0.),('clean',0.),('joint',0.)]
    series = [(v,e,law) for v,e in order for law in LAWS]
    check(set(order)==set(LAYER) and info['checks']==[list(a) for a in series],'Model order')
    looks = [(300,1),(700,11),(1500,39)]
    check(info['looks']==[list(x) for x in looks] and info['factors']==mult,'Stopping plan')
    check(info['first_stage']==2000183 and info['seed']==doc['seed'],'Simulation stream')
    check(info['periods']==1008 and info['benchmark_mj']==BENCH,'Model grid')
    for v in MODELS:
        check(info['inputs'][v]==doc['fit'][v]['input_sha'],'Model input archive')
        for law in LAWS:
            close(info['reference'][v][law],cal[v,-1,law]['guard_ref'])
    # Each entry in the primary grid has at most 25 masses and two comparisons.
    family = Counter()
    for r in limits.values():
        family[int(r['n'])] += 2*25
    check(family=={800:225600,2000:4000},'Original grid error budget')
    first = family[800]*left_tail(11,800,.05)+family[2000]*left_tail(53,2000,.05)
    second = len(periods)*2*sum(left_tail(k,n,.05) for n,k in looks)
    allowance = doc['floor_tests']*doc['floor_alpha']
    for key_name,val in zip(('floors','grid','envelope','total'),
                            (allowance,first,second,allowance+first+second)):
        close(info['budget'][key_name],val,1.e-11)
    check(allowance+first+second<.05,'Too much familywise simulation error')
    mapping = lambda r:(int(r['id']),r['host'])
    mass_table = table(root,'envelope',mapping)
    g = table(root,'grid',mapping)
    check(set(mass_table)==set(g)=={(i,h) for i in range(1008) for h in HOSTS},'Envelope grid')
    batches = rows(root/'envelope_counts.tsv.gz')
    tests = injections = 0
    changes = ['P_changed','parallax_changed','frame_changed','noise_changed']
    for i,p in enumerate(periods):
        for h in HOSTS:
            r = mass_table[i,h]
            x = g[i,h]
            base = max(float(limits['joint',0.,i,h,l]['blind95']) for l in LAWS)
            close(r['period_d'],p)
            close(r['base_mj'],base)
            levels = sorted({base*m for m in mult}|{BENCH},reverse=True)
            close(r['max_tested_mj'],levels[0])
            passed = 0
            counts = Counter()
            worst = 0
            failed = bound = ''
            for j,m in enumerate(levels):
                for v,e,law in series:
                    z = next(batches)
                    tests += 1
                    check(mapping(z)==(i,h) and int(z['level'])==j and
                          (z['variant'],float(z['ecc']),z['law'])==(v,e,law),'Model row order')
                    close(z['guard_ref'],cal[v,-1,law]['guard_ref'])
                    close(z['mass_mj'],m,1.e-10)
                    prev = before = 0
                    for n,cut in looks:
                        weak = int(z['k'+str(n)])
                        check(before<=weak<=before+n-prev,'Model weak count')
                        ok = weak<=cut
                        if ok or weak>39 or n==1500:
                            check(n==int(z['n']) and int(z['passed'])==int(ok),'Model decision')
                            check(all(not z['k'+str(more)] for more,_ in looks if more>n),
                                  'Extra look after decision')
                            break
                        prev,before = n,weak
                    counts['n'] += n
                    for name in changes:
                        check(0<=int(z[name])<=n,'Model refit activity')
                        counts[name] += int(z[name])
                    worst = max(worst,int(z['max_iters']))
                    check(0<int(z['max_iters'])<40000,'Model iteration limit')
                    if not ok:
                        failed = m
                        break
                if failed!='':
                    break
                bound = m
                passed += 1
            status = ('pass' if BENCH in levels[:passed] else
                      'inconclusive' if failed==BENCH else 'unreached')
            check(r['benchmark_status']==x['robust_benchmark']==status,'Benchmark disposition')
            check(passed==int(r['passed_levels']) and worst==int(r['max_iters']),'Summary counts')
            for name,val in counts.items():
                check(val==int(r[name]) and val>=.99*counts['n'],'Envelope audit '+name)
            close(r['failed_mj'],failed)
            close(r['robust_blind_mj'],bound)
            close(x['robust_blind_mj'],bound)
            injections += counts['n']
    check(next(batches,None) is None and info['completed_checks']==tests,'Model cell count')
    check(info['injections']==injections and info['profiles']==19*injections,'Envelope trials')
    print('Verified',injections,'all-model trials and all sequential decisions,',
          'simulation error bound',round(allowance+first+second,6))


def numerical(root):
    depth = list(rows(root/'depth.tsv'))
    check(len(depth)==1008,'Number of depth checks')
    for r in depth:
        check(1<=int(r['short_rank'])<=8 and 16<=int(r['n_maxima'])<512,'Search depth')
        check(float(r['full_score'])>=float(r['short_score'])-2.e-7,'Peak ordering')
        if int(r['full_rank'])<=8:
            close(r['short_score'],r['full_score'])
    matrix = list(rows(root/'matrix.tsv'))
    check(len(matrix)==312,'Number of independent optimizations')
    for r in matrix:
        close(2*(float(r['scipy_ll'])-float(r['compiled_ll'])),r['delta_2loglike'],3.e-6)
    solutions = list(rows(root/'stationary.tsv'))
    check(len(solutions)==len(matrix),'Missing cross-start pairs')
    for ref,r in zip(solutions,matrix):
        check(all(ref[k]==r[k] for k in ('variant','law','trial_period','injected','model')),
              'Wrong optimizer comparison')
        for name in ('dense_at_compiled','compiled_at_dense'):
            check(abs(float(ref[name]))<1.e-6,'Likelihood mismatch')
        close(ref['original_difference'],r['delta_2loglike'])
        check(abs(float(ref['cross_start_difference']))<1.e-4,'Cross-start mismatch')
        if r['variant']=='joint':
            check(abs(float(ref['original_difference']))<1.e-4,'Primary start disagreement')
    extra = list(rows(root/'restart.tsv'))
    cuts = list(rows(root/'restart_calibration.tsv'))
    check(len(extra)==720 and len(cuts)==120,'Additional-start tests')
    check(sum(int(r['n']) for r in extra)==144000,'Restart injection count')
    for r in extra:
        for kind in ('target','blind','detected','recovered'):
            a,b,c = [int(r[kind+s]) for s in ('_standard','_extra','_changes')]
            check(0<=a<=200 and 0<=b<=200 and abs(a-b)<=c<=min(a+b,400-a-b)
                  and (c+a-b)%2==0,'Paired decisions')
    total = sum(int(r['changed']) for r in depth)
    diff = max(abs(float(r['delta_2loglike'])) for r in matrix)
    print('Expanded-search changes',total,'of',len(depth),'and largest absolute 2-log-likelihood difference',diff)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=HERE/'results')
    parser.add_argument('--checksums',action='store_true')
    args = parser.parse_args()
    root = args.results
    if args.checksums:
        checksums(root)
    doc = json.loads((root/'summary.json').read_text())
    periods = grid()
    check(len(periods)==1008,'Period count')
    sources(doc)
    cal = nulls(root,doc,periods)
    limits = curves(root,doc,periods,cal)
    tests = validate(root,doc,periods,limits)
    overview(root,periods,limits,tests)
    numerical(root)
    stress(root,periods,limits,tests)
    envelope(root,doc,periods,limits,cal)
    print('Two-filter period survey verified')


if __name__=='__main__':
    main()
