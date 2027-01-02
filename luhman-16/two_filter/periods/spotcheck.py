"""Fresh large samples for the weakest primary validation cells, with selection held fixed."""
import csv
import numpy as np

from foundation import (ARCHIVE, BENCH, LAWS, PERIODS, PUB, cp_upper, fingerprints,
                        record, sample, store_npz, tsv, wilson)
import challenge as ch
import curves
import inject_range as sim

ROOT = ARCHIVE/'repeat'
N = 10000
BATCH = sim.BLOCK
STAGE = 177
RULES = (('target','target95'),('blind','blind95'),('recovery','recovery95'),
         ('target_guard','guard'),('blind_guard','guard'),
         ('target_coverage','benchmark'),('blind_coverage','benchmark'))


def read(path):
    with path.open(encoding='utf-8') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))


def select():
    tests = []
    bench = {(r['host'],r['law'],int(r['id'])):r for r in read(PUB/'benchmark.tsv')
             if r['variant']=='joint' and float(r['ecc'])==0.}
    for mid in (False,True):
        name = 'midpoints' if mid else 'validation'
        all_rows = [r for r in read(PUB/(name+'.tsv')) if r['variant']=='joint' and float(r['ecc'])==0.]
        for host in 'AB':
            for law in LAWS:
                rows = [r for r in all_rows if r['host']==host and r['law']==law]
                if len(rows)!=len(PERIODS)-int(mid):
                    raise ValueError('Incomplete selection sample')
                for test,role in RULES:
                    if mid and test not in ('blind','recovery','blind_guard'):
                        continue
                    candidates = []
                    for x in rows:
                        i = int(x['id'])
                        nn = int(x['n'])
                        if role=='benchmark':
                            misses = int(bench[host,law,i][test.split('_')[0]+'_false_exclusions'])
                        elif role=='guard':
                            if not x['guard']:
                                continue
                            misses = int(x[test+'_weak'])
                        else:
                            if not x[role]:
                                continue
                            misses = nn-int(x[test+'_pass'])
                        candidates.append((misses/nn,-i,misses,nn))
                    rate,negative,misses,nn = max(candidates)
                    idx = -negative
                    p,points = ch.recipes('joint','circular',mid,idx,law,'AB'.index(host))
                    tests.append(dict(location='midpoint' if mid else 'grid',id=idx,period_d=p,
                                      law=law,host=host,test=test,mass_mj=points[role],
                                      first_n=nn,first_misses=misses,first_rate=rate,
                                      stage=STAGE+10000*(len(tests)+1)))
    if len(tests)!=40 or N%BATCH:
        raise ValueError('Audit plan')
    return tests


def filename(j,k):
    return ROOT/f'{j:02}'/f'{k:03}.npz'


def task(job):
    j,k = job
    row = cases[j]
    path = filename(j,k)
    m = np.array([row['mass_mj']])
    if path.exists():
        with np.load(path) as f:
            sim.validate(f,m,BATCH)
        return 0
    block = sim.survey_block(d,row['stage'],k,row['law'],'AB'.index(row['host']),
                             row['period_d'],m,n=BATCH)
    store_npz(path,**block)
    return BATCH


def assess(j,r):
    h = 'AB'.index(r['host'])
    idx,law = r['id'],r['law']
    x = []
    changed = 0
    for k in range(N//BATCH):
        with np.load(filename(j,k)) as z:
            pack,diag,_ = sim.validate(z,np.array([r['mass_mj']]),BATCH)
        x.append(pack)
        changed += int(diag[0,4])
    obs = np.concatenate(x,axis=1)
    t = curves.calibration('joint',idx,law)
    b = curves.calibration('joint',-1,law)
    f,score = curves.flagsets(obs,h,r['period_d'],d['span'],t[0],b[0])
    label = r['test']
    if label.endswith('_coverage'):
        name = label.split('_')[0]
        recipe = t if name=='target' else b
        mass,_,trial,_,_ = curves.load_training(d,'joint','circular',idx,law,h)
        _,s = curves.flagsets(trial,h,r['period_d'],d['span'],t[0],b[0])
        est = curves.invert(mass,np.sort(s[name],axis=1),score[name][0],recipe[0]['floor'])
        misses = int((est<BENCH-1.e-12).sum())
    elif label.endswith('_guard'):
        misses = int(f[label+'_weak'].sum())
    else:
        tag = 'recovered' if label=='recovery' else label+'_over'
        misses = N-int(f[tag].sum())
    low,high = wilson(misses,N)
    return dict(**r,n=N,misses=misses,rate=misses/N,lo=low,hi=high,
                upper95=cp_upper(misses,N),family_upper=cp_upper(misses,N,.05/len(cases)),
                noise_changed=changed)


def main():
    global cases,d
    cases = select()
    d = sample('joint')
    record(ROOT/'manifest.json',dict(cases=cases,n=N,block=BATCH,source=fingerprints(
        ['spotcheck.py','challenge.py','curves.py','foundation.py','inject_range.py'])))
    sim.dispatch(task,[(i,k) for k in range(N//BATCH) for i in range(len(cases))],
                 'fresh audit of selected validation cells')
    rows = [assess(i,r) for i,r in enumerate(cases)]
    for loc in ('grid','midpoint'):
        for label,_ in RULES:
            group = [r for r in rows if r['location']==loc and r['test']==label]
            if group:
                print(loc,label,'largest initial and fresh miss rates',
                      max(r['first_rate'] for r in group),max(r['rate'] for r in group),
                      'largest simultaneous upper',max(r['family_upper'] for r in group))
    tsv(PUB/'spotcheck.tsv',rows)


if __name__=='__main__':
    main()
