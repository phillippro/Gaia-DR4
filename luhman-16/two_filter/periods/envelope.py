"""Certify blind-search masses across all eight model and orbit choices on the full grid."""
import argparse
from functools import lru_cache
import json
import os
import numpy as np
from scipy.stats import binom

from foundation import (ARCHIVE, BENCH, KEEP, LAWS, MODELS, PERIODS, PUB, SEED,
                        encode, fingerprints, record, sample, tsv)
import collect_range as estimates
import curves
import inject_range as sim
from publish import packed

ROOT = ARCHIVE/'envelope'
# Fix all nodes before the new injections. Descend only while every cell passes.
FACTORS = (2.10, 1.65, 1.45, 1.30, 1.15, 1.)
MODELS_ECC = (('combined',.5),('joint',.5),('rho50',0.),('combined',0.),
              ('drift',0.),('independent',0.),('clean',0.),('joint',0.))
CELLS = [(v,e,law) for v,e in MODELS_ECC for law in LAWS]
LOOKS = ((300,1),(700,11),(1500,39))
FIRST_STAGE = 2_000_183
ACTIVITY = ('P_changed','parallax_changed','frame_changed','noise_changed')


def budgets():
    # Exact size at the 5% boundary, using worst-case counts of each grid type.
    # A fixed descending sequence requires a false pass of its first true null.
    first = 225600*binom.cdf(11,800,.05)+4000*binom.cdf(53,2000,.05)
    second = len(PERIODS)*2*sum(binom.cdf(k,n,.05) for n,k in LOOKS)
    if len(PERIODS)!=1008 or .025+first+second>=.05:
        raise ValueError('Simulation error budget exceeded')
    return dict(floors=.025,grid=first,envelope=second,total=.025+first+second)


def stage(idx,h):
    return FIRST_STAGE+1000*idx+10*h


def levels(base):
    return sorted({base*a for a in FACTORS}|{BENCH},reverse=True)


@lru_cache(None)
def primary(idx,h):
    rows = [r['limits'] for r in estimates.read('joint','circular',idx)
            if r['limits']['host']=='AB'[h]]
    if len(rows)!=2 or any(not r['blind95'] for r in rows):
        raise ValueError('No bracket for primary limit')
    # Match the public per-law table to make level selection reproducible.
    return float(format(max(x['blind95'] for x in rows),'.10g'))


def setup():
    global datasets,refs,spec
    datasets = {v:sample(v) for v in MODELS}
    refs = {}
    inputs = {}
    for v,d in datasets.items():
        for layer in ('circular','eccentric') if v in ('joint','combined') else ('circular',):
            full = estimates.check_spec(v,layer,d)
            path = estimates.ROOT/layer/v/'manifest.json'
            if full!=json.loads(path.read_text()):
                raise ValueError('Changed input or training code')
            inputs[v] = full['training']['parent']['inputs']
        refs[v] = {law:curves.calibration(v,-1,law)[0]['guard_ref'] for law in LAWS}
    spec = dict(factors=FACTORS,benchmark_mj=BENCH,checks=CELLS,looks=LOOKS,
                reference=refs,inputs=inputs,seed=SEED,first_stage=FIRST_STAGE,
                budget=budgets(),source_sha256=fingerprints(
                    ['envelope.py','foundation.py','inject_range.py','references.py',
                     'collect_range.py','curves.py','publish.py']))
    record(ROOT/'manifest.json',spec)


def test_cell(idx,h,level,mass,cell):
    v,e,law = cell
    ref = refs[v][law]
    r = dict(id=idx,host='AB'[h],level=level,mass_mj=mass,variant=v,ecc=e,law=law,
             guard_ref=ref,k300='',k700='',k1500='',n=0,passed=0,
             **dict.fromkeys(ACTIVITY,0),max_iters=0)
    weak = 0
    for part,(n,cut) in enumerate(LOOKS):
        # Distinct random blocks within each cell. Paired draws across models and masses.
        out = sim.survey_block(datasets[v],stage(idx,h),part,law,h,PERIODS[idx],
                               np.array([mass]),n=n-r['n'],ecc=e)
        weak += int(np.sum(out['trials'][0,:,2]<=ref))
        a = out['audit'][0]
        r['n'] = n
        r['k'+str(n)] = weak
        for j,key in enumerate(ACTIVITY,1):
            r[key] += int(a[j])
        r['max_iters'] = max(r['max_iters'],int(a[6]))
        if weak<=cut:
            r['passed'] = 1
            break
        if weak>LOOKS[-1][1]:
            break
    return r


def filename(idx,h):
    return ROOT/f'{idx:04}_{"AB"[h]}.json'


def check(rows,idx,h,base,complete=False):
    masses = levels(base)
    winner = ''
    failed = ''
    index = 0
    for j,mass in enumerate(masses):
        if index==len(rows):
            break
        for v,e,law in CELLS:
            r = rows[index]
            index += 1
            if ((r['id'],r['host'],r['level'],r['variant'],r['ecc'],r['law'])
                    !=(idx,'AB'[h],j,v,e,law) or r['mass_mj']!=mass
                    or r['guard_ref']!=refs[v][law] or not 0<r['max_iters']<40000
                    or not all(0<=r[k]<=r['n'] for k in ACTIVITY)):
                raise ValueError('Inconsistent model check')
            prev = count = 0
            for n,cut in LOOKS:
                k = r['k'+str(n)]
                if not (isinstance(k,int) and count<=k<=count+n-prev):
                    raise ValueError('Invalid sequence of cumulative counts')
                prev,count = n,k
                if k<=cut or k>LOOKS[-1][1] or n==LOOKS[-1][0]:
                    if (r['passed']!=int(k<=cut) or r['n']!=n or
                            any(r['k'+str(m)]!='' for m,_ in LOOKS if m>n)):
                        raise ValueError('Invalid stopping decision')
                    break
            if not r['passed']:
                failed = mass
                break
        if failed!='':
            break
        winner = mass
    done = failed!='' or winner==masses[-1]
    if index!=len(rows) or (complete and not done):
        raise ValueError('Unexpected number of checks')
    return winner,failed,done


def task(job):
    idx,h = job
    path = filename(idx,h)
    base = primary(idx,h)
    rows = json.loads(path.read_text()) if path.exists() else []
    if check(rows,idx,h,base)[2]:
        return 0
    cost = 0
    for j,mass in enumerate(levels(base)):
        if j*len(CELLS)<len(rows):
            continue
        for cell in CELLS:
            r = test_cell(idx,h,j,mass,cell)
            rows.append(r)
            cost += r['n']
            if not r['passed']:
                break
        _,_,done = check(rows,idx,h,base)
        tmp = path.with_suffix(f'.{os.getpid()}.tmp')
        tmp.write_text(encode(path,rows))
        tmp.replace(path)
        if done:
            return cost
    raise ValueError('Incomplete descending sequence')


def assemble():
    totals = []
    detail = []
    for idx,p in enumerate(PERIODS):
        for h in range(2):
            base = primary(idx,h)
            batch = json.loads(filename(idx,h).read_text())
            mass,fail,_ = check(batch,idx,h,base,complete=True)
            nodes = levels(base)
            passed = nodes.index(mass)+1 if mass!='' else 0
            status = ('pass' if BENCH in nodes[:passed] else
                      'inconclusive' if fail==BENCH else 'unreached')
            totals.append(dict(id=idx,period_d=p,host='AB'[h],base_mj=base,
                               max_tested_mj=nodes[0],robust_blind_mj=mass,
                               failed_mj=fail,passed_levels=passed,
                               benchmark_status=status,n=sum(r['n'] for r in batch),
                               **{k:sum(r[k] for r in batch) for k in ACTIVITY},
                               max_iters=max(r['max_iters'] for r in batch)))
            detail.extend(batch)
    tsv(PUB/'envelope.tsv',totals)
    packed(PUB/'envelope_counts.tsv.gz',detail)
    n = sum(r['n'] for r in totals)
    doc = dict(**spec,periods=len(PERIODS),injections=n,profiles=n*(3+2*KEEP),
               completed_checks=len(detail))
    path = PUB/'envelope.json'
    path.write_text(encode(path,doc))
    print('Full-model envelope',len(totals),'rows',n,'injections')
    for host in 'AB':
        z = [r for r in totals if r['host']==host]
        misses = [r['period_d'] for r in z if r['benchmark_status']!='pass']
        print(host,'unbounded',sum(r['robust_blind_mj']=='' for r in z),
              'last benchmark miss',max(misses,default='none'),'passing',len(z)-len(misses))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ids',type=int,nargs='+')
    ap.add_argument('--shard',type=int,nargs=2,default=(0,1))
    ap.add_argument('--publish',action='store_true')
    args = ap.parse_args()
    i,k = args.shard
    if not 0<=i<k:
        ap.error('Invalid split')
    setup()
    if args.publish:
        if args.ids is not None or k!=1:
            ap.error('Collect all periods together')
        assemble()
    else:
        ids = list(range(len(PERIODS)))[i::k]
        if args.ids is not None:
            if not set(args.ids).issubset(ids):
                ap.error('Unknown period for this split')
            ids = sorted(set(args.ids))
        sim.dispatch(task,[(idx,h) for idx in ids for h in range(2)],'full-model blind checks')
        print('Full-model checks complete')


if __name__=='__main__':
    main()
