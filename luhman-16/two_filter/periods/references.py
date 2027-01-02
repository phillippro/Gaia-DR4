"""Assemble calibration and held-out samples. Simultaneous guards cover the tested grid."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from multiprocessing import get_context
import argparse
import json
import numpy as np
from scipy.stats import binom

from foundation import (ARCHIVE, GRID, LAWS, MIN_POWER, MODELS, PERIODS, PUB, SPARSE,
                        TARGET, fingerprints, record, sample, single, store_npz, threads,
                        tsv, wilson)
from calibrate import DIRECTORY, STEP, check, config, count, label
from inject_range import ANGLES, period_id
from reduce import threshold

ROOT = ARCHIVE/'references'
REPS = 2000
# 2 noise laws per period and model. Six distinct blind calibrations per law.
N_MODELS = len(MODELS)
N_PERIOD_MODELS = len(PERIODS)+(N_MODELS-1)*len(SPARSE)
N_FLOORS = len(LAWS)*(N_PERIOD_MODELS+N_MODELS)
# Include the two eccentric stress tests. Each has two hosts, two errors,
# both statistics, and at most one extra mass in addition to the angular grid.
N_MASS = (N_PERIOD_MODELS+2*len(SPARSE))*2*len(LAWS)*2*(len(ANGLES)+1)
FLOOR_ALPHA = .025/N_FLOORS
MASS_ALPHA = .025/N_MASS


def path(v,idx):
    return ROOT/v/('blind.npz' if idx<0 else f'{idx:04}.npz')


def sort_key(row):
    return (tuple(MODELS).index(row['variant']),row['id'],row['law'],row['test'])


def key(v,idx,law):
    return dict(variant=v,id=idx,period_d=PERIODS[idx] if idx>=0 else '',
                law=law,test='target' if idx>=0 else 'blind')


@lru_cache(None)
def floor_rank(n):
    # P(Bin(n,p) > k) <= alpha, return the 1-based rank k+1.
    k = int(binom.isf(FLOOR_ALPHA,n,MIN_POWER))
    if not (k<n and binom.sf(k,n,MIN_POWER)<=FLOOR_ALPHA<binom.sf(k-1,n,MIN_POWER)):
        raise ValueError('Order statistic outside sample')
    return k+1


@lru_cache(None)
def largest_weak(n):
    # Equivalent to an exact one-sided upper endpoint strictly below 0.05.
    k = int(binom.ppf(MASS_ALPHA,n,.05))-1
    if not (0<=k and binom.cdf(k,n,.05)<MASS_ALPHA<=binom.cdf(k+1,n,.05)):
        raise ValueError('Inadequate trial count for simultaneous bound')
    return k


def stats(cal,held,observed,idx,law,v):
    target = idx>=0
    obs = float(np.max(observed))
    if target:
        if cal.shape[1]!=2 or held.shape[1]!=2:
            raise ValueError('Missing host')
        z = cal.max(axis=1)
        test = held.max(axis=1)
    else:
        z,test = cal,held
    if not np.isfinite(z).all() or not np.isfinite(test).all() or min(z.min(),test.min())< -1.e-7:
        raise ValueError('Invalid samples')
    n,r = len(z),len(test)
    f,fb = threshold(z,REPS,101+int(not target),MIN_POWER)
    c,cb = threshold(z,REPS,201+int(not target))
    rank = floor_rank(n)
    fhi = np.partition(z,rank-1)[rank-1]
    hits = int(np.sum(z>=obs))
    alarms = int(np.sum(test>c))
    lo,hi = wilson(alarms,r)
    fields = dict(**key(v,idx,law),score_A=observed[0] if target else '',
                  score_B=observed[1] if target else '',score=obs,n=n,above=hits,
                  null_tail=(1+hits)/(1+n),floor=f,reference=max(obs,f),
                  guard_rank=rank,guard_floor=fhi,guard_ref=max(obs,fhi),
                  cut99=c,cut99_lo=np.quantile(cb,.025),cut99_hi=np.quantile(cb,.975),
                  holdout=r,alarms=alarms,alarm_rate=alarms/r,lo=lo,hi=hi)
    return fields,np.maximum(obs,fb),cb,test


def reference(v,idx,law):
    with np.load(path(v,idx)) as pack:
        return stats(pack[law+'_null'],pack[law+'_holdout'],pack['observed'],idx,law,v)


def read_block(cfg,grid,start,law,stage):
    rows = []
    audit = np.zeros(3)
    chunk = single.BLOCK[stage]
    total = count(cfg,grid,stage)
    size = len(GRID[grid][start:start+STEP])
    for i in range(total//chunk):
        p = DIRECTORY/cfg['variant']/label((grid,start,law,stage,i))
        scores,diag = check(p,chunk,size)
        rows.append(scores)
        audit[0] += diag[:,0].sum()
        audit[1:] = np.maximum(audit[1:],diag[:,1:].max(axis=0))
    cube = np.concatenate(rows)
    if cube.shape!=(total,size,2):
        raise ValueError('Missing nulls')
    row = dict(variant=cfg['variant'],grid=grid,start=start,law=law,stage=stage,
               periods=size,n=total,alternatives=2*size*total,improved=int(audit[0]),
               max_improvement=audit[1],max_iterations=int(audit[2]))
    return cube,row


def assemble(job):
    cfg,grid,start = job
    v = cfg['variant']
    base = DIRECTORY/v
    rows,checks = [],[]
    with np.load(base/'reference.npz') as f:
        if grid=='blind':
            data = {k:f[k] for k in f.files if k not in GRID}
            real = json.loads((base/'measured.json').read_text())
            store_npz(path(v,-1),observed=np.asarray(real['peak_gain']),**data)
            for law in LAWS:
                rows.append(reference(v,-1,law)[0])
            return rows,checks
        obs = f[grid][start:start+STEP]
    cubes = {}
    for law in LAWS:
        for st in ('null','holdout'):
            cube,check_row = read_block(cfg,grid,start,law,st)
            cubes[law+'_'+st] = cube
            checks.append(check_row)
    for j,period in enumerate(GRID[grid][start:start+STEP]):
        idx = period_id(period)
        store_npz(path(v,idx),observed=obs[j],**{k:c[:,j] for k,c in cubes.items()})
        for law in LAWS:
            rows.append(reference(v,idx,law)[0])
    return rows,checks


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--variants',nargs='+',choices=tuple(MODELS),default=list(MODELS))
    ap.add_argument('--grids',nargs='+',choices=tuple(GRID),default=list(GRID))
    args = ap.parse_args()
    jobs = []
    expected = 0
    for v in args.variants:
        cfg = config(sample(v),v)
        if cfg!=json.loads((DIRECTORY/v/'manifest.json').read_text()):
            raise ValueError('Stale calibration')
        record(ROOT/v/'manifest.json',dict(config=cfg,source=fingerprints(['references.py']),
                                           reps=REPS,n_mass=N_MASS,n_floor=N_FLOORS))
        jobs.append((cfg,'blind',0))
        expected += len(LAWS)
        for grid in args.grids:
            if grid=='dense' and v!='joint':
                continue
            jobs.extend((cfg,grid,i) for i in range(0,len(GRID[grid]),STEP))
            expected += len(GRID[grid])*len(LAWS)
    with ProcessPoolExecutor(threads(),mp_context=get_context('fork')) as pool:
        chunks = list(pool.map(assemble,jobs))
    rows = sorted((r for group,_ in chunks for r in group),key=sort_key)
    checks = [x for _,group in chunks for x in group]
    if len(rows)!=expected or len(set(map(sort_key,rows)))!=expected:
        raise ValueError('Incomplete references')
    pub = PUB if set(args.variants)==set(MODELS) and set(args.grids)==set(GRID) else ARCHIVE/'pilot'
    pub.mkdir(exist_ok=True)
    tsv(pub/'calibration.tsv',rows)
    tsv(pub/'null_fits.tsv',checks)
    print('calibrations',len(rows),'wave fits',sum(r['alternatives'] for r in checks),
          'max iterations',max(r['max_iterations'] for r in checks))
    for n in (800,2000):
        print('Simultaneous weak cutoff',n,largest_weak(n))
    for row in rows:
        if row['variant']=='joint' and row['id'] in (-1,period_id(TARGET)):
            print(row)
    print('References complete')


if __name__=='__main__':
    main()
