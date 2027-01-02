"""Independent injections at the fitted limits and between adjacent grid frequencies."""
import argparse
from functools import lru_cache
import json
import numpy as np
from foundation import (ARCHIVE, BENCH, GRID, LAWS, MODELS, PERIODS, SPARSE, fingerprints,
                        record, sample, store_npz)
import collect_range as estimates
import inject_range as sim

ROOT = ARCHIVE/'validation'
SOURCES = ('challenge.py',)
STAGE = {'primary':102,'alternate':104,'midpoint':105,'eccentric':106}
COUNTS = {'landmarks':2000,'dense':800,'alternate':400,'midpoint':400}
TESTS = ('target95','blind95','recovery95','guard','benchmark')
MID_TESTS = ('blind95','recovery95','guard')


def stage(v,layer,idx,mid):
    # Independent streams across periods in the challenge. Matching trials across
    # masses, laws and hosts *within* each challenge period.
    tag = 'midpoint' if mid else ('eccentric' if layer=='eccentric' else
                                ('alternate' if v!='joint' else 'primary'))
    return STAGE[tag]+1000*(idx+1)


def count(v,layer,idx,mid):
    if mid:
        return COUNTS['midpoint']
    if v!='joint' or layer!='circular':
        return COUNTS['alternate']
    return COUNTS[sim.grid_name(PERIODS[idx])]


def folder(v,layer,mid):
    return ROOT/('midpoint' if mid else layer)/v


def setup(v,layer,mid,d):
    if mid and (v!='joint' or layer!='circular'):
        raise ValueError('Midpoints use the joint circular model')
    base = estimates.check_spec(v,layer,d)
    if base!=json.loads((estimates.ROOT/layer/v/'manifest.json').read_text()):
        raise ValueError('Changed training curve inputs')
    return dict(estimate=base,midpoint=mid,source=fingerprints(SOURCES),
                stage=STAGE,counts=COUNTS,tests=list(MID_TESTS if mid else TESTS))


@lru_cache(8)
def lookup(v,layer,idx):
    return {(r['limits']['law'],'AB'.index(r['limits']['host'])):r['limits']
            for r in estimates.read(v,layer,idx)}


def recipes(v,layer,mid,idx,law,h):
    # The guard must be on the common mass grid for both laws of this model.
    # If an endpoint is unbracketed, retain a missing challenge, never extrapolate.
    ids = (idx,idx+1) if mid else (idx,)
    period = 1./np.mean(1./PERIODS[list(ids)]) if mid else PERIODS[idx]
    rows = [lookup(v,layer,i) for i in ids]
    points = {}
    for test in ('blind95','recovery95') if mid else TESTS[:3]:
        z = [r[law,h][test] for r in rows]
        if '' not in z:
            points[test] = float(np.mean(z))
    guards = [r[current,h][test+'_guard'] for r in rows for current in LAWS
              for test in ('target','blind')]
    if '' not in guards:
        points['guard'] = max(guards)
    if not mid:
        points['benchmark'] = BENCH
    return float(period),points


def jobs(v,layer,mid,ids):
    for idx in ids:
        if mid and idx>=len(PERIODS)-1:
            continue
        n = count(v,layer,idx,mid)
        if n%sim.BLOCK:
            raise ValueError('Partial challenge batch')
        for i in range(n//sim.BLOCK):
            for law in LAWS:
                for h in range(2):
                    yield idx,law,h,i


def task(job):
    idx,law,h,i = job
    p,points = recipes(v,layer,mid,idx,law,h)
    m = np.array(list(points.values()))
    path = sim.path_for(folder(v,layer,mid),job)
    if path.exists():
        with np.load(path) as f:
            sim.validate(f,m,sim.BLOCK)
        return 0
    pack = sim.survey_block(d,stage(v,layer,idx,mid),i,law,h,p,m,
                            ecc=.5 if layer=='eccentric' else 0.)
    store_npz(path,**pack)
    return len(m)*sim.BLOCK


def gather(v,layer,mid,idx,law,h):
    p,points = recipes(v,layer,mid,idx,law,h)
    m = np.array(list(points.values()))
    x,b = [],[]
    n = count(v,layer,idx,mid)
    for i in range(n//sim.BLOCK):
        path = sim.path_for(folder(v,layer,mid),(idx,law,h,i))
        with np.load(path) as f:
            z,diag,_ = sim.validate(f,m,sim.BLOCK)
        x.append(z)
        b.append(diag)
    audit = np.sum(b,axis=0)
    audit[:,6:8] = np.max(b,axis=0)[:,6:8]
    return p,points,np.concatenate(x,axis=1),audit


def main():
    global v,layer,mid,d
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--variants',nargs='+',choices=tuple(MODELS),default=['joint'])
    ap.add_argument('--layers',nargs='+',choices=tuple(sim.STAGES),default=['circular'])
    ap.add_argument('--grids',nargs='+',choices=tuple(GRID),default=list(GRID))
    ap.add_argument('--shard',type=int,nargs=2,default=(0,1))
    ap.add_argument('--ids',nargs='+',type=int)
    ap.add_argument('--midpoint',action='store_true')
    args = ap.parse_args()
    mid = args.midpoint
    for layer,v in estimates.STUDIES:
        if v not in args.variants or layer not in args.layers:
            continue
        ids = [sim.period_id(p) for grid in args.grids if sim.count(v,layer,grid)
               for p in GRID[grid][args.shard[0]::args.shard[1]]
               if args.ids is None or sim.period_id(p) in args.ids]
        if not ids:
            continue
        d = sample(v)
        spec = setup(v,layer,mid,d)
        record(folder(v,layer,mid)/'manifest.json',spec)
        sim.dispatch(task,list(jobs(v,layer,mid,ids)),f'validate {layer} {v} mid={mid}')
    print('Challenges complete')


if __name__=='__main__':
    main()
