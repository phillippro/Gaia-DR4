"""Build compact, auditable per-period records on the compute node."""
import argparse
import json
from pathlib import Path
import os
import time
import numpy as np
from foundation import (ARCHIVE, GRID, LAWS, MODELS, PERIODS, PUB, SPARSE, encode,
                        fingerprints, record, sample, tsv)
import inject_range as sim
import references as ref
import curves

ROOT = ARCHIVE/'estimates'
SOURCES = ('curves.py','references.py','collect_range.py')
STUDIES = [('circular',v) for v in MODELS]+[('eccentric',v) for v in ('joint','combined')]


def file(v,layer,idx):
    return ROOT/layer/v/f'{idx:04}.json'


def indices(v,layer):
    return [sim.period_id(p) for p in (PERIODS if v=='joint' and layer=='circular' else SPARSE)]


def check_spec(v,layer,d):
    path = sim.ROOT/layer/v/'manifest.json'
    expected = json.loads(encode(path,sim.config(d,v,layer)))
    if json.loads(path.read_text())!=expected:
        raise ValueError('Mismatched injection run')
    reference = json.loads((ref.ROOT/v/'manifest.json').read_text())
    if (reference['source']!=fingerprints(['references.py'])
        or reference['config']['parent']!=expected['parent']):
        raise ValueError('Mismatched calibration')
    return dict(training=expected,calibration=reference,source=fingerprints(SOURCES))


def read(v,layer,idx):
    records = json.loads(file(v,layer,idx).read_text())
    if len(records)!=2*len(LAWS):
        raise ValueError('Missing host or noise model')
    for k,(law,h) in enumerate((law,h) for law in LAWS for h in range(2)):
        r = records[k]
        lim = r['limits']
        for field,val in curves.cell(v,layer,idx,law,h).items():
            if lim[field]!=val:
                raise ValueError('Wrong period record')
        if (lim['levels']!=len(r['curves']) or lim['n']*lim['levels']!=r['audit']['n']
                or lim['n']!=sim.count(v,layer,sim.grid_name(PERIODS[idx]))):
            raise ValueError('Missing trials')
    return records


def collect(idx):
    path = file(v,layer,idx)
    if path.exists():
        read(v,layer,idx)
        return 0
    rows = [curves.summarise(d,v,layer,(idx,law,h)) for law in LAWS for h in range(2)]
    if PERIODS[idx] in SPARSE:
        print(v,layer,PERIODS[idx],
              [[round(z['limits'][k],5) if z['limits'][k]!='' else '' for k in curves.MAIN]
               for z in rows],flush=True)
    tmp = path.with_suffix(f'.{os.getpid()}.tmp')
    tmp.write_text(encode(path,rows))
    tmp.replace(path)
    return sum(x['audit']['n'] for x in read(v,layer,idx))


def main():
    global d,v,layer
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--variants',nargs='+',choices=tuple(MODELS),default=list(MODELS))
    ap.add_argument('--layers',nargs='+',choices=tuple(sim.STAGES),default=list(sim.STAGES))
    ap.add_argument('--grids',nargs='+',choices=tuple(GRID),default=list(GRID))
    ap.add_argument('--shard',type=int,nargs=2,default=(0,1))
    ap.add_argument('--ids',nargs='+',type=int)
    args = ap.parse_args()
    for layer,v in STUDIES:
        if v not in args.variants or layer not in args.layers:
            continue
        jobs = [sim.period_id(p) for grid in args.grids if sim.count(v,layer,grid)
                for p in GRID[grid][args.shard[0]::args.shard[1]]
                if args.ids is None or sim.period_id(p) in args.ids]
        if jobs:
            d = sample(v)
            spec = check_spec(v,layer,d)
            record(ROOT/layer/v/'manifest.json',spec)
            sim.dispatch(collect,jobs,f'reduce {layer} {v}')
    print('Estimates complete')


if __name__=='__main__':
    main()
