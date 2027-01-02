"""Re-use verified no-planet states, then refit both exact-period alternatives."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
import json
from pathlib import Path
import time
import numpy as np
from foundation import (ARCHIVE, GRID, HERE, KEEP, LAWS, LL, MODELS, SPARSE, TARGET,
                        digest, fingerprints, noise, peak_list, record, sample, search,
                        single, spectrum, store_npz, targeted, threads)

DIRECTORY = ARCHIVE/'calibration'
SOURCES = ('calibrate.py','foundation.py','exact.cpp')
STEP = 20
DENSE_N = {'null':6000,'holdout':2000}


def config(d,variant):
    base = single.manifest(variant,d)
    return dict(variant=variant,parent=base,step=STEP,source=fingerprints(SOURCES),
                dense_n=DENSE_N,grid={k:v.tolist() for k,v in GRID.items()})


def count(cfg,grid,stage):
    return cfg['parent']['counts'][stage] if grid=='landmarks' else cfg['dense_n'][stage]


def tasks(cfg,grid):
    for start in range(0,len(GRID[grid]),STEP):
        for stage in ('null','holdout'):
            size = single.BLOCK[stage]
            n = count(cfg,grid,stage)
            if n%size or n>cfg['parent']['counts'][stage]:
                raise ValueError('Sample count')
            for part in range(n//size):
                for law in LAWS:
                    yield grid,start,law,stage,part


def label(job):
    grid,start,law,stage,part = job
    return f'{grid}/{start:04}/{law}_{stage}_{part:04}.npz'


def check(path,n,m):
    with np.load(path) as pack:
        a,diag = pack['scores'],pack['diagnostics']
    if (a.shape!=(n,m,2) or not np.isfinite(a).all() or a.min()<-1.e-7
            or diag.shape!=(n,3) or not np.isfinite(diag).all() or diag[:,2].max()>=40000):
        raise ValueError(f'Incomplete calibration {path}')
    return a,diag


def read_parent(folder,cfg):
    if json.loads((folder/'manifest.json').read_text())!=cfg['parent']:
        raise ValueError('The no-planet simulations do not match the current sources and inputs')
    real = json.loads((folder/'fit.json').read_text())
    data = {}
    for law in LAWS:
        for stage in ('null','holdout'):
            for part in range(cfg['parent']['counts'][stage]//single.BLOCK[stage]):
                key = stage,law,-1,part
                with np.load(folder/single.filename(key)) as pack:
                    s,p,a = single.check(pack,cfg['parent'],key)
                data[law,stage,part] = (s[:,0].copy(),targeted(s),peak_list(p)[0])
    return real,data


def work(job):
    grid,start,law,stage,part = job
    path = folder/label(job)
    periods = GRID[grid][start:start+STEP]
    n = single.BLOCK[stage]
    if path.exists():
        check(path,n,len(periods))
        return 0
    values,_ = noise(d,law,single.STAGE[stage],part,n)
    null,truth,_ = baseline[law,stage,part]
    try:
        a,diag = spectrum(d,values,null,periods)
    except Exception as exc:
        raise RuntimeError(f'{job}: {exc}') from exc
    if TARGET in periods:
        np.testing.assert_allclose(a[:,periods==TARGET][:,0],truth,atol=1.e-6,rtol=0)
    store_npz(path,scores=a,diagnostics=diag)
    return len(a)*len(periods)


def prepare(variant,root,source):
    global d,folder,baseline
    d = sample(variant)
    cfg = config(d,variant)
    folder = root/variant
    real,baseline = read_parent(source/variant,cfg)
    record(folder/'manifest.json',cfg)
    record(folder/'measured.json',real)
    actual = search(d,d['y'],TARGET)
    np.testing.assert_allclose(targeted(actual[0])[0],real['fixed'],atol=1.e-7,rtol=0)
    np.testing.assert_allclose(peak_list(actual[1])[0],real['peak_gain'],atol=1.e-7,rtol=0)
    nulls = {}
    for law in LAWS:
        for st in ('null','holdout'):
            parts = cfg['parent']['counts'][st]//single.BLOCK[st]
            nulls[law+'_'+st] = np.concatenate([baseline[law,st,i][2] for i in range(parts)])
    for grid,p in GRID.items():
        if grid=='dense' and variant!='joint':
            continue
        arr = []
        for i in range(0,len(p),STEP):
            x,_ = spectrum(d,d['y'],actual[0][0,0],p[i:i+STEP])
            arr.append(x[0])
        nulls[grid] = np.vstack(arr)
    np.testing.assert_allclose(nulls['landmarks'][SPARSE==TARGET][0],real['fixed'],
                               atol=1.e-7,rtol=0)
    store_npz(folder/'reference.npz',**nulls)
    return cfg


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--variants',nargs='+',choices=tuple(MODELS),default=['joint'])
    parser.add_argument('--out',type=Path,default=DIRECTORY)
    parser.add_argument('--parent',type=Path,default=single.ROOT)
    parser.add_argument('--grid',nargs='+',choices=tuple(GRID),default=list(GRID))
    args = parser.parse_args()
    for v in args.variants:
        cfg = prepare(v,args.out,args.parent)
        print(v,'checked all parent no-planet states and measured scores',flush=True)
        with ProcessPoolExecutor(threads(),mp_context=get_context('fork')) as pool:
            for grid in args.grid:
                if v!='joint' and grid=='dense':
                    continue
                start = time.monotonic()
                total = 0
                pending = [pool.submit(work,job) for job in tasks(cfg,grid)]
                try:
                    for i,f in enumerate(as_completed(pending),1):
                        total += f.result()
                        if i%max(50,len(pending)//20)==0 or i==len(pending):
                            dt = max(.001,time.monotonic()-start)
                            print(v,grid,'batches',i,'/',len(pending),'new paired scores',total,
                                  'per second',round(total/dt,1),flush=True)
                except BaseException:
                    for f in pending:
                        f.cancel()
                    raise
    print('Calibration complete')


if __name__=='__main__':
    main()
