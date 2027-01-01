"""Resumable two-filter nulls, injections and independent benchmark validation."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from multiprocessing import get_context
import os
from pathlib import Path
import time
import numpy as np
from model import (BENCH, DIR, KEEP, LL, MODELS, SEED, TARGET, Injection, digest,
                   geometry, initialise, join, noise, observed, survey)

LAWS = ('grouped','mixture')
OMIT = tuple(f'omit{k+1:02}' for k in range(12))
CONFIGS = dict(MODELS,**{v:dict(omit=[i]) for i,v in enumerate(OMIT)})
FILES = ('model.py','joint.cpp','joint.hpp','search.hpp','run.py','../refit/core.hpp',
         '../refit/scan.hpp','../refit/fitter.py','../refit/simulate.py')
GRID = [.03,.05,.06,.07,.08,.09,.10,.11,.12,.13,.14,.15,.16,.17,
        BENCH,.19,.20,.21,.22,.23,.24,.25,.26,.28,.30,.32,.35,.40,.45,.55]
FINE = sorted(GRID+[.085,.095,.105,.115,.125,.135,.145,.155,.165,.185,.27,.29])
# The holdout nulls and validation injections never enter the crossing estimates.
STAGE = {'null':0,'grid':1,'holdout':2,'benchmark':3,'eccentric':4}
BLOCK = {'null':200,'grid':40,'holdout':200,'benchmark':200,'eccentric':200}
ROOT = DIR/'work/production'


def settings(variant):
    if variant in OMIT:
        return dict(null=3000,holdout=1000,benchmark=4000)
    if variant=='joint':
        return dict(null=20000,holdout=5000,benchmark=20000,eccentric=10000,grid=4000)
    cfg = dict(null=8000,holdout=2000,benchmark=10000)
    if variant=='combined':
        cfg.update(eccentric=10000)
    cfg.update(grid=1600)
    return cfg


def manifest(variant,d):
    return dict(variant=variant,config=CONFIGS[variant],seed=SEED,period_d=TARGET,
                benchmark_mj=BENCH,keep=KEEP,stages=STAGE,block=BLOCK,counts=settings(variant),
                masses=[] if variant in OMIT else (FINE if variant=='joint' else GRID),
                inputs=d['sha'],source={f:digest(DIR/f) for f in FILES})


def specs(cfg,kind):
    n = cfg['counts'][kind]
    if n%BLOCK[kind]:
        raise ValueError('Incomplete batches')
    hosts = [-1] if kind in ('null','holdout') else [0,1]
    for part in range(n//BLOCK[kind]):
        for law in LAWS:
            for h in hosts:
                yield (kind,law,h,part)


def filename(job):
    kind,law,h,part = job
    return f'{kind}_{law}_{"ABx"[h]}_{part:04d}.npz'


def samples(cfg,kind):
    return cfg['masses'] if kind=='grid' else ([0.] if kind in ('null','holdout') else [BENCH])


def data_for(d,cfg,job):
    kind,law,h,part = job
    n = BLOCK[kind]
    base,signs = noise(d,law,STAGE[kind],part,n)
    if h<0:
        return base
    g = geometry(STAGE[kind],part,n)
    inj = Injection(d,g,signs,h,TARGET,ecc=.5 if kind=='eccentric' else 0.)
    return np.concatenate([inj.add(base,m) for m in samples(cfg,kind)])


def check(result,cfg,job):
    kind,law,h,part = job
    n = len(samples(cfg,kind))*BLOCK[kind]
    k = 2*KEEP if h<0 and cfg['variant'] not in OMIT else KEEP
    s,p,a = (result[key] for key in ('states','peaks','audit'))
    if (s.shape!=(n,4,34) or p.shape!=(n,2,k,4) or a.shape!=(n,5)
            or not all(np.isfinite(x).all() for x in (s,p,a))
            or (a[:,4]!=2*k).any() or (p[...,2]<-1.e-7).any()
            or (s[:,1:,LL]<s[:,0:1,LL]-1.e-7).any()
            or (s[:,:,25:31]<0.).any()):
        raise ValueError('Incomplete fits: '+filename(job))
    top = p[np.arange(n),a[:,0].astype(int),a[:,1].astype(int),2]
    np.testing.assert_allclose(top,p[...,2].max(axis=(1,2)),rtol=0,atol=1.e-7)
    np.testing.assert_allclose(top,2*(s[:,3,LL]-s[:,0,LL]),rtol=0,atol=1.e-7)
    return s,p,a


def task(job):
    path = folder/filename(job)
    if path.exists():
        with np.load(path) as result:
            check(result,cfg,job)
        return 0
    y = data_for(d,cfg,job)
    keep = 2*KEEP if job[2]<0 and cfg['variant'] not in OMIT else KEEP
    try:
        result = survey(d,y,keep=keep)
        check(result,cfg,job)
    except Exception as exc:
        raise RuntimeError(f'{folder.name}/{path.name}: {exc}') from exc
    tmp = path.with_suffix(f'.{os.getpid()}.tmp')
    with tmp.open('wb') as f:
        np.savez_compressed(f,**result)
    tmp.replace(path)
    return len(y)


def register(folder,name,record):
    text = json.dumps(record,sort_keys=True,indent=2,allow_nan=False)+'\n'
    path = folder/name
    if path.exists() and path.read_text()!=text:
        raise ValueError(f'{path} changed. Use a separate output directory.')
    if not path.exists():
        path.write_text(text)


def main():
    global folder,d,cfg
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=ROOT)
    parser.add_argument('--variants',nargs='+',choices=tuple(CONFIGS)+('visits',),default=['joint'])
    parser.add_argument('--stages',nargs='+',choices=tuple(STAGE))
    args = parser.parse_args()
    variants = [key for v in args.variants for key in (OMIT if v=='visits' else [v])]
    if len(set(variants))!=len(variants):
        raise ValueError('Duplicate configurations')
    workers = int(os.environ.get('SLURM_CPUS_PER_TASK',1))
    print('Workers',workers,flush=True)
    for variant in variants:
        folder = args.out/variant
        folder.mkdir(parents=True,exist_ok=True)
        d = initialise(join(**CONFIGS[variant]))
        cfg = manifest(variant,d)
        register(folder,'manifest.json',cfg)
        o = observed(d)
        register(folder,'fit.json',o)
        print(variant,'measured',o['fixed'],o['peak_gain'],flush=True)
        with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:
            for kind in cfg['counts']:
                if args.stages and kind not in args.stages:
                    continue
                jobs = list(specs(cfg,kind))
                start = time.monotonic()
                done = 0
                futures = [pool.submit(task,job) for job in jobs]
                try:
                    for i,f in enumerate(as_completed(futures),1):
                        done += f.result()
                        if i==len(futures) or i%max(48,len(futures)//5)==0:
                            elapsed = max(time.monotonic()-start,1.e-6)
                            print(variant,kind,i,'/',len(futures),'new',done,
                                  'seconds',round(elapsed,1),'per second',round(done/elapsed,1),
                                  flush=True)
                except BaseException:
                    for f in futures:
                        f.cancel()
                    raise
    print('Completed',*variants,flush=True)


if __name__=='__main__':
    main()
