"""Inject at raw CCD/exposure times, repeat the full blind search, then test the exact period."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
import os
from pathlib import Path
import time
import traceback
import numpy as np
from foundation import (ARCHIVE, BENCH, GRID, KEEP, LAWS, LL, MODELS, PERIODS, SPARSE,
                        VAR, Injection, fingerprints, geometry, noise, peak_list,
                        record, refit_changes, sample, scale, search, single,
                        store_npz, targeted, threads)

ROOT = ARCHIVE/'simulations'
SOURCES = ('foundation.py','inject_range.py')
# Constant angular spacing around the expected crossings, wider guard points at the ends.
ANGLES = np.array([.09,.145,.185,.215,.245,.275,.305,.335,.37,.41,.45,.50,.56,
                   .62,.68,.74,.80,.86,.92,1.,1.10,1.25,1.50,1.90])
BLOCK = 200
STAGES = {'circular':101,'eccentric':103}
COUNTS = {'landmarks':2000,'dense':800,'alternate':800,'eccentric':800}
METRICS = ('score_A','score_B','blind','period','host','rank','top4')
DIAGNOSTICS = ('n','P_changed','parallax_changed','frame_changed','noise_changed',
               'improved_starts','max_iters','max_improvement','rank8','top4_changed')
VARCHECK = (0,3,8,25,26,27,28,29,30)


def period_id(period):
    ix = int(np.searchsorted(PERIODS,period))
    if ix>=len(PERIODS) or PERIODS[ix]!=period:
        raise ValueError(f'Period {period} was not requested')
    return ix


def config(d,v,layer):
    if layer=='eccentric' and v not in ('joint','combined'):
        raise ValueError('Eccentric sensitivity uses joint and combined')
    return dict(variant=v,parent=single.manifest(v,d),layer=layer,stage=STAGES[layer],
                eccentricity=.5 if layer=='eccentric' else 0.,source=fingerprints(SOURCES),
                block=BLOCK,counts=COUNTS,angles=ANGLES.tolist(),benchmark=BENCH,
                period_d=PERIODS.tolist(),landmarks=SPARSE.tolist(),
                diagnostics=DIAGNOSTICS,columns=METRICS,nuisance=VARCHECK)


def count(v,layer,grid):
    if grid=='dense' and (v!='joint' or layer!='circular'):
        return 0
    tag = 'eccentric' if layer=='eccentric' else ('alternate' if v!='joint' else grid)
    return COUNTS[tag]


def grid_name(period):
    return 'landmarks' if period in SPARSE else 'dense'


def masses(alpha):
    # Always include the project's exact benchmark. Omit a near-duplicate angular trial.
    a = ANGLES[np.abs(ANGLES-alpha*BENCH)>.006]
    return np.sort(np.r_[a/alpha,BENCH])


def path_for(root,job):
    idx,law,h,i = job
    return root/f'{idx:04}'/f'{law}_{"AB"[h]}_{i:03}.npz'


def specs(v,layer,grid,shard=(0,1),begin=0,end=None):
    nn = count(v,layer,grid)
    if nn%BLOCK:
        raise ValueError('Partial injection batch')
    # Interleave periods evenly in each partition. No scheduling choices enter the seed.
    indices = [period_id(p) for p in GRID[grid]][shard[0]::shard[1]]
    for ix in indices:
        for i in range(begin,min(nn//BLOCK,end if end is not None else nn//BLOCK)):
            for law in LAWS:
                for h in range(2):
                    yield ix,law,h,i


def validate(pack,m,n):
    x,b,w = (pack[k] for k in ('trials','audit','nuisance'))
    if (x.shape!=(len(m),n,len(METRICS)) or b.shape!=(len(m),len(DIAGNOSTICS))
            or w.shape!=(len(m),2,len(VARCHECK)) or not np.isfinite(x).all()
            or not np.isfinite(b).all() or not np.isfinite(w).all()
            or not np.array_equal(pack['mass'],m)
            or np.min(x[:,:,:3]) < -1.e-7 or np.min(x[:,:,6]) < -1.e-7
            or np.min(x[:,:,3])<10.-1.e-8 or np.max(x[:,:,3])>400.+1.e-8
            or not np.isin(x[:,:,4],[0.,1.]).all()
            or not np.isin(x[:,:,5],np.arange(1,KEEP+1)).all()
            or (x[:,:,6]>x[:,:,2]+1.e-7).any() or (b[:,0]!=n).any()
            or np.max(b[:,6])>=40000 or np.any(b[:,1:5]>n) or np.any(w[:,:,3:]<0.)):
        raise ValueError('Invalid or incomplete injection results')
    return x,b,w


def survey_block(d,stage,part,law,h,period,mass,n=BLOCK,ecc=0.):
    y,signs = noise(d,law,stage,part,n)
    inj = Injection(d,geometry(stage,part,n),signs,h,period,ecc=ecc)
    k = len(mass)
    values = np.concatenate([inj.add(y,m) for m in mass])
    s,p,a = search(d,values,period)
    score,host,days,rank = peak_list(p)
    top4 = peak_list(p,4)[0]
    if not np.array_equal(a[:,0],host) or not np.array_equal(a[:,1]+1,rank):
        raise ValueError('Peak-list disagreement')
    x = np.column_stack((targeted(s),score,days,host,rank,top4))
    b = np.column_stack((np.ones(len(s)),refit_changes(s,h),a[:,3],a[:,2],
                         np.maximum(np.max(p[:,:,:,3],axis=(1,2)),np.max(s[:,:,33],axis=1)),
                         rank==KEEP,score>top4+1.e-7)).reshape(k,n,-1)
    diag = np.sum(b,axis=1)
    diag[:,6:8] = np.max(b[:,:,6:8],axis=1)
    z = s[:,[0,1+h]][:,:,VARCHECK].copy()
    z[:,:,3:] = np.sqrt(z[:,:,3:])
    w = z.reshape(k,n,2,-1).mean(axis=1)
    pack = dict(trials=x.reshape(k,n,-1),audit=diag,nuisance=w,mass=mass)
    validate(pack,mass,n)
    return pack


def work(job):
    idx,law,h,i = job
    path = path_for(folder,job)
    period = PERIODS[idx]
    m = masses(scale(d['solution'],period)[h])
    if path.exists():
        with np.load(path) as f:
            validate(f,m,BLOCK)
        return 0
    pack = survey_block(d,cfg['stage'],i,law,h,period,m,ecc=cfg['eccentricity'])
    store_npz(path,**pack)
    return len(m)*BLOCK


def dispatch(fn,jobs,tag):
    start = time.monotonic()
    total = 0
    errors = []
    with ProcessPoolExecutor(threads(),mp_context=get_context('fork')) as pool:
        futures = {pool.submit(fn,j):j for j in jobs}
        size = len(futures)
        print(tag,'workers',threads(),'batches',size,flush=True)
        last = start
        for i,f in enumerate(as_completed(futures),1):
            try:
                total += f.result()
            except Exception:
                print('ERROR',tag,futures[f],flush=True)
                traceback.print_exc()
                errors.append(futures[f])
                if len(errors)>20:
                    for y in futures:
                        y.cancel()
                    raise
            now = time.monotonic()
            if i==size or i==1 or now-last>180 or i%max(32,size//20)==0:
                dt = max(now-start,.001)
                print(tag,i,'/',size,'new',total,'seconds',round(dt,1),'per second',
                      round(total/dt,1),'failed',len(errors),flush=True)
                last = now
    if errors:
        raise RuntimeError(f'{tag} incomplete. Rerun after checking {errors}')


def main():
    global folder,d,cfg
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--variants',nargs='+',choices=tuple(MODELS),default=['joint'])
    ap.add_argument('--grids',nargs='+',choices=tuple(GRID),default=list(GRID))
    ap.add_argument('--layer',choices=tuple(STAGES),default='circular')
    ap.add_argument('--shard',type=int,nargs=2,default=(0,1),metavar=('INDEX','SPLITS'))
    ap.add_argument('--begin',type=int,default=0,help='First 200-trial block')
    ap.add_argument('--end',type=int,help='Exclusive block stop')
    ap.add_argument('--out',type=Path,default=ROOT)
    args = ap.parse_args()
    if not 0<=args.shard[0]<args.shard[1] or args.begin<0:
        ap.error('Invalid split or block')
    for v in args.variants:
        d = sample(v)
        cfg = config(d,v,args.layer)
        folder = args.out/args.layer/v
        record(folder/'manifest.json',cfg)
        for grid in args.grids:
            jobs = list(specs(v,args.layer,grid,args.shard,args.begin,args.end))
            if jobs:
                dispatch(work,jobs,f'{v} {args.layer} {grid} {args.shard}')
    print('Injections complete',flush=True)


if __name__=='__main__':
    main()
