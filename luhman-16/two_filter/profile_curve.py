"""Trace the physical circular-orbit likelihood at the specified period."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from multiprocessing import get_context
import os
from pathlib import Path
import numpy as np
from model import AMP, BENCH, LL, MODELS, TARGET, initialise, join, scale, survey
from physical_check import Objective, PUBLISH, orientation, physical, proposal, tsv

GRID = sorted([j/100 for j in range(1,23)]+[BENCH])


@lru_cache(None)
def base(variant,h):
    d = initialise(join(**MODELS[variant]))
    free = survey(d,d['y'],keep=0)['states'][0,1+h]
    a = free[AMP].reshape(2,2)
    u,s,vt = np.linalg.svd(a)
    g = np.array([np.arctan2(-vt[0,1],vt[0,0]),np.arctan2(u[1,0],u[0,0]),
                  np.linalg.det(a)/s[0]**2])
    np.testing.assert_allclose(s[0]*orientation(g)[0],free[AMP],atol=1.e-10)
    mass = s[0]/scale(free,TARGET)[h]
    # Confirm that the free four-coefficient orbit is represented by the
    # physical parameterization at its implied mass.
    obj = Objective(d,h)
    obj.X *= mass/BENCH
    x = np.r_[np.linalg.solve(obj.T,free[:obj.n]-obj.base[:obj.n]),
              free[25:31]/obj.sv,g]
    np.testing.assert_allclose(-obj.evaluate(x)[0],free[LL],atol=2.e-7,rtol=0)
    (_,weak),(_,initial),_ = proposal(d,h)
    return d,free,mass,g,weak,initial


def curve(task):
    variant,h,value = task
    d,free,implied,angle,weak,initial = base(variant,h)
    obj = Objective(d,h)
    # Multiplying the design changes both the amplitude and its derivatives
    # by the required mass ratio. The reported LL uses this scaled design.
    obj.X *= value/BENCH
    seeds = [weak,initial,angle]+[np.array([k*np.pi/6,j*np.pi/4,c])
                    for k in range(6) for j in range(8) for c in (-.55,0.,.55)]
    try:
        _,p,_,n,nbest,_,_ = obj.optimum(seeds)
    except ValueError as exc:
        if 'not replicated' not in str(exc):
            raise
        rng = np.random.default_rng(162711)
        extra = rng.uniform([0.,0.,-1.],[np.pi,2*np.pi,1.],size=(128,3))
        _,p,_,n,nbest,_,_ = obj.optimum(seeds+list(extra))
    loss = 2*(free[LL]-p[LL])
    if loss < -1.e-4:
        raise ValueError(f'Physical fit above the free optimum {variant} {h} {value}')
    return dict(variant=variant,host='AB'[h],mass_mj=value,free_mj=implied,
                angular_mas=physical(p,h)[0]*value/BENCH,loss_vs_free=loss,
                delta_2ll_vs_null=2*(p[LL]-d['solution'][LL]),converged=n,matching=nbest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=PUBLISH)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    jobs = [(v,h,m) for v in MODELS for h in (0,1) for m in GRID]
    workers = int(os.environ.get('SLURM_CPUS_PER_TASK',1))
    result = []
    # Run the most difficult control first.
    jobs.sort(key=lambda t:(t[:2]!=('clean',1),t[0],t[1],t[2]))
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:
        for i,r in enumerate(pool.map(curve,jobs),1):
            result.append(r)
            if i%len(GRID)==0:
                print(r['variant'],r['host'],'complete',i,'of',len(jobs),flush=True)
    result.sort(key=lambda row:(row['variant'],row['host'],row['mass_mj']))
    tsv(args.out/'profile.tsv',result)


if __name__=='__main__':
    main()
