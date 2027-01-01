"""Supplementary fixed-mass likelihood-ratio bootstrap, independent of peak height."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import os
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from model import (AMP, BENCH, LL, MODELS, TARGET, VAR, Injection, evaluate, geometry,
                   noise, survey, wave)
from physical_check import (CASES, HIGH, LOW, LAWS, Objective, fit_one, PUBLISH, assess, tsv)

STAGE = 30
BLOCK = 50


def refit(obj,y,start,unconstrained):
    """Return a conservative approximation for one bootstrap likelihood loss.

    Starting the fixed-mass fit at the generating configuration is legitimate
    here. Any missed improvement of its likelihood increases the simulated
    loss, making the tail test more conservative for a given free fit.
    """
    obj.d['y'] = y

    def fun(x):
        return obj.evaluate(x)[:2]

    def feasible(x):
        p = obj.base[:obj.n]+obj.T@x[:obj.n]
        return (np.isfinite(x).all() and (p[:4]>=LOW-1.e-8).all()
                and (p[:4]<=HIGH+1.e-8).all() and (x[obj.n:-3]>=0.).all()
                and abs(x[-1])<=1.+1.e-10)

    f0,_,p,_ = obj.evaluate(start)
    fixed_ll = -f0
    r = minimize(fun,start,jac=True,method='SLSQP',bounds=obj.bounds,
                 constraints=[obj.box],options=dict(maxiter=320,ftol=2.e-8))
    fallback = int(not r.success or not feasible(r.x))
    if feasible(r.x) and r.fun<=f0:
        fixed_ll = -r.fun
        p = obj.evaluate(r.x)[2]
    # The free fit is nested. Give it the same solution as an additional start.
    extra = evaluate(obj.d,p,y=y,design=obj.X,tol=2.e-7)[0]
    free_ll = max(unconstrained[LL],extra[LL])
    if free_ll<fixed_ll-1.e-6:
        raise RuntimeError('Free and forced fits not nested')
    return max(0.,2*(free_ll-fixed_ll)),fallback,int(extra[LL]>unconstrained[LL]+.01)


def batch(job):
    v,h,law,case,part = job
    d,alt,weak,angle,r = fits[v,h]
    obj = Objective(dict(d),h)
    src = d if case=='weak_axis' else alt
    y,signs = noise(src,law,STAGE,part,BLOCK)
    if src is alt:
        y -= obj.X@alt['solution'][AMP]
    if case=='profile_random':
        g = geometry(STAGE,part,BLOCK)
    else:
        g = np.tile(np.r_[weak if case=='weak_axis' else angle,0.],(BLOCK,1))
    values = Injection(src,g,signs,h,TARGET).add(y,BENCH)
    initial = survey(d,values,keep=0)['states'][:,1+h]
    p = src['solution']
    delta = np.linalg.solve(obj.T,p[:obj.n]-obj.base[:obj.n])
    x = np.r_[delta,p[VAR]/obj.sv]
    out = [refit(obj,b,np.r_[x,a[:3]],u) for b,a,u in zip(values,g,initial)]
    return job,np.array(out)


def main():
    global fits
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=PUBLISH)
    parser.add_argument('--count',type=int,default=3000)
    parser.add_argument('--variants',nargs='+',choices=tuple(MODELS),default=list(MODELS))
    args = parser.parse_args()
    if args.count<BLOCK or args.count%BLOCK:
        raise ValueError('Trial count must be a multiple of 50')
    workers = int(os.environ.get('SLURM_CPUS_PER_TASK',1))
    args.out.mkdir(parents=True,exist_ok=True)
    args_fit = [(v,h) for v in args.variants for h in (0,1)]
    with ProcessPoolExecutor(min(workers,len(args_fit)),mp_context=get_context('fork')) as pool:
        fits = dict(pool.map(fit_one,args_fit))
    keys = [(v,h,law,case) for v,h in args_fit for law in LAWS for case in CASES]
    jobs = [(*k,i) for k in keys for i in range(args.count//BLOCK)]
    trials = {k:[] for k in keys}
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:
        for i,(job,data) in enumerate(pool.map(batch,jobs),1):
            trials[job[:-1]].append(data)
            if i%240==0:
                print('Likelihood ratio trials',i*BLOCK,'of',len(jobs)*BLOCK,flush=True)
    rows = []
    for (v,h,law,case),parts in trials.items():
        losses,fail,improved = np.concatenate(parts).T
        ref = fits[v,h][-1]['loss_vs_free']
        k = int((losses>=ref).sum())
        p,up = assess(k,len(losses))
        rows.append(dict(variant=v,host='AB'[h],law=law,case=case,n=len(losses),
                         observed_loss=ref,as_large=k,p_tail=p,upper95=up,
                         median=np.median(losses),q95=np.quantile(losses,.95,method='higher'),
                         q99=np.quantile(losses,.99,method='higher'),
                         optimizer_flags=int(fail.sum()),better_free=int(improved.sum())))
    tsv(args.out/'direct.tsv',rows)
    print('Largest one-sided Monte Carlo upper bound',max(r['upper95'] for r in rows))
    print('Optimizer flags',sum(r['optimizer_flags'] for r in rows))


if __name__=='__main__':
    main()
