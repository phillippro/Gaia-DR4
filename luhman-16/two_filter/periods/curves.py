"""Reduce matched full-search trials to pointwise limits, intervals and grid guards."""
from functools import lru_cache
import json
import numpy as np

from foundation import (BENCH, KEEP, LAWS, NAMES, PERIODS, SPARSE, TARGET, YEAR,
                        crossing, scale, wilson)
import inject_range as sim
import references as ref


MAIN = ('target95','blind95','recovery95')
EXTRA = ('recovery50','recovery90','detection95','target_detect95')
Q = ('025','16','50','84','975')
BOOT_SEED = 1620270209


def cell(v,layer,idx,law,h):
    return dict(variant=v,ecc=.5 if layer=='eccentric' else 0.,id=idx,period_d=PERIODS[idx],
                law=law,host='AB'[h])


def value(x):
    return float(x) if np.isfinite(x) else ''


def status(x):
    if np.isfinite(x):
        return 'ok'
    return 'below' if x<0 else 'above'


def load_training(d,v,layer,idx,law,h):
    grid = sim.grid_name(PERIODS[idx])
    n = sim.count(v,layer,grid)
    if not n:
        raise ValueError('Unplanned variant')
    alpha = scale(d['solution'],PERIODS[idx])[h]
    mass = sim.masses(alpha)
    x,b,w = [],[],[]
    root = sim.ROOT/layer/v
    for i in range(n//sim.BLOCK):
        with np.load(sim.path_for(root,(idx,law,h,i))) as f:
            a,diag,z = sim.validate(f,mass,sim.BLOCK)
        x.append(a)
        b.append(diag)
        w.append(z)
    diag = np.sum(b,axis=0)
    diag[:,6:8] = np.max(b,axis=0)[:,6:8]
    return mass,alpha,np.concatenate(x,axis=1),diag,np.mean(w,axis=0)


@lru_cache(12)
def calibration(v,idx,law):
    return ref.reference(v,idx,law)


def flagsets(x,h,period,span,t,b):
    # The ordering of the two host scores is independent of the injected host.
    target = x[...,:2].max(axis=-1)
    blind,days,wh = (x[...,k] for k in (2,3,4))
    host = wh==h
    freq = np.abs(1./days-1./period)<.5/span
    detected = blind>b['cut99']
    valid = host&freq
    flags = dict(target_over=target>t['reference'],blind_over=blind>b['reference'],
                 target_guard_weak=target<=t['guard_ref'],blind_guard_weak=blind<=b['guard_ref'],
                 target_detect=target>t['cut99'],blind_detect=detected,wrong_host=detected&~host,
                 alias=detected&host&~freq,recovered=detected&valid)
    if not np.array_equal(detected,flags['wrong_host']|flags['alias']|flags['recovered']):
        raise ValueError('Blind outcome partition')
    scores = dict(target=target,blind=blind,recovery=np.where(valid,blind,-1.))
    return flags,scores


def invert(m,sorted_scores,new,floor):
    # A new observation with a lower-than-typical statistic receives the same power floor.
    cut = np.maximum(new,floor)
    n = sorted_scores.shape[1]
    k = np.column_stack([np.searchsorted(x,cut,side='right') for x in sorted_scores])
    return crossing(m,(n-k)/n,.95)


def stable_index(fail):
    # First tested mass above all failures. Treat an entirely passing grid as left-censored.
    return 1+int(max(np.flatnonzero(fail),default=-1))


def point_limits(mass,flags):
    plans = dict(target95=('target_over',.95),blind95=('blind_over',.95),
                 recovery95=('recovered',.95),recovery90=('recovered',.90),
                 recovery50=('recovered',.50),detection95=('blind_detect',.95),
                 target_detect95=('target_detect',.95))
    result = {}
    for name,(k,level) in plans.items():
        val = crossing(mass,flags[k].mean(axis=1),level)[0]
        result[name] = value(val)
        result[name+'_status'] = status(val)
    n = flags['recovered'].shape[1]
    result['guard_k'] = ref.largest_weak(n)
    for test in ('target','blind'):
        weak = flags[test+'_guard_weak'].sum(axis=1)
        first = stable_index(weak>result['guard_k'])
        result[test+'_guard'] = mass[first] if first<len(mass) else ''
        result[test+'_guard_index'] = first
    return result


def intervals(mass,scores,cuts,reps):
    # Common index across all masses, observations and tests of one resample.
    # With a fixed reference this is simply resampling the indicator matrix.
    n = scores['target'].shape[1]
    out = {}
    for test,x in scores.items():
        thresholds = cuts[test]
        rng = np.random.default_rng(BOOT_SEED)
        vals = np.empty(reps)
        for i in range(0,reps,32):
            end = min(reps,i+32)
            draw = rng.integers(n,size=(end-i,n))
            frac = (x[:,draw]>thresholds[None,i:end,None]).mean(axis=2).T
            vals[i:end] = crossing(mass,frac,.95)
        low,high = np.quantile(vals,[.025,.975],method='nearest')
        out.update({test+'95_lo':value(low),test+'95_hi':value(high),
                    test+'95_below':int(np.isneginf(vals).sum()),
                    test+'95_above':int(np.isposinf(vals).sum())})
    return out


def expected(key,mass,scores,t,b):
    row = dict(key)
    for name,cal in [('target',t),('blind',b)]:
        z = np.sort(scores[name],axis=1)
        ue = invert(mass,z,cal[3],cal[0]['floor'])
        q = np.quantile(ue,[.025,.16,.5,.84,.975],method='nearest')
        row.update({name+'_n':len(ue),name+'_below':int(np.isneginf(ue).sum()),
                    name+'_above':int(np.isposinf(ue).sum()),
                    name+'_excludes_benchmark':int((ue<BENCH-1.e-12).sum()),
                    **{name+'_'+k:value(x) for k,x in zip(Q,q)}})
    return row


def refit_report(key,diag,w,mass):
    counts = diag.sum(axis=0)
    counts[6:8] = diag[:,6:8].max(axis=0)
    row = dict(key)
    row.update({k:float(x) if j==7 else int(x) for j,(k,x)
                in enumerate(zip(sim.DIAGNOSTICS,counts))})
    row['hypotheses'] = row['n']*(2*KEEP+3)
    nrow = dict(key)
    for part,names in enumerate(('null','signal')):
        for k,x in zip(NAMES,w[mass==BENCH,part][0]):
            nrow[names+'_'+k] = x
    return row,nrow


def summarise(d,v,layer,job,do_boot=True):
    idx,law,h = job
    period = PERIODS[idx]
    m,alpha,x,diag,w = load_training(d,v,layer,*job)
    t,b = calibration(v,idx,law),calibration(v,-1,law)
    flags,scores = flagsets(x,h,period,d['span'],t[0],b[0])
    vals = point_limits(m,flags)
    if not do_boot:
        return m,x,vals,t,b,scores
    k = cell(v,layer,*job)
    n = x.shape[1]
    reps = ref.REPS if period in SPARSE else ref.REPS//2
    cuts = dict(target=t[1],blind=b[1],recovery=b[2])
    intervals95 = intervals(m,scores,cuts,reps)
    from fitter import masses
    side = masses(d['solution'])[h]
    au = ((period/YEAR)**2*side/1047.35)**(1./3.)
    np.testing.assert_allclose(alpha,d['solution'][8]*au/side,rtol=1.e-10)
    lim = dict(**k,n=n,per_mj_mas=alpha,axis_au=au,grid_min=m[0],grid_max=m[-1],
               levels=len(m),target_ref=t[0]['reference'],blind_ref=b[0]['reference'],
               cut99=b[0]['cut99'],reps=reps,**vals,**intervals95)
    rows = [dict(**k,mass_mj=val,n=n,**{key:int(a[i].sum()) for key,a in flags.items()})
            for i,val in enumerate(m)]
    audit,params = refit_report(k,diag,w,m)
    return dict(limits=lim,curves=rows,audit=audit,nuisance=params,
                expected=expected(k,m,scores,t,b))
