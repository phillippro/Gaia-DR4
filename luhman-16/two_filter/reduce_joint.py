"""Recount all trials, invert matched mass grids and calibrate the benchmark."""
import argparse
import json
from pathlib import Path
import os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import beta
from model import (BENCH, DIR, KEEP, LL, MODELS, NAMES, SIGMAS, TARGET, VAR, geometry, groups,
                   initialise, join, observed)
from run import (BLOCK,CONFIGS,LAWS,OMIT,ROOT,STAGE,check,filename,manifest,samples,specs)
from reduce import MIN_POWER, crossing, threshold, tsv, wilson

PUBLISH = DIR/'work/publish'
STATS = ('target','blind','A','B')


def assess(k,n):
    """Finite-simulation rank and one-sided exact binomial upper bound."""
    return (1+k)/(1+n),float(beta.ppf(.95,k+1,n-k)) if k<n else 1.


def best(p,keep):
    x = p[:,:,:keep,2]
    n,_,k = x.shape
    h,i = np.divmod(x.reshape(n,-1).argmax(axis=1),k)
    r = p[np.arange(n),h,i]
    return h,i+1,r[:,0],r[:,2]


def load(folder,cfg,kind,law,h):
    n = cfg['counts'][kind]
    m = len(samples(cfg,kind))
    parts = []
    for part in range(n//BLOCK[kind]):
        job = kind,law,h,part
        with np.load(folder/filename(job)) as z:
            s,p,a = check(z,cfg,job)
        wh,rank,wd,blind = best(p,KEEP)
        A,B = (2*(s[:,1:3,LL]-s[:,0:1,LL])).T
        out = dict(A=A,B=B,target=np.maximum(A,B),blind=blind,wh=wh,wd=wd,rank=rank,
                   top4=best(p,4)[-1],expanded=2*(s[:,3,LL]-s[:,0,LL]),
                   max_it=a[:,2],better=a[:,3],fits=a[:,4]+3,
                   time_changed=abs(s[:,0,0]-s[:,1+h if h>=0 else 3,0])>1.e-7,
                   var_changed=np.max(abs(s[:,0,VAR]-s[:,1+h if h>=0 else 3,VAR]),axis=1)>1.e-8)
        if kind=='null' and cfg['variant'] in MODELS:
            for i,name in enumerate(NAMES[:21 if cfg['config'].get('drift') else 17]):
                out['binary_'+name] = s[:,0,i]
            for i,name in enumerate(SIGMAS):
                out['sigma_'+name] = np.sqrt(s[:,0,25+i])
            out['offset_diff_E'] = s[:,0,15]-s[:,0,13]
            out['offset_diff_N'] = s[:,0,16]-s[:,0,14]
        if kind=='benchmark':
            for tag,col in [('null',0),('target',1+h)]:
                for j,name in enumerate(SIGMAS):
                    out[tag+'_'+name] = np.sqrt(s[:,col,25+j])
                out[tag+'_period'] = s[:,col,0]
                out[tag+'_plx'] = s[:,col,8]
        parts.append(out)
    out = {k:np.concatenate([p[k].reshape(m,-1) for p in parts],axis=1) for k in parts[0]}
    if any(z.shape!=(m,n) for z in out.values()):
        raise ValueError('Incomplete trials')
    if kind!='grid':
        out = {k:v[0] for k,v in out.items()}
    return out


def audit(key,kind,z):
    return dict(**key,stage=kind,draws=z['A'].size,profiled_models=int(z['fits'].sum()),
                max_iterations=int(z['max_it'].max()),second_start_better=int(z['better'].sum()),
                max_rank=int(z['rank'].max()),change_top4=int((z['blind']-z['top4']>1.e-7).sum()),
                change_expanded=int((z['expanded']-z['blind']>1.e-7).sum()),
                max_expanded_gain=max(0.,float((z['expanded']-z['blind']).max())),
                period_changed=int(z['time_changed'].sum()),noise_changed=int(z['var_changed'].sum()))


def calibrate(key,o,z,held,reps):
    obs = dict(A=o['fixed'][0],B=o['fixed'][1],target=max(o['fixed']),blind=o['peak_gain'])
    result,rows = {},[]
    for index,name in enumerate(STATS):
        x = z[name]
        f,fb = threshold(x,reps,101+index,MIN_POWER)
        q,qb = threshold(x,reps,201+index)
        ref = max(f,obs[name])
        result[name] = dict(obs=obs[name],threshold=q,qb=qb,ref=ref,rb=np.maximum(fb,obs[name]),
                            floor=f,fb=fb)
        k = int((x>=obs[name]).sum())
        a = int((held[name]>q).sum())
        lo,hi = wilson(a,len(held[name]))
        rows.append(dict(**key,test=name,observed=obs[name],n=len(x),above=k,
                         null_tail=(1+k)/(1+len(x)),floor=f,
                         floor_lo=np.quantile(fb,.025),floor_hi=np.quantile(fb,.975),
                         reference=ref,cut99=q,cut99_lo=np.quantile(qb,.025),
                         cut99_hi=np.quantile(qb,.975),holdout=len(held[name]),alarms=a,
                         false_rate=a/len(held[name]),false_lo=lo,false_hi=hi,
                         cut99_top4=np.quantile(z['top4'],.99,method='higher') if name=='blind' else '',
                         cut99_expanded=np.quantile(z['expanded'],.99,method='higher') if name=='blind' else ''))
    return result,rows


def flags(z,cal,h,span):
    significant = z['blind']>cal['blind']['threshold']
    correct_host = z['wh']==h
    correct_freq = abs(1./z['wd']-1./TARGET)<.5/span
    return dict(target_detect=z['target']>cal['target']['threshold'],
                host_detect=z['AB'[h]]>cal['target']['threshold'],
                blind_detect=significant,wrong_host=significant&~correct_host,
                alias=significant&correct_host&~correct_freq,
                recovered=significant&correct_host&correct_freq)


def benchmark(key,kind,z,cal,h,span):
    n = len(z['blind'])
    f = flags(z,cal,h,span)
    ecc = .5 if kind=='eccentric' else 0.
    rows = []
    for test in ('target','blind','AB'[h]):
        ref = cal[test]['ref']
        x = z[test]
        k = int((x<=ref).sum())
        p,up = assess(k,n)
        raw = int((x<=cal[test]['obs']).sum())
        # A diagnostic using the upper endpoint of the floor's resampling interval.
        ref_high = max(ref,np.quantile(cal[test]['fb'],.975))
        k_high = int((x<=ref_high).sum())
        rows.append(dict(**key,ecc=ecc,test=test,mass_mj=BENCH,n=n,raw_weak=raw,reference=ref,
                         weak=k,weak_rate=k/n,p_weak=p,upper95=up,passes=int(up<.05),
                         upper95_high_floor=assess(k_high,n)[1],
                         **{name:int(val.sum()) for name,val in f.items()}))
    return rows


def orientations(key,kind,z,cal,h,span):
    n = len(z['blind'])
    g = np.concatenate([geometry(STAGE[kind],p,BLOCK[kind]) for p in range(n//BLOCK[kind])])
    phase,node,ci,_ = g.T
    tests = dict(target_weak=z['target']<=cal['target']['ref'],
                 blind_weak=z['blind']<=cal['blind']['ref'],
                 recovered=flags(z,cal,h,span)['recovered'])
    rows = []
    for name,x,edges in [('abs_cosi',abs(ci),np.linspace(0.,1.,5)),
                         ('phase_deg',np.degrees(phase),np.arange(0,361,45)),
                         ('node_deg',np.degrees(node)%180,np.arange(0,181,30))]:
        for lo,hi in zip(edges,edges[1:]):
            mask = (x>=lo)&(x<hi)
            rows.append(dict(**key,ecc=.5 if kind=='eccentric' else 0.,parameter=name,
                             lower=lo,upper=hi,n=int(mask.sum()),
                             **{k:int(a[mask].sum()) for k,a in tests.items()}))
    return rows


def nuisance(key,z):
    rows = []
    for tag in ('null','target'):
        for name in ('period','plx')+SIGMAS:
            x = z[tag+'_'+name]
            q = np.quantile(x,[.16,.5,.84])
            rows.append(dict(**key,fit=tag,parameter=name,n=len(x),p16=q[0],p50=q[1],p84=q[2],
                             zero=int((x<1.e-8).sum())))
    return rows


def inversion(m,x,values,floor):
    # x is the sorted set of draws for every mass. Ties count as weak.
    ref = np.maximum(values,floor)
    passing = np.stack([1.-np.searchsorted(a,ref,side='right')/len(a) for a in x],axis=1)
    return crossing(m,passing,.95)


def finite(v):
    return v if np.isfinite(v) else ''


def validation(key,test,m,x,bench,held,floor):
    grid = np.sort(x,axis=1)
    measured = inversion(m,grid,bench[test],floor)
    expected = inversion(m,grid,held[test],floor)
    k = int((measured<BENCH-1.e-12).sum())
    n = len(measured)
    lo,hi = wilson(n-k,n)
    q = np.quantile(expected,[.025,.16,.50,.84,.975],method='nearest')
    return dict(**key,test=test,n=n,false_exclusions=k,coverage=1-k/n,
                coverage_lo=lo,coverage_hi=hi,n_null=len(expected),
                expected_exclusions=int((expected<BENCH-1.e-12).sum()),
                expected_below=int(np.isneginf(expected).sum()),
                expected_above=int(np.isposinf(expected).sum()),
                **{f'expected_{name}':finite(x) for name,x in zip(('025','16','50','84','975'),q)})


def curves(key,mass,z,cal,h,span,bench,held,reps):
    m = np.asarray(mass)
    n = z['blind'].shape[1]
    host = 'AB'[h]
    f = flags(z,cal,h,span)
    where = (z['wh']==h)&(abs(1./z['wd']-1./TARGET)<.5/span)
    # Use a common trial index across the entire mass grid in each resample.
    plans = {}
    validation_rows = []
    for test in ['target','blind',host]:
        x = z[test]
        plans[test] = (x,cal[test]['ref'],cal[test]['rb'])
        validation_rows.append(validation(key,test,m,x,bench,held,cal[test]['floor']))
    plans['target_detect'] = z['target'],cal['target']['threshold'],cal['target']['qb']
    plans['recovered'] = np.where(where,z['blind'],-1.),cal['blind']['threshold'],cal['blind']['qb']
    rows = []
    for i,value in enumerate(mass):
        counts = {k:int((x[i]>cut).sum()) for k,(x,cut,_) in plans.items()}
        rows.append(dict(**key,mass_mj=value,n=n,target_over=counts['target'],
                         blind_over=counts['blind'],host_over=counts[host],
                         **{k:int(v[i].sum()) for k,v in f.items()}))
    limits = []
    for name,(x,cut,boot) in plans.items():
        rng = np.random.default_rng(1620270121)
        point = crossing(m,(x>cut).mean(axis=1),.95)[0]
        vals = np.empty(reps)
        for start in range(0,reps,20):
            end = min(start+20,reps)
            idx = rng.integers(n,size=(end-start,n))
            p = (x[:,idx]>boot[None,start:end,None]).mean(axis=2).T
            vals[start:end] = crossing(m,p,.95)
        lo,hi = np.quantile(vals,[.025,.975],method='nearest')
        limits.append(dict(**key,test=name,reference=cut,n=n,reps=reps,limit_mj=finite(point),
                           low_mj=finite(lo),high_mj=finite(hi),
                           below=int(np.isneginf(vals).sum()),above=int(np.isposinf(vals).sum())))
    return rows,limits,validation_rows


def one_variant(task):
    root,variant,reps,fast = task
    folder = root/variant
    cfg = json.loads((folder/'manifest.json').read_text())
    o = json.loads((folder/'fit.json').read_text())
    d = initialise(join(**CONFIGS[variant]))
    if cfg!=manifest(variant,d) or o!=observed(d):
        raise ValueError(f'Manifest or solution changed for {variant}')
    o['gaia_sequences'] = len(np.unique(groups(d,True)[:d['ng']]))
    o['n_pairs'] = int(np.sum(d['peer'][:d['ng']]!=np.arange(d['ng']))//2)
    o['n_ccd'] = int(np.sum(d['raw'][:,0]<d['ng']))
    o['n_exposures'] = 3*len(d['visits'])
    o['maximum_days_between_filters'] = float(np.max(abs(d['rows'][d['ng']::4,2]-
                                                        d['rows'][d['ng']+2::4,2]))*365.25)
    for k in ('n_raw','hst_inliers'):
        o.pop(k)
    tables = {name:[] for name in ['calibration','benchmark','orientation','audit','sampling',
                                  'nuisance','recovery','limits','coverage']}
    for law in LAWS:
        pair = dict(variant=variant,law=law)
        null,held = (load(folder,cfg,kind,law,-1) for kind in ('null','holdout'))
        for kind,z in [('null',null),('holdout',held)]:
            tables['audit'].append(audit(dict(**pair,host='-'),kind,z))
        cal,rows = calibrate(pair,o,null,held,reps)
        tables['calibration'].extend(rows)
        if variant in MODELS:
            pars = o['null']['parameters']
            truth = {'binary_'+k:v for k,v in pars.items()}
            truth.update({'sigma_'+k:v for k,v in o['null']['noise_mas'].items()})
            truth.update(offset_diff_E=pars['F606W_e']-pars['F814W_e'],
                         offset_diff_N=pars['F606W_n']-pars['F814W_n'])
            for name,value in truth.items():
                x = null[name]
                q = np.quantile(x,[.025,.16,.50,.84,.975])
                tables['sampling'].append(dict(**pair,parameter=name,estimate=value,n=len(x),
                     p025=q[0],p16=q[1],p50=q[2],p84=q[3],p975=q[4],
                     zero=int((abs(x)<1.e-8).sum())))
        for h in (0,1):
            key = dict(**pair,host='AB'[h])
            for kind in ('benchmark','eccentric'):
                if kind not in cfg['counts']:
                    continue
                a = load(folder,cfg,kind,law,h)
                tables['audit'].append(audit(key,kind,a))
                b = benchmark(key,kind,a,cal,h,o['span_days'])
                tables['benchmark'].extend(b)
                if variant in MODELS:
                    tables['orientation'].extend(orientations(key,kind,a,cal,h,o['span_days']))
                if kind=='benchmark':
                    bench = a
                    tables['nuisance'].extend(nuisance(key,a))
                    print(variant,law,'AB'[h],'weak upper95',*(round(x['upper95'],5) for x in b[:2]),
                          'blind recovery',b[0]['recovered']/b[0]['n'],flush=True)
            if 'grid' in cfg['counts'] and not fast:
                z = load(folder,cfg,'grid',law,h)
                tables['audit'].append(audit(key,'grid',z))
                rec,limits,coverage = curves(key,cfg['masses'],z,cal,h,o['span_days'],
                                             bench,held,reps)
                tables['recovery'].extend(rec)
                tables['limits'].extend(limits)
                tables['coverage'].extend(coverage)
    return variant,cfg,o,tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--out',type=Path,default=PUBLISH)
    parser.add_argument('--variants',nargs='+',choices=tuple(CONFIGS),default=list(CONFIGS))
    parser.add_argument('--bootstrap',type=int,default=2000)
    parser.add_argument('--no-grid',action='store_true')
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    workers = min(int(os.environ.get('SLURM_CPUS_PER_TASK',1)),len(args.variants))
    tasks = [(args.root,v,args.bootstrap,args.no_grid) for v in args.variants]
    tables = {}
    doc = dict(target_d=TARGET,mass_mj=BENCH,min_power=MIN_POWER,
               bootstrap=args.bootstrap,configs={},fits={})
    with ProcessPoolExecutor(workers) as pool:
        for variant,cfg,o,rows in pool.map(one_variant,tasks):
            doc['configs'][variant] = cfg
            doc['fits'][variant] = o
            for name,items in rows.items():
                tables.setdefault(name,[]).extend(items)
    doc['injections'] = sum(x['draws'] for x in tables['audit'] if x['host']!='-')
    doc['nulls'] = sum(x['draws'] for x in tables['audit'] if x['host']=='-')
    doc['profiles'] = sum(x['profiled_models'] for x in tables['audit'])
    for name,rows in tables.items():
        tsv(args.out/(name+'.tsv'),rows)
    (args.out/'summary.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    print('Injections',doc['injections'],'nulls',doc['nulls'],'profiles',doc['profiles'])


if __name__=='__main__':
    main()
