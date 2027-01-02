"""Measure out-of-sample power, coverage and the sensitivity to interpolation in frequency."""
import argparse
import json
import os
import numpy as np
from foundation import (ARCHIVE, BENCH, GRID, LAWS, MODELS, PERIODS, SPARSE, cp_upper,
                        encode, fingerprints, geometry, record, sample, wilson)
import collect_range as estimates
import inject_range as sim
import challenge as ch
import curves

ROOT = ARCHIVE/'checks'
TESTS = ('target','blind','recovery')


def folder(v,layer,mid):
    return ROOT/('midpoint' if mid else layer)/v


def file(v,layer,mid,idx):
    return folder(v,layer,mid)/f'{idx:04}.json'


def report(key,p,points,x,a,mid,h,span,t,b):
    n = x.shape[1]
    names = list(points)
    row = dict(**key,n=n)
    if mid:
        row['right_d'] = PERIODS[key['id']+1]
        row['mid_d'] = p
    flags,scores = curves.flagsets(x,h,p,span,t[0],b[0])
    for test in TESTS:
        if test=='target' and mid:
            continue
        label = test+'95'
        field = 'recovered' if test=='recovery' else test+'_over'
        m,z,lo,hi = ('',)*4
        if label in names:
            m = points[label]
            z = int(flags[field][names.index(label)].sum())
            lo,hi = wilson(z,n)
        row.update({label:m,test+'_pass':z,test+'_lo':lo,test+'_hi':hi})
    row['guard'] = points.get('guard','')
    for test in ('target','blind'):
        if test=='target' and mid:
            continue
        val = ''
        if 'guard' in names:
            val = int(flags[test+'_guard_weak'][names.index('guard')].sum())
        row[test+'_guard_weak'] = val
    row.update(total=int(a[:,0].sum()),P_changed=int(a[:,1].sum()),
               frame_changed=int(a[:,3].sum()),noise_changed=int(a[:,4].sum()),
               max_iters=int(a[:,6].max()),top4_changed=int(a[:,-1].sum()))
    return row,flags,scores


def benchmark(key,points,flags,scores,m,training,t,b):
    j = list(points).index('benchmark')
    n = len(scores['target'][j])
    out = dict(**key,mass_mj=BENCH,n=n)
    for test,cal in [('target',t),('blind',b)]:
        weak = n-int(flags[test+'_over'][j].sum())
        sorted_scores = np.sort(training[test],axis=1)
        limit = curves.invert(m,sorted_scores,scores[test][j],cal[0]['floor'])
        under = int((limit<BENCH-1.e-12).sum())
        lo,hi = wilson(n-under,n)
        out.update({test+'_weak':weak,test+'_p':(weak+1)/(n+1),test+'_upper':cp_upper(weak,n),
                    test+'_false_exclusions':under,test+'_coverage':1-under/n,
                    test+'_lo':lo,test+'_hi':hi})
    for name in ('target_detect','blind_detect','wrong_host','alias','recovered'):
        out[name] = int(flags[name][j].sum())
    return out


def orientation(key,v,layer,idx,points,flags):
    n = ch.count(v,layer,idx,False)
    st = ch.stage(v,layer,idx,False)
    angles = np.vstack([geometry(st,i,sim.BLOCK) for i in range(n//sim.BLOCK)])
    ci = np.abs(angles[:,2])
    rows = []
    for test in ['benchmark','guard','recovery95']:
        if test not in points:
            continue
        j = list(points).index(test)
        for k in range(4):
            group = (ci>=.25*k)&(ci<.25*(k+1) if k<3 else ci<=1.)
            rows.append(dict(**key,test=test,mass_mj=points[test],abs_cosi_min=.25*k,
                             n=int(group.sum()),**{f:int(flags[f][j,group].sum()) for f in
                             ('target_over','blind_over','blind_detect','recovered')}))
    return rows


def summarise(idx):
    path = file(v,layer,mid,idx)
    if path.exists():
        if len(json.loads(path.read_text()))!=4:
            raise ValueError('Incomplete validation')
        return 0
    entries = []
    total = 0
    for law in LAWS:
        t,b = curves.calibration(v,idx,law),curves.calibration(v,-1,law)
        for h in range(2):
            key = curves.cell(v,layer,idx,law,h)
            p,points,x,audit = ch.gather(v,layer,mid,idx,law,h)
            row,flags,scores = report(key,p,points,x,audit,mid,h,d['span'],t,b)
            total += row['total']
            if mid:
                # Only blind quantities have a calibrated reference at a midpoint.
                entries.append(dict(midpoints=row))
                continue
            m,_,train,_,_ = curves.load_training(d,v,layer,idx,law,h)
            _,training = curves.flagsets(train,h,p,d['span'],t[0],b[0])
            test = benchmark(key,points,flags,scores,m,training,t,b)
            groups = orientation(key,v,layer,idx,points,flags) if p in SPARSE else []
            entries.append(dict(validation=row,benchmark=test,orientation=groups))
            if p in SPARSE:
                print(v,layer,p,law,'AB'[h],row['n'],
                      [row[k+'_pass'] for k in TESTS],
                      [row[k+'_guard_weak'] for k in TESTS[:2]],
                      [round(test[k+'_coverage'],4) for k in TESTS[:2]],flush=True)
    tmp = path.with_suffix(f'.{os.getpid()}.tmp')
    tmp.write_text(encode(path,entries))
    tmp.replace(path)
    return total


def main():
    global d,v,layer,mid
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--variants',nargs='+',choices=tuple(MODELS),default=list(MODELS))
    ap.add_argument('--layers',nargs='+',choices=tuple(sim.STAGES),default=list(sim.STAGES))
    ap.add_argument('--grids',nargs='+',choices=tuple(GRID),default=list(GRID))
    ap.add_argument('--shard',type=int,nargs=2,default=(0,1))
    ap.add_argument('--ids',type=int,nargs='+')
    ap.add_argument('--midpoint',action='store_true')
    args = ap.parse_args()
    mid = args.midpoint
    for layer,v in estimates.STUDIES:
        if v not in args.variants or layer not in args.layers:
            continue
        if mid and (v!='joint' or layer!='circular'):
            continue
        ids = [sim.period_id(p) for grid in args.grids if sim.count(v,layer,grid)
               for p in GRID[grid][args.shard[0]::args.shard[1]]
               if args.ids is None or sim.period_id(p) in args.ids]
        if mid:
            ids = [idx for idx in ids if idx<len(PERIODS)-1]
        if ids:
            d = sample(v)
            spec = ch.setup(v,layer,mid,d)
            if spec!=json.loads((ch.folder(v,layer,mid)/'manifest.json').read_text()):
                raise ValueError('Changed validation configuration')
            record(folder(v,layer,mid)/'manifest.json',
                   dict(challenge=spec,source=fingerprints(['assess.py'])))
            sim.dispatch(summarise,ids,f'assess {layer} {v} mid={mid}')
    print('Assessments complete')


if __name__=='__main__':
    main()
