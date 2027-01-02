"""Paired sensitivity to additional fit starts and their own blind shortlists."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from multiprocessing import get_context
import numpy as np
from foundation import (ARCHIVE, KEEP, LAWS, LL, MIN_POWER, PUB, SPARSE, TARGET, VAR, Injection,
                        fingerprints, geometry, noise, peak_list, record, sample, search,
                        spectrum, store_npz, threads, tsv)

ROOT = ARCHIVE/'restart'
VARIANTS = ('joint','combined','clean')
AMPLITUDES = (.245,.41,.80)
N = 200
N_NULL = 2000
STAGE_NULL = 171
STAGE_SIGNAL = 172


@lru_cache(None)
def pair(v):
    d = sample(v)
    other = dict(d,starts=np.tile(d['solution'],(2,1)))
    other['starts'][0,VAR] = 0.
    other['starts'][1,VAR] = [.20,.10,.70,0.,.07,0.]
    return d,other


def joined(v,y,period=None):
    both = []
    for d in pair(v):
        states,peaks,_ = search(d,y,TARGET if period is None else period)
        null = states[:,0,LL]
        if period is None:
            z,_ = spectrum(d,y,states[:,0],SPARSE)
            target = z.max(axis=-1)*.5+null[:,None]
        else:
            target = states[:,1:3,LL].max(axis=1)
        gain,host,days,_ = peak_list(peaks)
        both.append((null,target,states[:,3,LL],host,days))
    result = []
    n0,t0,b0,h0,p0 = both[0]
    n1,t1,b1,h1,p1 = both[1]
    for more in (False,True):
        base = np.maximum(n0,n1) if more else n0
        exact = np.maximum(t0,t1) if more else t0
        peak = np.maximum(b0,b1) if more else b0
        a = 2*(exact-(base[:,None] if period is None else base))
        b = 2*(peak-base)
        if (a.min()<-1.e-7 or b.min()<-1.e-7 or not np.isfinite(a).all()
                or not np.isfinite(b).all()):
            raise ValueError('Invalid nested comparison')
        result.append((a,b,np.where(more&(b1>b0),h1,h0),np.where(more&(b1>b0),p1,p0)))
    return {k:np.stack(x) for k,x in zip(('target','blind','host','days'),zip(*result))}


def path(job):
    v,law,ix,h,part = job
    return ROOT/v/f'{law}_{ix:02}_{h}_{part:02}.npz'


def load(job):
    with np.load(path(job)) as f:
        z = {k:f[k] for k in f.files}
    obs = job[1]=='measured'
    n = 1 if obs else (N if job[2]<0 else N*len(AMPLITUDES))
    shape = (2,n,len(SPARSE)) if job[2]<0 else (2,n)
    if (z['target'].shape!=shape or any(z[k].shape!=(2,n) for k in ('blind','host','days'))
            or not all(np.isfinite(x).all() for x in z.values())):
        raise ValueError('Incomplete restart audit')
    return z


def run(job):
    v,law,ix,h,part = job
    d = pair(v)[0]
    if path(job).exists():
        load(job)
        return 0
    if ix<0:
        y = d['y'][None,:] if law=='measured' else noise(d,law,STAGE_NULL,part,N)[0]
        z = joined(v,y)
    else:
        stage = STAGE_SIGNAL+10000*(ix+1)
        base,signs = noise(d,law,stage,part,N)
        p = SPARSE[ix]
        inj = Injection(d,geometry(stage,part,N),signs,h,p)
        y = np.concatenate([inj.add(base,a/inj.alpha) for a in AMPLITUDES])
        z = joined(v,y,p)
    store_npz(path(job),**z)
    load(job)
    return len(y)


def calibration(v,law):
    actual = load((v,'measured',-1,-1,0))
    blocks = [load((v,law,-1,-1,i)) for i in range(N_NULL//N)]
    null = {field:np.concatenate([z[field] for z in blocks],axis=1) for field in ('target','blind')}
    t = actual['target'][:,0]
    b = actual['blind'][:,0]
    rt = np.maximum(t,np.quantile(null['target'],MIN_POWER,axis=1,method='higher'))
    rb = np.maximum(b,np.quantile(null['blind'],MIN_POWER,axis=1,method='higher'))
    q = np.quantile(null['blind'],.99,axis=1,method='higher')
    rows = []
    for i,p in enumerate(SPARSE):
        row = dict(variant=v,law=law,period_d=p,n=N_NULL)
        for k,tag in enumerate(('standard','extra')):
            row.update({tag+'_target':t[k,i],tag+'_target_ref':rt[k,i],
                        tag+'_blind':b[k],tag+'_blind_ref':rb[k],tag+'_threshold':q[k]})
        rows.append(row)
    return rt,rb,q,rows


def collect():
    cal,rows = [],[]
    for v in VARIANTS:
        for law in LAWS:
            t,b,q,refs = calibration(v,law)
            cal.extend(refs)
            for i,p in enumerate(SPARSE):
                for h in (0,1):
                    z = load((v,law,i,h,0))
                    ok = (z['host']==h)&(abs(1/z['days']-1/p)<.5/pair(v)[0]['span'])
                    events = dict(target=z['target']>t[:,i,None],blind=z['blind']>b[:,None],
                                  detected=z['blind']>q[:,None],recovered=ok&(z['blind']>q[:,None]))
                    for j,amp in enumerate(AMPLITUDES):
                        r = dict(variant=v,law=law,period_d=p,host='AB'[h],mas=amp,n=N)
                        for field,flags in events.items():
                            x,y = flags[:,j*N:(j+1)*N]
                            r.update({field+'_standard':int(x.sum()),field+'_extra':int(y.sum()),
                                      field+'_changes':int((x!=y).sum())})
                        rows.append(r)
    PUB.mkdir(exist_ok=True,parents=True)
    tsv(PUB/'restart_calibration.tsv',cal)
    tsv(PUB/'restart.tsv',rows)
    for v in VARIANTS:
        a = [r for r in rows if r['variant']==v]
        print(v,len(a)*N,'decision changes',*[sum(r[f+'_changes'] for r in a)
                                             for f in ('target','blind','detected','recovered')])
        print('largest measured change',max(abs(r['extra_target']-r['standard_target'])
                                            for r in cal if r['variant']==v))


def main():
    from inject_range import dispatch
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--test',action='store_true')
    args = ap.parse_args()
    if args.test:
        for v in VARIANTS:
            print(v,joined(v,pair(v)[0]['y'][None,:])['blind'].ravel())
            for law in LAWS:
                y,_ = noise(pair(v)[0],law,STAGE_NULL,0,5)
                joined(v,y)
        print('Restart tests passed')
        return
    record(ROOT/'manifest.json',dict(variants=VARIANTS,n=N,n_null=N_NULL,null=STAGE_NULL,
                                      signal=STAGE_SIGNAL,mas=AMPLITUDES,
                                      sha=fingerprints(['restart.py','foundation.py','exact.cpp'])))
    jobs = [(v,'measured',-1,-1,0) for v in VARIANTS]
    jobs.extend((v,law,-1,-1,k) for k in range(N_NULL//N) for v in VARIANTS for law in LAWS)
    jobs.extend((v,law,i,h,0) for i in range(len(SPARSE)) for v in VARIANTS
                for h in (0,1) for law in LAWS)
    dispatch(run,jobs,'two vs four starts')
    collect()


if __name__=='__main__':
    main()
