"""Estimate the new zero point without any test-star or target residuals."""
from dataclasses import dataclass
import json
from math import comb
from pathlib import Path
import platform

import numpy as np
import pandas as pd
from bright_archive import WORK, OUT, META, cache
from data import Epochs, TAU, orbit, solve
from fetch import ROOT, digest, cache as original_cache
from observations import fixed, rms, save
from select_controls import G0, C0

SEED, NBOOT = 1070031, 10000
METHODS = ('median','weighted')
PERIODS = (385.2,128.)
OLD = -174.9677983  # microarcseconds, median only


def design(g, color):
    g, color = np.atleast_1d(g, color)
    return np.column_stack([np.ones(len(g)), g-G0, color-C0])


def huber_batch(x, y):
    """Independent IRLS fits on batches of stars, including bootstrap repetitions."""
    def step(w):
        xt = x.transpose(0,2,1) * w[:,None,:]
        return np.linalg.solve(xt @ x, xt @ y[...,None])[...,0]

    b = step(np.ones_like(y))
    for _ in range(120):
        r = y - (x @ b[...,None])[...,0]
        mad = np.median(abs(r-np.median(r,axis=1,keepdims=True)),axis=1)
        cutoff = 1.345 * np.maximum(1.4826*mad, 1.e-6)
        nxt = step(np.minimum(1.,cutoff[:,None] / np.maximum(abs(r),1.e-12)))
        if np.max(abs(nxt-b)) < 1.e-7:
            return nxt
        b = nxt
    return b


def calibrate(train, method, ids):
    if set(train.split) != {'train'} or not set(train.source_id).isdisjoint(ids):
        raise ValueError('Calibration data overlap an evaluation star')
    x = design(train.phot_g_mean_mag,train.bp_rp)
    y = train[method+'_offset'].to_numpy()
    beta = huber_batch(x[None],y[None])[0]
    rng = np.random.default_rng(SEED)
    samples = rng.integers(len(y), size=(NBOOT,len(y)))
    coefs = np.vstack([huber_batch(x[j],y[j]) for j in np.array_split(samples,20)])
    return beta, coefs, np.median(y), np.median(y[samples],axis=1)


@dataclass
class Prediction:
    # e(star AL offset) = e(0) - offset * response, both in microarcseconds.
    base: np.ndarray
    response: np.ndarray

    def errors(self, off):
        return self.base - np.asarray(off)[...,None]*self.response

    def score(self, off):
        return np.sqrt(np.mean(self.errors(off)**2, axis=-1))

    def quadratic(self):
        return np.array([np.mean(self.base**2), -2*np.mean(self.base*self.response),
                         np.mean(self.response**2)])


def heldout(s, period=None):
    """Refit both CCD and transit-level solutions leaving out whole time groups."""
    x = s.h if period is None else np.c_[s.h, orbit(s.time,s.h,period)]
    errors = {m:np.empty(len(s.ids)) for m in METHODS}
    response = np.empty(len(s.ids))
    for g in np.unique(s.groups):
        keep = s.groups != g
        yy = s.reduce(keep)[-1]
        cols = np.column_stack([yy[k] for k in METHODS]+[np.ones(len(s.ids))])
        resid = cols[~keep]-x[~keep] @ solve(x[keep],cols[keep])
        for k, key in enumerate(METHODS):
            errors[key][~keep] = 1000*resid[:,k]
        response[~keep] = resid[:,-1]
    return {m:Prediction(errors[m],response) for m in METHODS}


def collect(a, folder):
    """Apply the frozen cuts to the entire roster before fitting offsets."""
    pool = {}
    for i, r in a[a.status=='candidate'].iterrows():
        vel = r.radial_velocity if np.isfinite(r.radial_velocity) else 0.
        s = Epochs(folder/(r.source_id+'.csv'), r.source_id, plx=r.parallax, rv=vel)
        fraction = np.mean(s.gate[s.mask]==4)
        a.loc[i,['raw','visits','groups','ccd','gate4','saturated']] = [
            s.raw,len(s.ids),len(np.unique(s.groups)),s.mask.sum(),fraction,s.sat[s.mask].mean()]
        if len(s.ids)<30:
            a.loc[i,'status'] = 'visits'
        elif len(np.unique(s.groups))<15:
            a.loc[i,'status'] = 'groups'
        elif fraction<.95:
            a.loc[i,'status'] = 'gate'
        else:
            a.loc[i,'status'] = 'included'
            pool[r.source_id] = s
    return pool


def offsets(s):
    h = np.c_[s.h,np.ones(len(s.ids))]
    return {m+'_offset':float(1000*solve(h,y)[-1]) for m,y in s.reduce()[-1].items()}


def interval(v):
    return np.quantile(v,[.025,.975])


def sign_p(k,n):
    return min(1.,2*sum(comb(n,i) for i in range(min(k,n-k)+1))/2**n)


def score_test(test, pool, models):
    x = design(test.phot_g_mean_mag,test.bp_rp)
    curves = [heldout(pool[sid]) for sid in test.source_id]
    details, summary = [], []
    draws = np.random.default_rng(SEED+1).integers(len(test),size=(NBOOT,len(test)))
    for m in METHODS:
        beta, boot, center, center_boot = models[m]
        q = np.stack([c[m].quadratic() for c in curves])
        base = np.sqrt(q[:,0])
        def delta(off):
            return np.sqrt(np.maximum(0,q[:,0]+q[:,1]*off+q[:,2]*off**2))-base
        variants = dict(affine=(x@beta, boot@x.T),
                        median_train=(np.full(len(x),center),center_boot[:,None]))
        if m=='median':
            variants['pilot5'] = np.full(len(x),OLD), np.full((NBOOT,1),OLD)
        for name,(pred, bpred) in variants.items():
            diff = delta(pred)
            bd = np.take_along_axis(delta(bpred),draws,axis=1)
            lo,hi = interval(np.median(bd,axis=1))
            k = int(sum(diff<0))
            summary.append(dict(method=m,calibration=name,stars=len(diff),better=k,
                                sign_p=sign_p(k,int(sum(diff!=0))),median_base=np.median(base),
                                median_corrected=np.median(base+diff),median_delta=np.median(diff),
                                low=lo,high=hi,median_abs_offset_error=np.median(abs(
                                    pred-test[m+'_offset'].to_numpy()))))
            for sid, a, b, c in zip(test.source_id,base,pred,diff):
                details.append(dict(source_id=sid,method=m,calibration=name,base=a,
                                    prediction=b,corrected=a+c,delta=c))
    return details, summary


def paired(p1, off1, p0, off0, groups, indices):
    def boots(pred, off):
        errors = pred.errors(off)
        matrix = np.eye(groups.max())[groups-1]
        sums = np.square(errors) @ matrix
        if sums.ndim==1:
            sums = np.broadcast_to(sums,indices.shape)
        numer = np.take_along_axis(sums,indices,axis=1).sum(1)
        return np.sqrt(numer/matrix.sum(0)[indices].sum(1))
    return interval(boots(p1,off1)-boots(p0,off0))


def target(star, target_x, models):
    indices = np.random.default_rng(SEED+2).integers(star.groups.max(), size=(NBOOT,star.groups.max()))
    base = heldout(star)
    tests = {p:heldout(star,p) for p in PERIODS}
    rows, visits, predictions = [], [], {}
    b,_,_,ys = star.reduce()
    for m in METHODS:
        beta, boot, _, _ = models[m]
        off = (target_x@beta).item()
        bpred = (boot@target_x.T).ravel()
        predictions[m] = off
        low, high = interval(bpred)
        for p in [0.]+list(PERIODS):
            prev, cur = base[m], tests[p][m] if p else base[m]
            parent = off if p else 0.
            lo,hi = paired(cur,bpred,prev,bpred if p else 0.,star.groups,indices)
            v = cur.errors(off)
            diag = fixed(star,b,ys[m]-off/1000,p) if p else {}
            rows.append(dict(method=m,period_d=p,offset=off,offset_lo=low,offset_hi=high,
                             base=prev.score(parent),corrected=rms(v),delta=rms(v)-prev.score(parent),
                             low=lo,high=hi,**diag))
            for tid,g,e0,e1 in zip(star.ids,star.groups,prev.errors(parent),v):
                visits.append(dict(method=m,period_d=p,transit_id=tid,group=g,before=e0,after=e1))
    return rows,visits,predictions


def experiment(out=OUT):
    from bright_search import calibrated_search
    original_cache(ROOT/'work')
    out.mkdir(parents=True,exist_ok=True)
    a = cache()
    pool = collect(a, WORK)
    print(a.groupby(['split','status']).size(),flush=True)
    included = a[a.status=='included']
    train = included[included.split=='train'].copy()
    test = included[included.split=='test'].copy()
    # Estimate and lock all coefficients before calculating any test-star offsets.
    for idx,r in train.iterrows():
        for col,val in offsets(pool[r.source_id]).items():
            train.loc[idx,col] = val
    models = {m:calibrate(train,m,set(test.source_id)|{TAU}) for m in METHODS}
    rows = []
    for method,(beta,boot,median_train,med_boot) in models.items():
        for name,b,dist in zip(['intercept','G','bp_rp','median_train'],[*beta,median_train],
                               [*boot.T,med_boot]):
            lo,hi = interval(dist)
            rows.append(dict(method=method,term=name,value=b,low=lo,high=hi))
    save(out,'model',rows)
    print('Training coefficients locked',rows,flush=True)
    for idx,r in test.iterrows():
        for col,val in offsets(pool[r.source_id]).items():
            test.loc[idx,col] = val
    roster = a.join(pd.concat([train,test])[[k+'_offset' for k in METHODS]])
    save(out,'roster',roster)
    details, scores = score_test(test,pool,models)
    save(out,'test_stars',details)
    save(out,'scores',scores)
    print(pd.DataFrame(scores).to_string(index=False),flush=True)
    tau = Epochs(ROOT/'work/astro.csv')
    info = pd.read_csv(ROOT/'work/bright.csv',dtype={'source_id':str}).set_index('source_id').loc[TAU]
    rows,visits,pred = target(tau,design(info.phot_g_mean_mag,info.bp_rp),models)
    save(out,'target',rows)
    save(out,'target_errors',visits)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
    stats,recovery = calibrated_search(tau,pred,PERIODS,out)
    criteria = dict(primary_external=bool(scores[0]['high']<0),
                    target_median=bool(rows[0]['high']<0),
                    transfer=bool(all(r['median_projection']>=.95 for r in recovery)))
    for p in PERIODS:
        fits = [r for r in rows if r['period_d']==p]
        peaks = [r for r in stats if r['period_d']==p]
        criteria[f'predicts_{p}'] = bool(all(r['delta']<0 for r in fits))
        criteria[f'passes_scan_{p}'] = bool(all(r['global_p']<.01 and abs(r['peak_d']/p-1)<=.02
                                                  for r in peaks))
    source = [ROOT/f for f in ['PROTOCOL.md','candidates.tsv','select_controls.py','bright_archive.py',
              'bright.py','bright_search.py','data.py','observations.py','recovery.py','fetch.py',
              'inputs.json','bright_inputs.json','results/controls.tsv']]
    record = dict(assessment=criteria, train=len(train), test=len(test), used=len(pool),
                  preselection=len(a),seed_bootstrap=SEED,bootstraps=NBOOT,
                  seed_search=1070026,nulls=10000,periods=PERIODS,n_per_cell=512,
                  python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,
                  digests={str(p.relative_to(ROOT)):digest(p.read_bytes()) for p in source})
    (out/'summary.json').write_text(json.dumps(record,indent=2)+'\n')
    print(criteria)


if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=OUT)
    experiment(parser.parse_args().out)
