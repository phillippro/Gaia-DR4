"""Reweight the reference observations to control observing conditions.

Use the original four peak images and fixed inverse-variance peak weights.
Build comparison weights without using target or reserved-star fluxes.
Record infeasible matching requests, without extrapolating or negative
weights inside either time window. Requires the archived reduction.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import linprog, minimize
from phot import ROOT, RES, rows, U, Event
from raw_ztf import CHECK, STARS, fl


def save(name, records):
    with (ROOT/'checks'/name).open('w', newline='') as fp:
        writer = csv.DictWriter(fp, list(dict.fromkeys(k for r in records for k in r)), lineterminator='\n')
        writer.writeheader()
        for row in records:
            writer.writerow({k: format(v,'.12g') if isinstance(v,(float,np.floating)) else v
                             for k, v in row.items()})


def balance(ref, peak, fields, match, covariance, default):
    """Minimize the variance by convex quadratic optimization.

    The peak weights are held fixed. The target-independent covariance
    estimate is fixed while optimizing over allowed reference frames.
    """
    masks = [(fields==k).astype(float) for k in sorted(set(fields[peak>0]))]
    arrays = masks + [mask * col for col in match for mask in masks]
    a = np.stack(arrays)
    b = a @ peak
    A = a[:, ref]
    if default:
        x = np.zeros(ref.sum())
        for row, val in zip(A,b):
            r = row == 1
            iv = 1. / covariance[ref][:,ref].diagonal()[r]
            x[r] = val * iv/iv.sum()
    else:
        # Start with a nonnegative solution of the matching constraints.
        fit = linprog(np.zeros(A.shape[1]), A_eq=A, b_eq=b, bounds=(0.,None),
                      method='highs', options={'presolve':True})
        if fit.status==2:
            return None
        if not fit.success:
            raise RuntimeError(fit.message)
        Q = covariance[ref][:,ref]*U**2
        g = (covariance[ref] @ peak)*U**2
        def f(x):
            return x @ Q @ x/2. - g @ x
        def grad(x):
            return Q @ x - g
        fit = minimize(f, fit.x, jac=grad, method='SLSQP',
                    constraints=dict(type='eq',fun=lambda x:A @ x-b,jac=lambda x:A),
                    bounds=[(0.,None)]*A.shape[1], options=dict(ftol=1e-11,maxiter=500))
        x = fit.x
        # A separate LP checks the directional derivative over the entire
        # feasible set. The duality gap gives a global optimum diagnostic.
        dual = linprog(grad(x), A_eq=A, b_eq=b, bounds=(0.,None), method='highs')
        if not dual.success or grad(x) @ x - dual.fun > 3.e-5:
            raise RuntimeError((fit.message, grad(x)@x-dual.fun))
    assert np.min(x) >= -1e-9 and abs(x.sum()-1.) < 1e-8
    w = peak.copy()
    w[ref] = -np.where(x>1.e-10,x,0.)
    assert np.max(abs(a@w)) < 1e-8
    return w


def run():
    ev = Event()
    rr = Event('rapid')
    assert np.array_equal(ev.ids,rr.ids)
    ix = np.flatnonzero(ev.b=='r')
    C = ev.C[np.ix_(ix,ix)]
    rapid = rr.C[np.ix_(ix,ix)]
    tab = {r['id']:r for r in rows('reduction_forced.csv') if r['use']=='1'}
    records = [tab[k] for k in ev.ids[ix]]
    col = lambda s: np.array([float(r[s]) for r in records])
    fields, air, see, t = [col(k) for k in ['field','airmass','seeing','t']]
    assert len(records)==230
    target = ev.flux[ix]*U
    star = STARS[CHECK]
    r, g = [float(star[b+'MeanPSFMag']) for b in 'rg']
    s0 = U*fl(r-col('clr')*(g-r))
    y = U*col('check_flux')-s0
    se = U*col('check_err')
    night = ev.noise[np.ix_(ix,ix)]-np.diag(ev.e[ix]**2)
    orig = {k['id']:float(k['weight']) for k in rows('weights.csv', RES) if k['band']=='r'}
    w0 = np.array([orig.get(rec['id'], 0.) for rec in records])
    peak = w0.clip(min=0.)
    peak /= peak.sum()
    assert peak.nonzero()[0].size == 4
    same = {v['id']:v['calibrators'] for v in rows('peak_frames.csv',ROOT/'checks')
            if v['mode']=='original'}
    required = {same[v['id']] for i,v in enumerate(records) if peak[i]>0}
    assert len(required)==1
    eligible = np.isin(fields, fields[peak>0])
    pre = eligible & (t>=-180.) & (t<15.)
    post = eligible & (t>=100.) & (t<182.)
    short = pre & (t>=-40.)
    cal = np.array([same.get(r['id']) in required for r in records])
    assert np.sum(short)==59 and np.sum(short&cal)==30
    options = [('chosen',short), ('same_stars',short&cal), ('higher_airmass',short&(air>=1.2)),
               ('pre_trigger',pre&(t<0.)), ('all_before',pre), ('before_and_late',pre|post)]
    diag, weights = [],[]
    for name, ref in options:
        for mode in ('inverse_error','time_covariance','airmass','airmass_seeing'):
            if name in ['same_stars','higher_airmass'] and mode!='inverse_error':
                continue
            match = {'airmass':[air],'airmass_seeing':[air,see]}.get(mode,[])
            default = mode=='inverse_error'
            V = np.diag(ev.e[ix]**2) if default else C
            w = balance(ref,peak,fields,match,V,default)
            record = dict(window=name, mode=mode, n_available=int(ref.sum()),
                          peak_air=peak@air, peak_seeing=peak@see,
                          status='infeasible' if w is None else 'ok')
            diag.append(record)
            if w is None:
                continue
            if name=='chosen' and default:
                assert np.max(abs(w-w0)) < 1.e-10
            # Only evaluate contrasts after fixing all weights.
            assert np.all(np.isfinite(y[w!=0])) and np.all(np.isfinite(se[w!=0]))
            keep = np.flatnonzero(w!=0)
            n = np.nan_to_num(se)
            change = w @ np.nan_to_num(y)
            err = np.sqrt(np.sum((w*n)**2) + U**2*w@night@w)
            d = w@target
            sd = U*np.sqrt(w@C@w)
            shift = (w*target/s0) @ np.nan_to_num(y)
            v = np.maximum(-w,0.)
            record.update(n_ref=int(np.sum(v>0)), effective_n=1./(v@v), max_ref_weight=v.max(),
                ref_air=v@air, ref_seeing=v@see, delta_ujy=d, error_ujy=sd,
                rapid_error_ujy=U*np.sqrt(w@rapid@w), check_delta_ujy=change, check_error_ujy=err,
                subtract_check_ujy=d-change, subtract_check_se=np.hypot(sd,np.linalg.norm(w*n)),
                fractional_check_ujy=d-shift, fractional_check_se=np.hypot(sd,np.linalg.norm(w*target/s0*n)))
            for i in keep:
                weights.append(dict(window=name,mode=mode,id=records[i]['id'],field=int(fields[i]),
                     day=t[i],airmass=air[i],seeing=see[i],wt=w[i],flux_ujy=target[i],
                     check_residual_ujy=y[i]))
    return diag, weights


if __name__=='__main__':
    report, weights = run()
    save('airmass.csv', report)
    save('airmass_weights.csv', weights)
    for row in report:
        print(row['window'],row['mode'],row['status'],*[round(row[k],3) for k in
              ['effective_n','ref_air','delta_ujy','error_ujy','check_delta_ujy','check_error_ujy'] if k in row])
