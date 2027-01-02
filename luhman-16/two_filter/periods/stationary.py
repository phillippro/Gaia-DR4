"""Cross-evaluate the compiled and independent solutions and investigate competing optima."""
from concurrent.futures import ProcessPoolExecutor
import csv
from multiprocessing import get_context
import warnings
import numpy as np
from scipy.optimize import minimize
from foundation import (LL, PUB, VAR, evaluate, search, threads, tsv, wave)
from crosscheck import data, draw
from dense_check import independent_fit, jacobian, prediction, template


def dense_from(d,dense,y,host,period,state):
    """Independent local check in QR-scaled coordinates centered on a compiled fit."""
    size = d['np']
    X = template(d,host,period) if host>=0 else np.empty((len(y),0))
    q = state[:size]
    p0 = np.r_[q,state[21:25] if host>=0 else []]
    J = np.column_stack((jacobian(d,q),X))
    T = np.linalg.inv(np.linalg.qr(J*np.sqrt(d['diag'][:,1,None]))[1])
    scales = np.array([.2,.2,.5,.06,.12,.03])
    initial = np.r_[np.zeros(len(p0)),state[VAR]/scales]

    def evaluate_scaled(x):
        p = p0+T@x[:-6]
        if not (.001<=p[1]<=.85 and 12.<=p[0]<=60 and -2.<=p[2]<=3. and .3<=p[3]<=3.):
            return 1.e20,np.zeros_like(x)
        r = y-prediction(d,p[:size])-X@p[size:]
        ll,w,b = dense.evaluate(r,x[-6:]*scales)
        j = np.column_stack((jacobian(d,p[:size]),X))
        return -ll,-np.r_[T.T@(j.T@w),b*scales]

    before = -evaluate_scaled(initial)[0]
    result = minimize(evaluate_scaled,initial,method='L-BFGS-B',jac=True,
                      bounds=[(None,None)]*len(p0)+[(0.,None)]*6,
                      options=dict(ftol=1.e-13,gtol=1.e-7,maxiter=500,maxls=60))
    if not np.isfinite(result.fun) or -result.fun<before-1.e-7:
        raise ValueError('Invalid local check')
    return before,-result.fun,result.success


def check(task):
    v,p,law,h,labels = task
    d,dense = data(v)
    y = d['y'] if h<0 else draw(d,p,h,law,.41)[h]
    states,peaks,_ = search(d,y,p)
    rows = []
    for row in labels:
        i = ['null','A','B','peak'].index(row['model'])
        who = 'AB'.find(row['fit_host'])
        at = float(row['fit_period']) if who>=0 else p
        if i==3:
            k = int(np.argmax(peaks[0,who,:,2]))
            at = peaks[0,who,k,0]
        design = wave(d,who,at) if who>=0 else None
        state = states[0,i]
        # The original independent optimizer may propose nonphysical trial steps.
        # Check both final fitted states for finiteness and the published bounds.
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('once',RuntimeWarning)
            sol = [independent_fit(d,dense,y,who,at,wide) for wide in (False,True)]
        ll,pars,var,_ = max(sol,key=lambda z:z[0])
        if not np.isfinite(ll) or abs(ll-float(row['scipy_ll']))>1.e-5:
            raise ValueError('Failed to reproduce reference likelihood')
        x = np.zeros_like(state)
        x[:d['np']] = pars[:d['np']]
        if who>=0:
            x[21:25] = pars[-4:]
        x[VAR] = var
        on_ref,alt_diag,_ = evaluate(d,x,y,design,tol=0.)
        improve_ref = evaluate(d,x,y,design,tol=1.e-9)[0]
        compiled,orig_diag,_ = evaluate(d,state,y,design,tol=0.)
        on_prod,improve_prod,ok = dense_from(d,dense,y,who,at,state)
        good_delta = abs(orig_diag[:,3]-alt_diag[:,3])
        changed = np.where(good_delta>.1)[0]
        best_a = max(on_prod,improve_prod,ll)
        best_b = max(on_ref[LL],compiled[LL],improve_ref[LL])
        u = {name:row[name] for name in ('variant','law','injected','trial_period','model')}
        u.update(dense_at_compiled=2*(on_prod-state[LL]),compiled_at_dense=2*(on_ref[LL]-ll),
                 original_difference=2*(ll-state[LL]),dense_local_gain=2*(improve_prod-on_prod),
                 compiled_local_gain=2*(improve_ref[LL]-on_ref[LL]),local_success=int(ok),
                 cross_start_difference=2*(best_a-best_b),warnings=int(bool(w)),
                 max_inlier_change=max(good_delta),gaia_flags=int(np.sum(changed<d['ng'])),
                 hst_flags=int(np.sum(changed>=d['ng']))//2,
                 max_var_gaia=max(abs(state[VAR][:3]-var[:3])),
                 max_var_hst=max(abs(state[VAR][3:]-var[3:])))
        rows.append(u)
    return rows


def main():
    from collections import defaultdict
    jobs = defaultdict(list)
    with (PUB/'matrix.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            key = (r['variant'],float(r['trial_period']),r['law'],'AB'.find(r['injected']))
            jobs[key].append(r)
    with ProcessPoolExecutor(threads(),mp_context=get_context('fork')) as pool:
        rows = [row for a in pool.map(check,[(*k,v) for k,v in jobs.items()]) for row in a]
    tsv(PUB/'stationary.tsv',rows)
    for v in ('joint','combined','clean'):
        z = [r for r in rows if r['variant']==v]
        delta = [r for r in z if abs(r['original_difference'])>.001]
        print(v,len(z),len(delta),'with inlier changes',sum(r['max_inlier_change']>.1 for r in delta))
        for name in ('dense_at_compiled','compiled_at_dense','original_difference','dense_local_gain',
                     'compiled_local_gain','cross_start_difference'):
            print(name,max(abs(r[name]) for r in z))
        print('local failure',sum(not r['local_success'] for r in z),'trial warnings',sum(r['warnings'] for r in z))


if __name__=='__main__':
    main()
