"""Independent SciPy and dense-covariance verification on representative fits."""
import argparse
from itertools import product
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
from fitter import DIR, LL, VAR, TARGET, scan
from simulate import noise, geometry, Injection
from prepare import prepare
from audit import write_rows


class Dense:
    """Construct explicit matrices for each contamination pattern by block type."""
    def __init__(self, d):
        self.items = []
        loc = {}
        for b in np.unique(d['block']):
            idx = np.flatnonzero(d['block']==b)
            tag = tuple(d['rows'][idx, 0].astype(int))
            loc.setdefault(tag, []).append(idx)
        for tag, idx in loc.items():
            ix = np.asarray(idx)
            hst = tag[0]==2
            dim = len(tag)
            labels = np.array(list(product([0, 1], repeat=1 if hst else dim)))
            bad = np.broadcast_to(labels, (len(labels), dim))
            lp = np.where(labels, np.log(.05), np.log(.95)).sum(axis=1)
            error = d['rows'][ix, 5]**2
            base = (error[:, None, :]+bad[None, :, :]*(9. if hst else 900.))
            base = np.eye(dim)*base[..., None]
            differential = np.zeros((4, dim, dim))
            for j, group in enumerate(tag):
                differential[group,j,j] = 1.
            if not hst:
                differential[3] = 1.
            self.items.append((ix, base, differential, lp))

    def evaluate(self, r, v):
        ll, wp, score = 0., np.empty_like(r), np.zeros(4)
        for ix, base, diff, lp in self.items:
            cov = base + np.einsum('a,aij->ij', v, diff)
            inv = np.linalg.inv(cov)
            g = np.einsum('bkij,bj->bki', inv, r[ix])
            chi = np.einsum('bki,bi->bk', g, r[ix])
            terms = lp - .5*(chi+np.linalg.slogdet(2*np.pi*cov)[1])
            norm = logsumexp(terms, axis=1)
            pr = np.exp(terms-norm[:, None])
            wp[ix] = np.einsum('bk,bki->bi', pr, g)
            gram = g[..., :, None]*g[..., None, :] - inv
            score += .5*np.einsum('bk,bkij,aij->a', pr, gram, diff)
            ll += norm.sum()
        return ll, wp, score


def independent_fit(d, model, pilot, dense, y, host, period, wide):
    # Work in local QR-scaled coordinates. Only the preconditioner is
    # linearised. Both the Kepler solution and the full mixture change at
    # every evaluation. The gradients use the Python finite-difference orbit.
    order = d['order']
    wave = model.wave('AB'[host], period) if host>=0 else np.empty((len(y),0))
    p0 = np.r_[pilot.p, np.zeros(wave.shape[1])]
    J = np.column_stack((model.jacobian(pilot.p), wave))
    R = np.linalg.qr(J*np.sqrt(pilot.weight)[:,None])[1]
    transform = np.linalg.inv(R)
    scale = np.array([.25, .25, .06, .16])
    initial = np.full(4, 1.) if wide else np.array([.2, .1, 0., .7])
    x0 = np.r_[np.zeros(len(p0)), initial/scale]

    def fun(x):
        p = p0 + transform @ x[:-4]
        residual = y - (model.predict(p) + wave@p[model.npar:])[order]
        ll, w, score = dense.evaluate(residual, scale*x[-4:])
        j = np.column_stack((model.jacobian(p[:model.npar]), wave))[order]
        return -ll, -np.r_[transform.T @ (j.T @ w), score*scale]

    res = minimize(fun, x0, method='L-BFGS-B', jac=True,
                   bounds=[(None, None)]*len(p0)+[(0., None)]*4,
                   options=dict(ftol=2.e-13, gtol=5.e-7, maxiter=1200, maxls=60))
    if not res.success:
        raise RuntimeError(res.message)
    p = p0 + transform @ res.x[:-4]
    if not (12.<p[0]<60. and .001<p[1]<.85 and -2.<p[2]<3. and .3<p[3]<3.):
        raise ValueError('Unconstrained reference fit outside the physical bounds')
    return -res.fun, p, scale*res.x[-4:], res.nfev


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=DIR.parent/'observed')
    parser.add_argument('--out', type=Path, default=DIR/'results'/'reference.tsv')
    args = parser.parse_args()
    d, model, pilot = prepare(args.data)
    dense = Dense(d)
    examples = [('observed', d['y'])]
    for law in ('cluster','mixture'):
        baseline, signs = noise(d, law, 8, 0)
        for h in (0,1):
            inj = Injection(d, geometry(0, stage=8), signs, h, TARGET)
            examples.append((law+'_'+'AB'[h], inj.add(baseline, .179275)[h]))
    rows = []
    for tag, y in examples:
        r = scan(d, y, [(0, TARGET), (1, TARGET)])
        h, k = r['winner'][0]
        period = r['peaks'][0,h,k,0]
        models = [(-1, TARGET), (h, period), (0, TARGET), (1, TARGET)]
        for i, (h, per) in enumerate(models):
            st = r['states'][0, i]
            sol = [independent_fit(d, model, pilot, dense, y, h, per, wide) for wide in (False, True)]
            ll, p, v, _ = max(sol, key=lambda x: x[0])
            rows.append(dict(data=tag, host='AB-'[h], period_d=round(per, 8) if h>=0 else '',
                             compiled_ll=round(st[LL], 9), scipy_ll=round(ll, 9),
                             delta_2loglike=round(2*(ll-st[LL]), 9),
                             delta_P_yr=round(p[0]-st[0], 8),
                             max_delta_var_mas2=round(np.max(abs(v-st[VAR])), 8),
                             scipy_evaluations=sum(x[-1] for x in sol)))
        print(tag, 'max absolute difference', max(abs(x['delta_2loglike']) for x in rows[-4:]), flush=True)
    write_rows(args.out, rows)


if __name__ == '__main__':
    main()
