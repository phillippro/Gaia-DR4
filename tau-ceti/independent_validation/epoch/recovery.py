"""Fixed-period response and a separate scan-wide, group-sign recovery test."""
import numpy as np
import pandas as pd
from data import PERIODS, YEAR, orbit

SEED = 1070026
AMPS = (10, 30, 100, 300, 600)  # microarcseconds
GRID = np.unique(np.r_[1/np.linspace(.001, .01, 721), YEAR + np.arange(-60, 61)/20])
DRAWS, NULLS = 512, 10000
MATCH = .02


def amplitude(beta):
    return np.linalg.svd(beta.reshape(-1, 2, 2), compute_uv=False)[:, 0]


def circular(rng, n):
    """Projected unit circles. Rows of each 2x2 matrix multiply cos and sin."""
    node, phase = rng.uniform(0, 2*np.pi, size=(2, n))
    ci = rng.uniform(-1, 1, size=n)
    a, b, c, d = np.cos(node), np.sin(node), np.cos(phase), np.sin(phase)
    return np.stack([a*c-b*ci*d, b*c+a*ci*d, -a*d-b*ci*c, -b*d+a*ci*c], axis=1)


def reduce_many(star, ys, method):
    """Rows are complete raw AL draws on the accepted CCDs, in mask order."""
    x = star.x[star.mask]
    beta = ys @ np.linalg.pinv(x).T
    r = ys - beta @ x.T
    # Group by CCD count to use dense matrices even for row 4 (AF9 absent).
    y = np.empty((len(ys), len(star.ids)))
    n = star.mask.sum(1)
    indices = np.cumsum(n) - n
    for size in np.unique(n):
        j = n == size
        idx = indices[j, None] + np.arange(size)
        if method == 'median':
            y[:, j] = np.median(r[:, idx], axis=-1)
        elif method == 'weighted':
            w = star.err[star.mask][idx]**-2
            y[:, j] = (r[:, idx]*w).sum(-1)/w.sum(1)
        else:
            raise ValueError(method)
    return y


class Search:
    def __init__(self, s, offset):
        self.base = np.c_[s.h, np.ones(len(s.ids))] if offset else s.h
        self.q = np.linalg.qr(self.base)[0]
        # Project away all nuisance columns before orthonormalizing each orbit.
        orb = np.stack([orbit(s.time, s.h, p) for p in GRID])
        self.u, r = np.linalg.qr(orb-self.q @ (self.q.T @ orb))
        if np.min(np.abs(r.diagonal(axis1=1, axis2=2))) < 1.e-8:
            raise ValueError("Singular trial period")
        self.bank = self.u.transpose(1, 0, 2).reshape(len(s.ids), -1)

    def scores(self, y):
        res = y-(y @ self.q) @ self.q.T
        ss = np.square(res).sum(1)
        if np.any(ss < 1e-20):
            raise ValueError("No residual variation to search")
        return np.square(res @ self.bank).reshape(len(y), -1, 4).sum(2)/ss[:, None]

    def peak(self, y):
        f = self.scores(y)
        imax = f.argmax(1)
        return f[np.arange(len(f)), imax], GRID[imax]


def peak_summary(scan, star, raw, method):
    heights, periods = [], []
    for part in np.array_split(raw, (len(raw)+511)//512):
        score, days = scan.peak(reduce_many(star, part, method))
        heights.append(score)
        periods.append(days)
    return np.concatenate(heights), np.concatenate(periods)


def simulate(s, out, n=DRAWS, nulls=NULLS):
    group = np.broadcast_to(s.groups[:, None], s.mask.shape)[s.mask]-1
    raw = s.y[s.mask]
    rows, trials, peaks, spectra = [], [], [], []
    for method in ('median', 'weighted'):
        for offset in (False, True):
            # Reset for paired noise, inclinations and phases across reductions.
            rng = np.random.default_rng(SEED)
            scan = Search(s, offset)
            y = reduce_many(s, raw[None], method)
            observed = scan.scores(y)[0]
            name = dict(method=method, offset=offset)
            for period, power in zip(GRID, observed):
                spectra.append(dict(**name, period_d=period, power=power))
            # Restricted model in CCD space. One common sign preserves each
            # group's internal residual structure, including within-visit scatter.
            b = s.reduce()[0]
            delta = np.linalg.lstsq(scan.base, y[0], rcond=None)[0]
            model = s.x[s.mask] @ (b+delta[:5]) + (delta[5] if offset else 0.)
            def null_draws(count):
                signs = rng.choice([-1, 1], size=(count, group.max()+1))
                return model + (raw-model)*signs[:, group]
            noise = null_draws(nulls)
            peak, _ = peak_summary(scan, s, noise, method)
            del noise
            threshold = np.sort(peak)[int(np.ceil(.99*(nulls+1)))-1]
            def probability(value):
                return (1+np.sum(peak >= value))/(1+nulls)
            # Evaluate 385.2 exactly, with a scan-wide reference distribution.
            v = orbit(s.time, s.h, 385.2)
            q = np.linalg.qr(v-scan.q @ (scan.q.T @ v))[0]
            target = np.sum((y @ q)**2)/np.sum((y-(y @ scan.q) @ scan.q.T)**2)
            zero, _ = peak_summary(scan, s, null_draws(nulls//2), method)
            peaks.append(dict(**name, peak_d=GRID[observed.argmax()], peak_power=observed.max(),
                              global_p=probability(observed.max()), bonferroni4=min(1., 4*probability(observed.max())), power385=target,
                              global_p385=probability(target), threshold99=threshold,
                              zero_above=int((zero>threshold).sum()), zero_n=len(zero)))
            for p in PERIODS:
                vccd = orbit(s.t, s.x, p)[s.mask]
                v = orbit(s.time, s.h, p)
                coef = np.linalg.pinv(np.c_[scan.base, v])[-4:].T
                for a in AMPS:
                    beta = circular(rng, n)*a/1000
                    signal = beta @ vccd.T
                    # Difference in fitted coefficients, never difference of norms.
                    change = (reduce_many(s, raw+signal, method)-y) @ coef
                    ratio = amplitude(change)*1000/a
                    error = np.linalg.norm(change-beta, axis=1)*1000/a
                    # Separate simulated noise draws for blind detection.
                    power, best = peak_summary(scan, s, null_draws(n)+signal, method)
                    detected = power > threshold
                    match = np.abs(best/p-1) <= MATCH
                    annual = (np.abs(best/YEAR-1) <= MATCH) & ~match
                    rows.append(dict(**name, injected_d=p, injected_uas=a, n=n,
                                     gain_p05=np.quantile(ratio, .05), gain=np.median(ratio),
                                     gain_p95=np.quantile(ratio, .95),
                                     coef_error_p95=np.quantile(error, .95),
                                     above=int(sum(detected)), recovered=int(sum(detected & match)),
                                     annual_alias=int(sum(detected & annual))))
                    trials.append(pd.DataFrame(dict(**name, injected_d=p, injected_uas=a,
                                                    draw=np.arange(n), power=power, best_d=best,
                                                    gain=ratio, relative_coef_error=error)))
            print("Search", peaks[-1], flush=True)
    for name, data in [('search', peaks), ('spectrum', spectra), ('recovery', rows)]:
        pd.DataFrame(data).to_csv(out/f'{name}.tsv', sep='\t', index=False, float_format='%.10g')
    pd.concat(trials).to_csv(out/'trials.tsv.gz', sep='\t', index=False, float_format='%.10g',
                             compression={'method':'gzip', 'mtime':0})
