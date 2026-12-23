"""Resolved visual binary and normalized, visit-level outlier likelihood."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

from observations import EPOCH, YEAR

# Radial velocity from Fig. 7 of Gaia Collaboration (2026). First-order
# perspective correction only, with a fixed distance in this small term.
RADIAL_RATE = 22.2 * (YEAR * 86400 / 149597870.7) * .501731 / 206264.806
TARGET = 214.48


def kepler(t, period, ecc, tp):
    m = 2 * np.pi * (t - tp) / period
    E = m.copy()
    for _ in range(15):
        step = (E - ecc * np.sin(E) - m) / (1 - ecc * np.cos(E))
        E -= step
        if np.max(abs(step)) < 1e-13:
            break
    else:
        raise ValueError("Kepler iteration failed")
    return np.cos(E) - ecc, np.sqrt(1 - ecc**2) * np.sin(E)


def relative(p, years):
    return p[9:13].reshape(2, 2) @ np.array(kepler(years - EPOCH, *p[:3]))


def describe(p):
    major = np.linalg.svd(p[9:13].reshape(2, 2), compute_uv=False)[0]
    total = (major / p[8])**3 / p[0]**2 * 1047.35
    return dict(period_yr=p[0], eccentricity=p[1], periastron_yr=p[2]+EPOCH, q_BA=p[3],
                plx_mas=p[8], pm_e=p[6], pm_n=p[7], a_mas=major,
                mass_A_mj=total/(1+p[3]), mass_B_mj=total*p[3]/(1+p[3]))


class Model:
    """Gaia AL absolute positions and optional HST relative B-A positions."""
    def __init__(self, rows, frame_drift=False):
        self.rows = rows
        self.t = rows.year.to_numpy() - EPOCH
        self.u, self.v = rows.u.to_numpy(), rows.v.to_numpy()
        self.y, self.s = rows.y.to_numpy(), rows.sig.to_numpy()
        self.h = rows.host.to_numpy()
        self.hst = self.h == "H"
        self.groups = {h: np.flatnonzero(self.h == h) for h in np.unique(self.h)}
        g = ~self.hst
        if not {"A", "B"} <= self.groups.keys():
            raise ValueError("Both Gaia components required")
        dt = self.t * (1 - RADIAL_RATE * self.t)
        self.common = np.column_stack((self.u, self.v, self.u*dt, self.v*dt,
                                       rows.pf * (1 - RADIAL_RATE * self.t))) * g[:, None]
        self.frame = np.column_stack((self.u, self.v)) * self.hst[:, None]
        if frame_drift:
            self.frame = np.column_stack((self.frame, self.frame*self.t[:, None]))
        self.npar = 13 + (self.frame.shape[1] if self.hst.any() else 0)
        if self.hst.any():
            idx = self.groups["H"]
            east, north = np.split(idx, 2)
            if (not np.array_equal(rows.block.values[east], rows.block.values[north])
                    or not np.all(self.u[east] == 1) or not np.all(self.v[north] == 1)
                    or not np.array_equal(self.s[east], self.s[north])):
                raise ValueError("HST needs ordered east/north pairs with equal errors")

    def design(self, nonlinear):
        period, ecc, tp, q = nonlinear
        x, z = kepler(self.t, period, ecc, tp)
        k = np.where(self.hst, 1., (self.h == "B") - q / (1 + q))
        X = np.column_stack((self.common, k*self.u*x, k*self.u*z, k*self.v*x, k*self.v*z))
        return np.column_stack((X, self.frame)) if self.hst.any() else X

    def predict(self, p):
        return self.design(p[:4]) @ p[4:self.npar]

    def jacobian(self, p):
        cols = []
        for j in range(4):
            d = np.zeros_like(p)
            d[j] = 1e-6 * max(1., abs(p[j]))
            cols.append((self.predict(p+d) - self.predict(p-d)) / (2*d[j]))
        return np.column_stack((*cols, self.design(p[:4])))

    def wave(self, host, period):
        # A contributes negatively to HST B-A. Order E cos, E sin, N cos, N sin.
        k = np.where(self.hst, -1 if host == "A" else 1, self.h == host)
        angle = self.t * (2*np.pi*YEAR / period)
        c, s = k*np.cos(angle), k*np.sin(angle)
        return np.column_stack((self.u*c, self.u*s, self.v*c, self.v*s))


def density(r, sig, jitter, host, robust):
    """One latent label per Gaia component visit or HST two-vector."""
    dim = 2 if host == "H" else 1
    r2 = np.sum(r.reshape(dim, -1)**2, axis=0)
    var = sig[:len(r2)]**2 + jitter**2

    def logpdf(v):
        return -.5 * (dim * np.log(2*np.pi*v) + r2/v)

    if robust:
        broad = var + (3. if host == "H" else 30.)**2
        narrow = np.log(.95) + logpdf(var)
        ll = np.logaddexp(narrow, np.log(.05) + logpdf(broad))
        good = np.exp(narrow - ll)
        w = good/var + (1-good)/broad
    else:
        ll, good, w = logpdf(var), np.ones_like(var), 1/var
    return ll.sum(), np.tile(good, dim), np.tile(w, dim)


@dataclass
class Fit:
    p: np.ndarray
    residual: np.ndarray
    weight: np.ndarray
    good: np.ndarray
    jitter: dict
    ll: float
    iterations: int


def fit(model, robust=True, start=None, extra=None):
    """Optimize jitter by group, alternate posterior weights and Keplerian WLS."""
    wave = np.empty((len(model.y), 0)) if extra is None else extra
    n = model.npar
    if start is None:
        initial = np.array([25., .32, .5, .84])
        X = model.design(initial)
        p = np.r_[initial, np.linalg.lstsq(X, model.y, rcond=None)[0]]
    else:
        p = start.p[:n]
    p = np.r_[p, np.zeros(wave.shape[1])]
    limits = ([12., .001, -2., .3] + [-np.inf]*(len(p)-4),
              [60., .85, 3., 3.] + [np.inf]*(len(p)-4))

    def residual(x):
        return model.y - model.predict(x) - wave @ x[n:]

    if start is None:
        init = least_squares(residual, p, loss="soft_l1", x_scale="jac", bounds=limits)
        if not init.success:
            raise RuntimeError(init.message)
        p = init.x
    previous = -np.inf
    for iteration in range(100):
        r = residual(p)
        w, good = np.empty_like(r), np.empty_like(r)
        jitter, ll = {}, 0.
        for h, idx in model.groups.items():
            rh, sh = r[idx], model.s[idx]

            def objective(j):
                return -density(rh, sh, j, h, robust)[0]

            result = minimize_scalar(objective, bounds=(0., 50.), method="bounded")
            if not result.success or result.x > 49.99:
                raise RuntimeError(f"Failed to constrain {h} jitter")
            jitter[h] = result.x if result.fun < objective(0.) else 0.
            value, good[idx], w[idx] = density(rh, sh, jitter[h], h, robust)
            ll += value
        if abs(ll-previous) < 1e-6:
            return Fit(p, r, w, good, jitter, ll, iteration)
        if ll < previous - 1e-5:
            raise RuntimeError("Likelihood decreased during mixture fit")
        previous = ll
        ls = least_squares(lambda x: np.sqrt(w)*residual(x), p, bounds=limits, x_scale="jac",
                           ftol=1e-10, xtol=1e-11, max_nfev=1000)
        if not ls.success:
            raise RuntimeError(ls.message)
        p = ls.x
    raise RuntimeError("Mixture iteration did not converge")
