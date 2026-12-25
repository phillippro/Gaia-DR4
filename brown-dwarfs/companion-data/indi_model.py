"""Joint Keplerian model in the Ba tangent plane. Units are mas and Julian years."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

EPOCH = 2017.5
# Fixed only in the leading perspective term. DR4 resolved_pair_orbit
# rv_used_in_astrometry in km/s and a rounded scale distance (275 mas).
RADIAL_RATE = -40.035 * (365.25 * 86400 / 149597870.7) * .275 / 206264.806
START = np.array([11., .54, 2010.2, .75])
BOUNDS = ([6., .01, 2007., .1], [20., .94, 2013., 1.5])


def kepler(year, period, ecc, tp):
    m = (np.asarray(year) - tp) * (2*np.pi / period)
    E = m.copy()
    for _ in range(30):
        step = (E - ecc*np.sin(E) - m) / (1 - ecc*np.cos(E))
        E -= step
        if np.max(np.abs(step)) < 1.e-13:
            break
    else:
        raise ArithmeticError("Kepler solver failed")
    return np.cos(E) - ecc, np.sqrt(1 - ecc**2)*np.sin(E)


def relative(p, year):
    return p[9:13].reshape(2, 2) @ np.stack(kepler(year, *p[:3]))


def physical(p):
    major = np.linalg.svd(p[9:13].reshape(2, 2), compute_uv=False)[0]
    mass = (major/p[8])**3 / p[0]**2 * 1047.35
    return dict(q=p[3], fraction=p[3]/(1+p[3]), parallax=p[8], period=p[0], e=p[1],
                tp=p[2], a=major, mass_Ba=mass/(1+p[3]), mass_Bb=mass*p[3]/(1+p[3]),
                pm_e=p[6], pm_n=p[7])


@dataclass
class Fit:
    p: np.ndarray
    residual: np.ndarray
    white: np.ndarray
    dof: int

    def summary(self):
        return dict(**physical(self.p), chi2=self.white @ self.white, dof=self.dof,
                    chi2_red=self.white @ self.white / self.dof)


class Model:
    """Linear sky and Thiele-Innes terms profiled at each (P, e, Tp, q)."""

    def __init__(self, gaia, naco, common=.5, perspective=True, acceleration=(0., 0.),
                 free_acc=False, jitter=(0., 0.)):
        if common < 0 or min(jitter) < 0:
            raise ValueError("Negative uncertainty")
        self.g = gaia.reset_index(drop=True)
        self.n = naco.reset_index(drop=True)
        ng, nn = len(gaia), len(naco)
        self.ng = ng
        yr, u, v, pf, y, err = self.g[["year", "u", "v", "pf", "y", "sig"]].to_numpy().T
        t = yr - EPOCH
        scale = 1 - (RADIAL_RATE if perspective else 0)*t
        self.sky = np.column_stack([u, v, u*t*scale, v*t*scale, pf*scale])
        self.accel = np.column_stack([u, v]) * t[:, None]**2 / 2
        self.free = free_acc
        self.secondary = (self.g.host == "Bb").to_numpy().astype(float)
        # Each NACO observation contributes independent radial and transverse
        # components in the observed frame, i.e. the full Cartesian covariance
        # to first order in the quoted separation and position-angle errors.
        a = np.deg2rad(self.n.pa.to_numpy())
        s, c = np.sin(a), np.cos(a)
        self.u, self.v = np.r_[u, s, c], np.r_[v, c, -s]
        self.year = np.r_[yr, self.n.year, self.n.year]
        rho = self.n.rho.to_numpy()*1000
        self.y = np.r_[y - self.accel @ acceleration, rho, np.zeros(nn)]
        var = err**2 + common**2 + np.where(self.secondary, jitter[1]**2, jitter[0]**2)
        # Cholesky whitening for each pair with C12 = common**2. Singletons
        # retain the marginal variance, including the common contribution.
        pairs = [g.index for _, g in self.g.groupby("pair") if len(g) > 1]
        if any(len(ix) != 2 or self.g.loc[ix, "host"].nunique() != 2 for ix in pairs):
            raise ValueError("Pair must contain one measurement from each source")
        self.first = np.array([ix[0] for ix in pairs], dtype=int)
        self.second = np.array([ix[1] for ix in pairs], dtype=int)
        self.beta = common**2 / var[self.first]
        var[self.second] -= self.beta * common**2
        self.sigma = np.r_[np.sqrt(var), self.n.srho*1000, rho*np.deg2rad(self.n.spa)]
        self.base = np.zeros((ng+2*nn, 11 if self.free else 9))
        self.base[:ng, :5] = self.sky
        if self.free:
            self.base[:ng, 9:] = self.accel
        if not np.all(np.isfinite(self.y)) or not np.all(self.sigma > 0):
            raise ValueError("Invalid observations or uncertainty")

    def whiten(self, arr):
        w = np.array(arr, dtype=float, copy=True)
        if w.ndim == 1:
            w[self.second] -= self.beta*w[self.first]
            return w/self.sigma
        w[self.second] -= self.beta[:, None]*w[self.first]
        return w/self.sigma[:, None]

    def design(self, theta):
        P, e, tp, q = theta
        x, z = kepler(self.year, P, e, tp)
        k = self.secondary - q/(1+q)
        x[:self.ng] *= k
        z[:self.ng] *= k
        mat = self.base.copy()
        mat[:, 5:9] = np.column_stack((self.u*x, self.u*z, self.v*x, self.v*z))
        return mat

    def predict(self, p):
        return self.design(p[:4]) @ p[4:]

    def fit(self, start=START, data=None, fixed_q=None, extra=None):
        """Profile optional fixed-period sky columns along with the linear orbit."""
        y = self.y if data is None else np.asarray(data)
        b = self.whiten(y)
        ndim = 4 if fixed_q is None else 3

        def solve(x, full=False):
            theta = x if fixed_q is None else np.r_[x, fixed_q]
            A = self.design(theta)
            if extra is not None:
                A = np.column_stack((A, extra))
            W = self.whiten(A)
            coeff, _, rank, _ = np.linalg.lstsq(W, b, rcond=None)
            if rank < W.shape[1]:
                raise ValueError("Singular sky/orbit model")
            if not full:
                return b - W @ coeff
            r = y - A @ coeff
            return Fit(np.r_[theta, coeff], r, self.whiten(r), len(r)-len(coeff)-ndim)

        opt = least_squares(solve, start[:ndim], bounds=tuple(b[:ndim] for b in BOUNDS),
                            x_scale=np.array([1, .1, 1, .1])[:ndim], ftol=1e-11,
                            xtol=1e-12, gtol=1e-9, max_nfev=300)
        if not opt.success:
            raise RuntimeError(opt.message)
        return solve(opt.x, True)
