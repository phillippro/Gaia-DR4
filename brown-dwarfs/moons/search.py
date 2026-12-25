"""Profiled 2-D sky perturbations on the Gaia scan axes and whole-grid null tests."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

from epochs import EPOCH, YEAR, blocks, design

JUP = 1047.35
MIN_DAY, MAX_DAY = 1.0, 300.0


def orbit_xy(day, p, ecc, tp):
    """Eccentric cosine/sine plane. tp is days relative to J2017.5 TCB."""
    m = 2 * np.pi * (np.asarray(day) - EPOCH - tp) / p
    e = m.copy()
    for _ in range(40):
        step = (e - ecc * np.sin(e) - m) / (1 - ecc * np.cos(e))
        e -= step
        if np.max(np.abs(step)) < 1.0e-12:
            break
    else:
        raise ValueError("Kepler equation failed")
    return np.cos(e) - ecc, np.sqrt(1 - ecc * ecc) * np.sin(e)


def wave(data, p, ecc=0.0, tp=0.0):
    x, z = orbit_xy(data.day.to_numpy(), p, ecc, tp)
    return np.column_stack([data.u * x, data.u * z, data.v * x, data.v * z])


def reflex(p, moon, host, plx):
    """Dark satellite, masses in Jupiter units. host excludes the satellite."""
    return (
        plx * ((np.asarray(p) / YEAR) ** 2 * (host + moon) / JUP) ** (1 / 3) * moon / (host + moon)
    )


def dark_mass(p, alpha, host, plx):
    if not np.isfinite([p, alpha, host, plx]).all() or min(p, host, plx) <= 0:
        return np.nan
    if alpha == 0:
        return 0.0
    # The monotone positive root of m^3/(h+m)^2=f.  f <= m <= f + 2h.
    f = JUP * (alpha / plx) ** 3 * (YEAR / p) ** 2
    return brentq(lambda m: m * (m / (m + host)) ** 2 - f, 0.0, f + 3 * host)


def angular(coeff):
    """Longer projected semiaxis of a circular orbit, arbitrary inclination."""
    return np.linalg.svd(np.asarray(coeff).reshape(-1, 2, 2), compute_uv=False)[:, 0]


def tail(null, value):
    return (1 + np.count_nonzero(null >= value)) / (len(null) + 1)


def score(frac, df0):
    """Minus log10 of fixed-frequency F survival, used only to rank.

    Four new coefficients give a Beta(2,(df0-4)/2) law for the fraction
    explained under spherical Gaussian noise. Both nulls rescan the grid.
    """
    f = np.clip(np.asarray(frac, float), 0.0, 1.0 - 1.0e-14)
    b = 0.5 * (df0 - 4)
    return -(b * np.log1p(-f) + np.log1p(b * f)) / np.log(10.0)


def orientations(rng, n):
    c = rng.uniform(-1, 1, n)
    phi, node = rng.uniform(0, 2 * np.pi, (2, n))
    a, b = np.cos(node), np.sin(node)
    x, y = np.cos(phi), np.sin(phi)
    return np.array([a * x - b * y * c, -a * y - b * x * c, b * x + a * y * c, -b * y + a * x * c])


def null_design(d, order, long_orbit=None, harmonics=False, colour=True):
    x = design(d, order, harmonics, colour)
    if long_orbit is not None:
        x = np.column_stack([x, wave(d, *long_orbit)])
    return x


class Scan:
    """Condition on astrometric uncertainties and refit all linear terms."""

    def __init__(self, d, x, sigma=None, low=MIN_DAY, high=MAX_DAY, oversample=5, build=True):
        self.data = d
        self.t = d.day.to_numpy() - EPOCH
        self.sigma = d.sigma.to_numpy() if sigma is None else np.asarray(sigma)
        self.span = np.ptp(self.t)
        self.x = x
        self.w = x / self.sigma[:, None]
        self.df0 = len(d) - x.shape[1]
        if (
            self.df0 <= 4
            or np.linalg.matrix_rank(self.w) != x.shape[1]
            or np.any(self.sigma <= 0)
            or np.any(np.diff(self.t) < 0)
        ):
            raise ValueError("Invalid baseline")
        self.q = np.linalg.qr(self.w)[0]
        self.h = (self.q ** 2).sum(axis=1)
        self.z = self.resid(d.y.to_numpy() / self.sigma)
        self.chi = self.z @ self.z
        self.rms = np.mean((self.z * self.sigma) ** 2) ** 0.5
        self.scale = np.sqrt(self.chi / self.df0)
        if not np.isfinite(self.chi) or self.chi <= 0 or np.max(self.h) >= 1 - 1.0e-7:
            raise ValueError("Check residuals and leverage")
        if build:
            count = int(np.ceil(oversample * self.span * (1 / low - 1 / high))) + 1
            self.build(np.linspace(1 / high, 1 / low, count))

    def resid(self, y):
        return y - self.q @ (self.q.T @ y)

    def build(self, freq):
        self.freq = freq
        self.period = 1 / freq
        n = len(self.t)
        self.bank = np.empty((len(freq), 4, n), np.float32)
        self.coeff = np.empty((len(freq), 4))
        self.cond = np.empty(len(freq))
        self.gain = np.empty(len(freq))
        u, v = self.data[["u", "v"]].to_numpy().T / self.sigma
        for i in range(0, len(freq), 384):
            sl = slice(i, i + 384)
            phase = 2 * np.pi * freq[sl, None] * self.t
            c, s = np.cos(phase), np.sin(phase)
            w = np.stack([u * c, u * s, v * c, v * s], axis=2)
            w = self.resid(w.transpose(1, 0, 2).reshape(n, -1))
            q, r = np.linalg.qr(w.reshape(n, -1, 4).transpose(1, 0, 2))
            self.cond[sl] = np.linalg.cond(r)
            if np.any(self.cond[sl] >= 1.0e7):
                raise ValueError("Rank loss at a trial frequency")
            qt = q.transpose(0, 2, 1)
            self.bank[sl] = qt
            projected = qt @ self.z
            self.gain[sl] = (projected ** 2).sum(axis=1)
            self.coeff[sl] = np.linalg.solve(r, projected[:, :, None])[:, :, 0]
        self.stat = score(self.gain / self.chi, self.df0)
        self.alpha = angular(self.coeff)

    def fixed(self, period, ecc=0.0, tp=0.0):
        a = wave(self.data, period, ecc, tp) / self.sigma[:, None]
        b = np.column_stack([self.w, a])
        y = self.data.y.to_numpy() / self.sigma
        beta, _, rank, _ = np.linalg.lstsq(b, y, rcond=None)
        if rank < b.shape[1]:
            raise ValueError("Invalid comparison fit")
        r = y - b @ beta
        gain = self.chi - r @ r
        return dict(
            day=period,
            gain=gain,
            score=score(gain / self.chi, self.df0),
            alpha_mas=angular(beta[-4:])[0],
            parallax_fit=beta[4],
            rms_mas=np.mean((r * self.sigma) ** 2) ** 0.5,
            **dict(zip(["cos_E", "sin_E", "cos_N", "sin_N"], beta[-4:]))
        )

    def refine(self, idx):
        f = self.freq[idx]
        df = 0.22 / self.span
        bounds = max(f - df, self.freq[0]), min(f + df, self.freq[-1])
        fit = minimize_scalar(
            lambda z: -self.fixed(1 / z)["gain"],
            method="bounded",
            bounds=bounds,
            options={"xatol": 1e-10},
        )
        if not fit.success:
            raise RuntimeError("Refinement failed")
        best = self.fixed(1 / fit.x if -fit.fun > self.gain[idx] else 1 / f)
        best.update(
            grid_day=1 / f,
            grid_score=self.stat[idx],
            grid_gain=self.gain[idx],
            grid_condition=self.cond[idx],
        )
        return best

    def peaks(self, n=5):
        idx = []
        for j in np.argsort(-self.gain):
            if all(abs(self.freq[j] - self.freq[k]) > 1 / self.span for k in idx):
                idx.append(j)
                if len(idx) == n:
                    break
        return idx

    def noise(self, rng, n, kind, group=None):
        if kind == "gaussian":
            return rng.standard_normal((len(self.t), n)) * self.scale
        if kind == "wild":
            g = blocks(self.t) if group is None else group
            # Generate trial-major so that targets using subsets of one time
            # partition can share signs by supplying group and the same seed.
            labels, count = (g, g.max() + 1) if group is None else group
            sign = rng.choice([-1.0, 1.0], (n, count)).T
            return sign[labels] * (self.z / np.sqrt(1 - self.h))[:, None]
        raise ValueError(kind)

    def maxima(self, draws, chunk=128, with_periods=False):
        z = self.resid(draws)
        denom = np.sum(z * z, axis=0)
        bank = self.bank.reshape(-1, len(self.t))
        outs, indices = [], []
        for i in range(0, z.shape[1], chunk):
            x = bank @ np.ascontiguousarray(z[:, i : i + chunk], dtype=np.float32)
            view = x.reshape(len(self.freq), 4, -1)
            reductions = np.einsum("ijk,ijk->ik", view, view)
            outs.append(reductions.max(axis=0))
            if with_periods:
                indices.append(reductions.argmax(axis=0))
        s = score(np.concatenate(outs) / denom, self.df0)
        if with_periods:
            return s, self.period[np.concatenate(indices)]
        return s
