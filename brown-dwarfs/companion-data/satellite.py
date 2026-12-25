"""Adapted from ../../epsilon-indi/satellite.py for per-visit timing widths."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from indi_model import EPOCH, physical

HOSTS = ("Ba", "Bb")
YEAR = 365.25
DATE_BIN = YEAR * 0.001  # precision of Chen et al. Table 3
PMIN, PMAX = 1.0, 300.0


def stability(binary, host):
    """Holman & Wiegert (1999) Eq. 1, circumstellar prograde test particle."""
    mass = binary["mass_" + host]
    mu = 1 - mass / (binary["mass_Ba"] + binary["mass_Bb"])
    e = binary["e"]
    frac = 0.464 - 0.380 * mu - 0.631 * e + 0.586 * mu * e + 0.150 * e ** 2 - 0.198 * mu * e ** 2
    radius = frac * binary["a"] / binary["parallax"]
    return dict(mu=mu, radius_au=radius, period_d=YEAR * np.sqrt(radius ** 3 * 1047.35 / mass))


def reflex(period, mass, subsystem, parallax):
    """Dark companion. The outer binary measures the total mass of each subsystem."""
    separation = ((period / YEAR) ** 2 * subsystem / 1047.35) ** (1 / 3)
    return parallax * separation * mass / subsystem


def circle(phase, node, ci):
    """Projected unit orbit as east cos/sin and north cos/sin coefficients."""
    a, b = np.cos(node), np.sin(node)
    x, y = np.cos(phase), np.sin(phase)
    return np.array(
        [a * x - b * y * ci, -a * y - b * x * ci, b * x + a * y * ci, -b * y + a * x * ci]
    )


def template(model, host, periods):
    """Design per period, projected along each scan or NACO radial/tangent axis."""
    if host not in HOSTS:
        raise ValueError("Unknown component")
    period = np.atleast_1d(periods)
    if np.any(period <= 0):
        raise ValueError("Period must be positive")
    phase = (2 * np.pi * YEAR * (model.year - EPOCH))[None, :] / period[:, None]
    c, s = np.cos(phase), np.sin(phase)
    m = model.ng
    # Relative imaging measures Bb minus Ba. Average the sinusoid over the
    # time bin printed in the paper. Gaia's timestamps are kept individually.
    width = model.n["width_d"].to_numpy()
    scale = (1 if host == "Bb" else -1) * np.sinc(np.tile(width, 2)[None, :] / period[:, None])
    for z in (c, s):
        z[:, :m] *= model.g.host.to_numpy() == host
        z[:, m:] *= scale
    return np.stack([model.u * c, model.u * s, model.v * c, model.v * s], axis=2)


def jacobian(model, p):
    cols = []
    for i, step in enumerate([1.0e-5, 1.0e-6, 1.0e-5, 1.0e-6]):
        dp = np.zeros_like(p)
        dp[i] = step
        cols.append((model.predict(p + dp) - model.predict(p - dp)) / (2 * step))
    return model.whiten(np.column_stack([*cols, model.design(p[:4])]))


def time_blocks(model, gap_days=7.0):
    b = np.cumsum(np.r_[True, np.diff(model.g.year.to_numpy()) * YEAR > gap_days]) - 1
    if not len(model.n):
        return b
    n = np.cumsum(np.r_[True, np.diff(model.n.year.to_numpy()) * YEAR > gap_days]) + b.max()
    return np.r_[b, n, n]


def tail(sample, value):
    return (1 + np.count_nonzero(sample >= value)) / (len(sample) + 1)


class Scan:
    """Profile the local 13-parameter binary at each trial. Fully refit top peaks."""

    def __init__(self, model, null, periods=None, oversample=5):
        self.model, self.null = model, null
        self.span = np.ptp(model.year) * YEAR
        count = int(np.ceil(oversample * self.span * (1 / PMIN - 1 / PMAX))) + 1
        self.period = (
            1 / np.linspace(1 / PMAX, 1 / PMIN, count) if periods is None else np.asarray(periods)
        )
        J = jacobian(model, null.p)
        if np.linalg.matrix_rank(J) != len(null.p):
            raise ValueError("Rank-deficient binary")
        self.binary = np.linalg.qr(J)[0]
        self.bank = np.empty((2, len(self.period), 4, len(model.y)), dtype=np.float32)
        for h, host in enumerate(HOSTS):
            for lo in range(0, len(self.period), 384):
                p = self.period[lo : lo + 384]
                x = template(model, host, p)
                # Whiten columns together, then eliminate the binary tangent space.
                a = model.whiten(x.transpose(1, 0, 2).reshape(len(model.y), -1))
                a -= self.binary @ (self.binary.T @ a)
                q, r = np.linalg.qr(a.reshape(len(model.y), -1, 4).transpose(1, 0, 2))
                if np.min(np.abs(np.diagonal(r, axis1=1, axis2=2))) < 1.0e-8:
                    raise ValueError("Ill-conditioned satellite template")
                self.bank[h, lo : lo + len(p)] = q.transpose(0, 2, 1)
        self.scores = self.power(null.white[:, None])[:, :, 0]

    def power(self, white):
        # One squared orthogonal projection per (host, frequency, realization).
        bank = self.bank.reshape(-1, len(self.model.y))
        z = bank @ np.ascontiguousarray(white, dtype=np.float32)
        np.square(z, out=z)
        return z.reshape(2, len(self.period), 4, -1).sum(axis=2)

    def maxima(self, white):
        tables = []
        for lo in range(0, white.shape[1], 96):
            p = self.power(white[:, lo : lo + 96])
            i = p.argmax(axis=1)
            peaks = p.max(axis=1)
            winner = peaks.argmax(axis=0)
            idx = i[winner, np.arange(len(winner))]
            tables.append(
                pd.DataFrame(
                    dict(
                        Ba=peaks[0],
                        Bb=peaks[1],
                        host=np.array(HOSTS)[winner],
                        period_d=self.period[idx],
                        gain=peaks.max(axis=0),
                    )
                )
            )
        return pd.concat(tables, ignore_index=True)

    def noise(self, rng, count, kind):
        if kind == "gaussian":
            # Unit noise here is already in the Cholesky-whitened frame.
            return rng.standard_normal((len(self.model.y), count))
        if kind != "wild":
            raise ValueError("Unrecognized null")
        blocks = time_blocks(self.model)
        leverage = (self.binary ** 2).sum(axis=1)
        sign = rng.choice([-1.0, 1.0], (blocks.max() + 1, count))
        return sign[blocks] * (self.null.white / np.sqrt(1 - leverage))[:, None]

    def calibrate(self, rng, count, kind):
        trials = self.maxima(self.noise(rng, count, kind))
        obs = self.scores.max(axis=1)
        result = {
            "draws": count,
            "threshold_99": float(np.quantile(trials.gain, 0.99, method="higher")),
            "both_hosts_fap": tail(trials.gain, obs.max()),
        }
        for i, host in enumerate(HOSTS):
            result[host] = dict(
                host_fap=tail(trials[host], obs[i]), both_hosts_fap=tail(trials.gain, obs[i])
            )
        return result, trials

    def candidates(self, number=5):
        rows = []
        for h, host in enumerate(HOSTS):
            accepted = []
            for idx in np.argsort(-self.scores[h]):
                freq = 1 / self.period[idx]
                if any(abs(other - freq) < 1 / self.span for other in accepted):
                    continue
                accepted.append(freq)
                rows.append(
                    dict(
                        host=host,
                        rank=len(accepted),
                        grid_day=1 / freq,
                        gain=float(self.scores[h, idx]),
                    )
                )
                if len(accepted) == number:
                    break
        return pd.DataFrame(rows)


def refit(model, null, host, grid_day):
    """Fit binary + four unconstrained circular sky coefficients at a local peak."""

    def evaluate(freq):
        wave = template(model, host, 1 / freq)[0]
        fit = model.fit(null.p, extra=wave)
        return fit.white @ fit.white, fit

    center = 1 / grid_day
    delta = 0.22 / (YEAR * np.ptp(model.year))
    bounds = (max(1 / PMAX, center - delta), min(1 / PMIN, center + delta))
    opt = minimize_scalar(
        lambda freq: evaluate(freq)[0], bounds=bounds, method="bounded", options={"xatol": 1.0e-10}
    )
    if not opt.success:
        raise RuntimeError("Peak refinement failed")
    initial, initial_fit = evaluate(center)
    chi, best = evaluate(opt.x)
    freq = opt.x
    if initial <= chi:
        chi, best, freq = initial, initial_fit, center
    period = 1 / freq
    binary = physical(best.p[: len(null.p)])
    alpha = np.linalg.svd(best.p[-4:].reshape(2, 2), compute_uv=False)[0]
    mass = alpha / reflex(period, 1.0, binary["mass_" + host], binary["parallax"])
    return dict(
        refined_day=period,
        nonlinear_grid_gain=null.white @ null.white - initial,
        refined_gain=null.white @ null.white - chi,
        q=best.p[3],
        alpha_mas=alpha,
        apparent_mj=mass,
        cos_E=best.p[-4],
        sin_E=best.p[-3],
        cos_N=best.p[-2],
        sin_N=best.p[-1],
    )
