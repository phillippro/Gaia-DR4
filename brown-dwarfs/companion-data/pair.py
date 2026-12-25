"""Common interfaces to the two absolute time series and their matched differences."""
import numpy as np
import pandas as pd
from astropy.time import Time

from inventory import FOCUS, read
from orbits import EPOCH, JD, TAU, design, nss, scans, wave


def info(sid):
    return next(r for r in read("input/search.csv") if r["source_id"] == sid)


def binary(sid):
    if sid == info(FOCUS[1])["companion_id"]:
        # 20.9 d eclipsing pair in 2M1510. Same approximate conjunction as
        # ../moons/paired_astrometry.py. Four amplitudes are free sky parameters.
        p, e, theta = 20.897782, 0.309, np.deg2rad(-90.0 + 89.9)
        E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(theta / 2), np.sqrt(1 + e) * np.cos(theta / 2))
        tp = (
            Time(2457961.53520 - p * (E - e * np.sin(E)) / TAU, format="jd", scale="tdb").tcb.jd
            - JD
        )
        p = p / (1.0 - 1.550519768e-8)
        return p, e, -tp / p
    r = nss(sid)
    if r is None:
        return None
    return (
        float(r["period"]),
        float(r["eccentricity"]),
        -float(r["t_periastron"]) / float(r["period"]),
    )


def target_pair(sid):
    ref = info(sid)["companion_id"]
    return scans(sid), scans(ref), binary(ref)


def absolute(sid, paired=True, other=True, rescale=True):
    a, b, m = target_pair(sid)
    n = len(a)
    x = design(a)
    if not paired:
        return a, x, np.arange(n)
    z = design(b, degree=1 if other and m and m[0] > 300 else 2)
    if m and other:
        z = np.column_stack([z, wave(b, *m)])
    if rescale:
        for series, trend in [(a, x), (b, z)]:
            a0 = Projection(series, trend, np.arange(len(series)))
            series["sigma"] *= np.sqrt(a0.chi / a0.df)
    mat = np.zeros((n + len(b), x.shape[1] + z.shape[1] - 1))
    mat[:n, : x.shape[1]] = x
    mat[n:, x.shape[1] :] = np.delete(z, 4, axis=1)
    mat[n:, 4] = z[:, 4]
    return pd.concat([a, b], ignore_index=True), mat, np.arange(n)


def relative(sid, other=True):
    a, b, m = target_pair(sid)
    s = pd.read_csv(
        "input/relative_visits.csv",
        dtype={"source_id": str, "transit_id": str, "reference_transit_id": str},
    )
    s = s[s.source_id == sid].reset_index(drop=True)
    assert len(s) > 0 and s.transit_id.is_unique and s.reference_transit_id.is_unique
    d = a.set_index("transit_id", drop=False).loc[s.transit_id].reset_index(drop=True)
    r = b.set_index("transit_id", drop=False).loc[s.reference_transit_id].reset_index(drop=True)
    assert np.allclose(d.y - r.y, s.raw_difference_mas, atol=1.0e-7)
    d = d.assign(y=s.raw_difference_mas + s.correction_mas, sigma=s.sigma_mas)
    x = np.column_stack([design(d), r.colour])
    if m and other:
        x = np.column_stack([x, wave(r, *m)])
    return d, x, r


class Projection:
    """Evaluate many target orbits against one nuisance design, in mas."""

    def __init__(self, d, x, idx):
        s = d.sigma.values
        a = x / s[:, None]
        assert np.linalg.matrix_rank(a) == x.shape[1]
        q = np.linalg.qr(a, mode="reduced")[0]
        r = d.y.values / s
        r -= q @ (q.T @ r)
        self.df = len(s) - x.shape[1]
        self.chi = r @ r
        self.y = r[idx] / s[idx]
        self.q = q[idx] / s[idx, None]
        self.var = 1 / s[idx] ** 2
        self.d = d.iloc[idx].reset_index(drop=True)
        self.t = self.d.day.values - EPOCH
        self.u = self.d.u.values
        self.v = self.d.v.values

    def gain(self, sky):
        # Reduction in chi-square after re-fitting all nuisance parameters
        w = sky @ self.q
        return 2 * (sky @ self.y) - np.sum(sky ** 2 * self.var, axis=1) + np.sum(w * w, axis=1)

    def fixed(self, p, e, ph, c):
        return self.gain((wave(self.d, p, e, ph) @ c)[None, :])[0]


def projections(sid):
    d, x, r = relative(sid)
    return {
        "pair": Projection(*absolute(sid)),
        "single": Projection(*absolute(sid, False)),
        "difference": Projection(d, x, np.arange(len(d))),
    }
