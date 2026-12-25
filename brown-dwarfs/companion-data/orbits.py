"""Small common Kepler and astrometry functions. Epoch is J2017.5 TCB."""
import numpy as np
import pandas as pd

from inventory import read

EPOCH = 7.5 * 365.25
JD = 2455197.5 + EPOCH
KM = 149597870.7 / 86400
YR = 365.25
MJ = 1047.35
TAU = 2.0 * np.pi


def ecc_anomaly(cycles, e):
    m = TAU * np.remainder(cycles, 1.0)
    u = m.copy()
    for _ in range(24):
        delta = (u - e * np.sin(u) - m) / (1 - e * np.cos(u))
        u -= delta
        if np.max(abs(delta)) < 1e-11:
            return u
    raise ValueError("non-convergent orbit")


def xy(t, p, e, phi):
    u = ecc_anomaly(t / p + phi, e)
    return np.cos(u) - e, np.sqrt(1.0 - e * e) * np.sin(u)


def wave(d, p, e=0, phi=0):
    a, b = xy(d.day.to_numpy() - EPOCH, p, e, phi)
    return np.column_stack([d.u * a, d.u * b, d.v * a, d.v * b])


def scans(s):
    f = pd.read_csv("input/scans.csv", dtype={"source_id": str, "transit_id": str})
    return f[f.source_id == s].sort_values("day").reset_index(drop=True)


def nss(s):
    return next(
        (
            x
            for x in read("input/nss.csv")
            if x["source_id"] == s and x["solution_type"] == "Orbital"
        ),
        None,
    )


def design(d, degree=2, known=None, plx=True):
    t = (d.day.to_numpy() - EPOCH) / YR
    x = [d.u, d.v, t * d.u, t * d.v]
    if plx:
        x += [d.pf]
    for k in range(2, degree + 1):
        x += [t ** k * d.u, t ** k * d.v]
    x += [d.colour]
    if known is not None:
        p = float(known["period"])
        x.append(wave(d, p, float(known["eccentricity"]), -float(known["t_periastron"]) / p))
    return np.column_stack(x)


def skyz(c):
    c = np.asarray(c).reshape(-1, 2, 2)
    _, sv, vt = np.linalg.svd(c)
    z = np.sqrt(np.maximum(0, sv[:, 0] ** 2 - sv[:, 1] ** 2))[:, None] * vt[:, 1, :]
    z *= np.where(z[np.arange(len(z)), np.argmax(abs(z), axis=1)] < 0, -1.0, 1.0)[:, None]
    return z[0] if len(z) == 1 else z


def projected(c, t, p, e, phi, plx):
    """Sky position coefficient matrix to RV. The second node reverses sign."""
    z = skyz(c)
    an = ecc_anomaly(t / p + phi, e)
    speed = TAU * KM / (p * plx)
    a = -np.sin(an) * z[0] + np.cos(an) * np.sqrt(1 - e * e) * z[1]
    return speed * a / (1 - e * np.cos(an)), speed * np.linalg.norm(z) / np.sqrt(1 - e * e)


def ordinary_rv(t, p, e, tp, w):
    a = ecc_anomaly((t - tp) / p, e)
    f = np.arctan2(np.sqrt(1 - e * e) * np.sin(a), np.cos(a) - e)
    return np.cos(f + w) + e * np.cos(w)


def alpha(period, mp, mh, plx):
    return (period / YR) ** (2 / 3) * (mp + mh) ** (-2 / 3) * mp * plx / MJ ** (1 / 3)


def calc_mass(period, am, mh, plx):
    from scipy.optimize import brentq

    return brentq(lambda m: alpha(period, m, mh, plx) - am, 0, 1.0e4)


def residualize(x, y):
    q = np.linalg.qr(x, mode="reduced")[0]
    return y - q @ (q.T @ y)


def solve(x, y, s):
    w = x / s[:, None]
    a = y / s
    p = np.linalg.lstsq(w, a, rcond=None)[0]
    return p, (a - w @ p), np.linalg.inv(w.T @ w)
