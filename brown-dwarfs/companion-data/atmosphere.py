"""Fit an empirical instrumental width and wavelength correction from tellurics.

The two public ESO SkyCalc transmissions are the *model*. Spectra are observed.
Optical depths are locally rescaled rather than fixing a site's water column.
"""
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d, median_filter

C = 299792.458


def gfilter(v, s, axis=-1):
    return gaussian_filter1d(v, s, axis=axis, mode="nearest", truncate=3.5)


def continuum(v, good, sig=55.0):
    smooth = lambda a: gfilter(a, sig)
    flux = np.where(good, v, 0.0)
    mu = smooth(flux) / np.maximum(smooth(good * 1.0), 0.0001)
    for i in range(3):
        test = good & (v > mu * 0.63) & (v < mu * 1.5)
        a = smooth(test * 1.0)
        mu = np.where(a > 0.15, smooth(np.where(test, v, 0.0)) / np.maximum(a, 0.15), mu)
    return np.maximum(mu, np.nanmedian(v[good]) * 0.05)


def parse(band=""):
    ts = []
    for k in ["dry", "wet"]:
        h = fits.getdata("raw/sky_" + band + k + ".fits", 1)
        w = h["lam"].astype(float)
        ts.append(-np.log(np.clip(h["trans"].astype(float), 1.0e-6, 1.0)))
    dt = (ts[1] - ts[0]) / 4.5
    # Do not allow round-off or changes in thermal structure to give
    # substantial negative optical depths at large extrapolations.
    water = np.maximum(dt, 0.0)
    gas = np.maximum(ts[0] - 0.5 * water, 0.0)
    return np.column_stack([w, gas, water])


class Sky:
    def __init__(self, band=""):
        self.a = parse(band)
        self.h = np.median(np.diff(C * np.log(self.a[:, 0])))

    def cut(self, x, margin=30.0):
        return self.a[
            (self.a[:, 0] > x[0] * (1 - margin / C)) & (self.a[:, 0] < x[-1] * (1 + margin / C))
        ]


def model(a, h, d, w, sig):
    tau = a[:, 1] * d + a[:, 2] * w
    tr = np.exp(-tau)
    basis = np.stack([tr, -tr * a[:, 1], -tr * a[:, 2]])
    m, gd, gw = gfilter(basis, sig / h)
    dv = np.gradient(m, h)
    ds = np.gradient(dv, h) * sig
    return np.stack([m, dv, gd, gw, ds], axis=1)


def lerp(x, z, vals):
    # Table is uniform in log wavelength, all columns share the interpolation.
    t = np.clip((x - z[0]) * (len(z) - 1) / (z[-1] - z[0]), 0, len(z) - 1.000001)
    i = t.astype(int)
    return vals[i] + (t - i)[:, None] * (vals[i + 1] - vals[i])


def gradient_prior(b, hres):
    scale = 1.0 if hres else 5.0
    return np.array([2.5 * scale, 1.0 * scale, 0.6 * scale, 0.24, 5.0, 0.35 * b[5]])


def fit_tau(
    w,
    y,
    err,
    valid,
    atm,
    width=1.50,
    air=1.1,
    niter=12,
    star=None,
    init=None,
    inflate=0.065,
    degree=2,
):
    """Penalized IRLS on continuum-filtered transmission, in topocentric nm."""
    hres = width < 3.0
    a = atm.cut(w, 40.0 if hres else 170.0)
    if len(a) < 150 or valid.sum() < 0.3 * len(w):
        return None
    x = C * np.log(w / w[0])
    z = C * np.log(a[:, 0] / w[0])
    t = np.linspace(-1, 1, len(w))
    curve = 2 * t * t - 1.0
    H = np.stack([np.ones_like(t), t, curve], axis=1)
    prior = np.array([0.0, 0.0, 0.0, max(0.7, air / 1.05), 2.0, width])
    s = gradient_prior(prior, hres)
    if degree <= 1:
        s[2] = 1.0e-6
    if degree <= 0:
        s[1] = 1.0e-6
    st = np.ones_like(y) if star is None else np.clip(star, 0.45, 2.0)
    y = y / st
    err = err / st
    wt = np.where(valid, 1 / (err ** 2 + inflate ** 2), 0.0)
    wt = np.where(np.isfinite(wt), wt, 0.0)
    y = np.where(valid, y, 0.0)
    high = lambda v: v - gfilter(v, 5.0 if hres else 4.0, axis=0)
    if init is None:
        b = prior.copy()
        # Coarse lock to the stationary pattern, independent of stellar RV.
        vv = model(a, atm.h, *b[3:])
        offsets = np.arange(-4.0 * width, 4.05 * width, width * 0.45)
        pred = np.stack([np.interp(x + v, z, vv[:, 0]) for v in offsets], axis=1)
        b[0] = offsets[np.argmin(wt @ high(y[:, None] - pred) ** 2)]
    else:
        b = np.array(init)
    for k in range(niter):
        tab = model(a, atm.h, *b[3:])
        m, dv, gd, gw, ds = lerp(x + H @ b[:3], z, tab).T
        # Project smooth throughput variations. Replace flagged pixels by the
        # current model in the high-pass filter to keep adjacent pixels useful.
        deriv = np.column_stack([H * dv[:, None], gd, gw, ds])
        vp = high(np.where(valid[:, None], np.column_stack([y - m, deriv]), 0.0))
        r, G = vp[:, 0], vp[:, 1:]
        weights = wt / (1 + (r * np.sqrt(wt) / 3.5) ** 2)
        norm = (G.T * weights) @ G + np.diag(s ** -2)
        step = np.linalg.solve(norm, G.T @ (r * weights) + (prior - b) / s ** 2)
        step = np.clip(step, -s * 1.3, s * 1.3)
        b += step
        b[3:] = np.clip(b[3:], [0.3, 0.025, width * 0.56], [2.5, 16.0, width * 1.7])
        b[:3] = np.clip(b[:3], -s[:3] * 4, s[:3] * 4)
        if np.max(abs(step) / s) < 1.0e-4:
            break
    mm, dm = lerp(x + H @ b[:3], z, model(a, atm.h, *b[3:])[:, :2]).T
    residual = high(np.where(valid, y - mm, 0.0))
    jitter = np.sqrt(np.average(residual ** 2, weights=weights))
    errors = np.sqrt(np.linalg.inv(norm).diagonal())
    return b, errors, w * np.exp((H @ b[:3]) / C), mm, dm, jitter


def pixels(y, err, mask, smooth=60.0, edge=32):
    ok = np.isfinite(y) & np.isfinite(err) & (err > 0) & (mask == 0)
    if np.count_nonzero(ok) < 200 or np.median(y[ok]) <= 0:
        return None
    v = np.where(ok, y, np.nanmedian(y[ok]))
    med = median_filter(v, size=5, mode="nearest")
    ok &= (abs(v - med) < np.maximum(7.0 * err, 0.65 * np.median(y[ok]))) & (v < np.median(v) * 5.0)
    ok[:edge] = False
    ok[-edge:] = False
    if ok.sum() < 200:
        return None
    cont = continuum(v, ok, smooth)
    sn = np.median(cont[ok] / err[ok])
    if sn < 1.0:
        return None
    ee = err / cont
    # IDP error bars may be strongly underestimated in some rows.
    ee = np.clip(ee, 0.35 / sn, 6.0 / sn)
    z = v / cont
    ok &= (z > -0.4) & (z < 1.8 + 2 * ee)
    return np.where(ok, z, 1.0), np.where(ok, ee, 1.0), ok, sn
