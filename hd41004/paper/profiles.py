"""Image models following the repository pilots epsf.py and twoD.py.

The two implementations use a common six-parameter loop. No IO at import.
Widths are stretch factors for the empirical model, core widths in samples
for the integrated Gaussian model. Both use normalized detector windows.
"""
import numpy as np
from scipy.ndimage import map_coordinates, gaussian_filter, spline_filter
from scipy.special import ndtr


def center(Z):
    s = Z.sum(1)
    k = np.clip(s.argmax(1), 1, s.shape[1] - 2)
    L, C, R = np.log(
        np.maximum(0.00001, s[np.arange(len(Z))[:, None], k[:, None] + np.arange(-1, 2)])
    ).T
    return k + np.clip(0.5 * (R - L) / np.maximum(0.1, 2 * C - L - R), -0.7, 0.7)


def train(Z, cx):
    """Subpixel binning and smoothed normalized convolution at 6x sampling."""
    cy = center(Z)
    m = Z.shape[2]
    n = 6
    lim = 12 * n
    sz = 2 * lim + 1
    ax = np.broadcast_to(np.arange(18)[None, :, None] - cx[:, None, None], Z.shape)
    ay = np.broadcast_to(np.arange(m)[None, None, :] - cy[:, None, None], Z.shape)
    ii = np.rint(ax * n).astype(int) + lim
    jj = np.rint(ay * n).astype(int) + lim
    ind = (np.clip(ii, 0, sz - 1) * sz + np.clip(jj, 0, sz - 1)).ravel()

    def smooth(a):
        return gaussian_filter(
            np.bincount(ind, weights=a.ravel(), minlength=sz ** 2).reshape(sz, sz), 0.85
        )

    return spline_filter(smooth(Z) / np.maximum(smooth(np.ones_like(Z)), 0.01))


def profile(ps, dx, dy):
    a, b = np.broadcast_arrays(dx, dy)
    return map_coordinates(ps, [a * 6 + 72, b * 6 + 72], order=3, prefilter=False)


def gaussian(d, s):
    return ndtr((d + 0.5) / s) - ndtr((d - 0.5) / s)


def fit(Z, guess, dh=None, ac=None, ps=None, q=0.0):
    """Return parameters and normalized model. ps=None selects the analytic pilot."""
    m = Z.shape[2]
    x = np.arange(18)[None, :, None]
    y = np.arange(m)[None, None, :]
    if q:
        dh, ac = dh[:, None, None], ac[:, None, None]

    def func(p):
        xx, yy, sx, sy, flux, bg = p.T[:, :, None, None]

        def ev(dx, dy):
            if ps is not None:
                return profile(ps, dx / sx, dy / sy)
            return (
                0.68 * gaussian(dx, sx) + 0.21 * gaussian(dx, 1.48) + 0.11 * gaussian(dx, 4)
            ) * (0.85 * gaussian(dy, sy) + 0.15 * gaussian(dy, 1.8 * m / 12))

        z = ev(x - xx, y - yy)
        if q:
            z += q * ev(x - xx - dh, y - yy - ac)
        return flux * z + bg

    ax = guess
    z = ax * 0
    if ps is None:
        ay = Z.sum(1).argmax(1)
        p = np.c_[ax, ay, z + 0.67, z + 0.76 * m / 12, z + 1, z]
        low = np.c_[ax - 0.9, ay - 1, z + 0.45, z + 0.30 * m / 12, z + 0.6, z - 0.001]
        high = np.c_[ax + 0.9, ay + 1, z + 1, z + 1.4 * m / 12, z + 1.4, z + 0.001]
        iterations, step = 9, 0.0001
    else:
        ay = center(Z)
        p = np.c_[ax, ay, z + 1, z + 1, z + 1, z]
        low = np.c_[ax - 0.9, ay - 0.9, z + 0.75, z + 0.7, z + 0.6, z - 0.001]
        high = np.c_[ax + 0.9, ay + 0.9, z + 1.3, z + 1.4, z + 1.4, z + 0.001]
        iterations, step = 6, 0.001
    for _ in range(iterations):
        pred = func(p)
        W = np.maximum(pred, 0.001) ** -0.5
        J = np.stack(
            [((func(p + e * step) - pred) / step * W).reshape(len(Z), -1) for e in np.eye(6)],
            axis=2,
        )
        res = ((Z - pred) * W).reshape(len(Z), -1, 1)
        dp = (np.linalg.pinv(J) @ res)[:, :, 0]
        p = np.clip(p + dp, low, high)
    return p, func(p)
