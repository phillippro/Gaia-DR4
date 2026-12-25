"""Fit the best projected circular orbit inside an angular semimajor-axis limit.

The two sky coordinates each have sine and cosine coefficients. The operator
norm of this 2 x 2 array equals the apparent semimajor axis. At a fixed period
the weighted-least-squares objective is quadratic with a convex feasible set.
A linear upper bound on the gain checks convergence at every frequency.
"""
import hashlib
import tempfile
from pathlib import Path

import numpy as np
from numba import njit

from search import score
from survey import NOISE, SEED, draw


@njit(cache=True)
def lengths(a, b, c, d):
    return np.sqrt((a + d) ** 2 + (b - c) ** 2), np.sqrt((a - d) ** 2 + (b + c) ** 2)


@njit(cache=True)
def project(a, b, c, d, limit):
    """Frobenius projection onto an operator-norm ball, without an SVD."""
    r, s = lengths(a, b, c, d)
    if r + s <= 2 * limit:
        return a, b, c, d
    # In these orthogonal coordinates the constraint is r + s <= 2 limit.
    h = max(0.0, min(2 * limit, limit + 0.5 * (r - s)))
    u = 0.5 * h / r if r > 0 else 0.0
    v = 0.5 * (2 * limit - h) / s if s > 0 else 0.0
    i, j, k, l = (a + d) * u, (b - c) * u, (a - d) * v, (b + c) * v
    return i + k, j + l, l - j, i - k


@njit(cache=True)
def solve(r, p, q, s, t, limit, scale, momentum, better, tolerance):
    """Maximise 2 z' R x - ||R x||^2 with z=(p,q,s,t).

    Return early if the supporting plane proves a frequency cannot win.
    R is upper triangular from the baseline-projected whitened design.
    """
    d = t / r[3, 3]
    c = (s - r[2, 3] * d) / r[2, 2]
    b = (q - r[1, 2] * c - r[1, 3] * d) / r[1, 1]
    a = (p - r[0, 1] * b - r[0, 2] * c - r[0, 3] * d) / r[0, 0]
    u, v = lengths(a, b, c, d)
    if u + v <= 2 * limit:
        return p * p + q * q + s * s + t * t, a, b, c, d, 0
    x, y, w, k = project(a, b, c, d, limit)
    ax, ay, aw, ak = x, y, w, k
    val = -np.inf
    aa, bb, cc, dd = x, y, w, k
    # Near a one-year period the projected design can be nearly degenerate
    # with parallax. Allow more steps without relaxing the duality-gap test.
    for step in range(400000):
        j = r[0, 0] * x + r[0, 1] * y + r[0, 2] * w + r[0, 3] * k
        m = r[1, 1] * y + r[1, 2] * w + r[1, 3] * k
        n = r[2, 2] * w + r[2, 3] * k
        o = r[3, 3] * k
        i0 = p - j
        i1 = q - m
        i2 = s - n
        i3 = t - o
        g0 = r[0, 0] * i0
        g1 = r[0, 1] * i0 + r[1, 1] * i1
        g2 = r[0, 2] * i0 + r[1, 2] * i1 + r[2, 2] * i2
        g3 = r[0, 3] * i0 + r[1, 3] * i1 + r[2, 3] * i2 + r[3, 3] * i3
        # Score the last feasible projection, with a valid tangent bound
        # at the extrapolated point even when it lies outside the ball.
        square = j * j + m * m + n * n + o * o
        j0 = r[0, 0] * ax + r[0, 1] * ay + r[0, 2] * aw + r[0, 3] * ak
        j1 = r[1, 1] * ay + r[1, 2] * aw + r[1, 3] * ak
        j2 = r[2, 2] * aw + r[2, 3] * ak
        j3 = r[3, 3] * ak
        current = j0 * (2 * p - j0) + j1 * (2 * q - j1) + j2 * (2 * s - j2) + j3 * (2 * t - j3)
        if current > val:
            val, aa, bb, cc, dd = current, ax, ay, aw, ak
        ux, vx = lengths(g0, g1, g2, g3)
        upper = square + 2 * limit * max(ux, vx)
        if upper <= max(better, val) + tolerance:
            return val, aa, bb, cc, dd, step + 1
        xx, yy, ww, kk = project(
            x + scale * g0, y + scale * g1, w + scale * g2, k + scale * g3, limit
        )
        # Accelerated projected gradient step for a strongly convex quadratic.
        x = xx + momentum * (xx - ax)
        y = yy + momentum * (yy - ay)
        w = ww + momentum * (ww - aw)
        k = kk + momentum * (kk - ak)
        ax, ay, aw, ak = xx, yy, ww, kk
    raise ArithmeticError("Failed to bound the constrained likelihood")


@njit(cache=True)
def maxima(projected, triangular, limit, lmax, momentum, tol):
    nf, _, count = projected.shape
    best = np.zeros(count)
    arg = np.zeros(count, np.int64)
    vec = np.zeros((count, 4))
    steps = 0
    for i in range(nf):
        # Operator norm <= L implies Frobenius norm <= sqrt(2) L.
        # Hence no projected signal can have weighted norm above radius.
        radius = np.sqrt(2 * lmax[i]) * limit[i]
        scale = 1.0 / lmax[i]
        for j in range(count):
            a = projected[i, 0, j]
            b = projected[i, 1, j]
            c = projected[i, 2, j]
            d = projected[i, 3, j]
            gain = a * a + b * b + c * c + d * d
            if gain <= best[j]:
                continue
            if gain > radius * radius and radius * (2 * np.sqrt(gain) - radius) <= best[j]:
                continue
            v, x, y, w, k, iterations = solve(
                triangular[i], a, b, c, d, limit[i], scale, momentum[i], best[j], tol * (1 + gain)
            )
            steps = max(steps, iterations)
            if v > best[j]:
                best[j] = v
                arg[j] = i
                vec[j, 0], vec[j, 1], vec[j, 2], vec[j, 3] = x, y, w, k
    return best, arg, vec, steps


def basis(scan):
    """Double precision QR of each four-column orbit, conditional on the baseline."""
    n = len(scan.t)
    freq = scan.freq
    q = np.empty((len(freq), 4, n))
    r = np.empty((len(freq), 4, 4))
    u, v = scan.data[["u", "v"]].to_numpy().T / scan.sigma
    for i in range(0, len(freq), 384):
        sl = slice(i, i + 384)
        phi = 2 * np.pi * freq[sl, None] * scan.t
        a, b = np.cos(phi), np.sin(phi)
        data = np.stack([u * a, u * b, v * a, v * b], axis=2)
        design = scan.resid(data.transpose(1, 0, 2).reshape(n, -1))
        bank, r[sl] = np.linalg.qr(design.reshape(n, -1, 4).transpose(1, 0, 2))
        q[sl] = bank.transpose(0, 2, 1)
    sv = np.linalg.svd(r, compute_uv=False)
    if np.any(sv[:, 3] <= 1.0e-7 * sv[:, 0]):
        raise ArithmeticError("Singular projected orbit")
    momentum = (sv[:, 0] - sv[:, 3]) / (sv[:, 0] + sv[:, 3])
    return q.reshape(-1, n), r, sv[:, 0] ** 2, momentum


def best_fit(scan, limit, system):
    q, r, eig, momentum = system
    projections = (q @ scan.z).reshape(-1, 4, 1)
    gain, arg, coef, steps = maxima(projections, r, limit, eig, momentum, 1.0e-11)
    return int(arg[0]), float(gain[0]), coef[0], steps


def simulate(scan, limit, system, noise, chunk=128):
    q, r, eig, momentum = system
    z = scan.resid(noise)
    peaks = []
    for i in range(0, z.shape[1], chunk):
        trial = np.ascontiguousarray(z[:, i : i + chunk])
        projected = (q @ trial).reshape(len(limit), 4, -1)
        vals = maxima(projected, r, limit, eig, momentum, 1.0e-9)[0]
        peaks.append(vals)
    return score(np.concatenate(peaks) / np.sum(z * z, axis=0), scan.df0)


def calibrate(root, scan, sid, group, n, limit, system):
    h = hashlib.sha256()
    for file in ("orbit_limit.py", "epochs.py", "search.py", "survey.py"):
        h.update(Path(__file__).with_name(file).read_bytes())
    for arr in (
        [SEED, n, group[0], group[2]],
        group[1],
        scan.t,
        scan.freq,
        scan.sigma,
        scan.x,
        scan.z,
        limit,
    ):
        h.update(np.ascontiguousarray(arr).tobytes())
    folder = root / "optimal"
    folder.mkdir(exist_ok=True)
    path = folder / (sid + "-" + h.hexdigest()[:16] + ".npz")
    if path.exists():
        with np.load(path, allow_pickle=False) as saved:
            return {k: saved[k] for k in NOISE}
    trials = {k: simulate(scan, limit, system, draw(scan, sid, group, k, n)) for k in NOISE}
    with tempfile.NamedTemporaryFile(dir=folder, suffix=".part.npz", delete=False) as handle:
        np.savez(handle, **trials)
    Path(handle.name).replace(path)
    return trials


def arbitrary_signal_bound(scan, axis):
    """Upper bound for any waveform with unprojected AL displacement <= axis.

    Refit the baseline. Relax the waveform to independent bounded displacements,
    using a valid affine upper bound at every projected gradient step.
    """
    u, v = scan.data[["u", "v"]].to_numpy().T
    limit = axis * np.hypot(u, v) / scan.sigma
    x = np.zeros_like(limit)
    upper = scan.chi
    for _ in range(128):
        w = scan.resid(x)
        grad = scan.z - w
        upper = min(upper, w @ w + 2 * np.dot(limit, np.abs(grad)))
        if upper - (2 * scan.z @ x - w @ w) < 1.0e-10 * (1 + scan.chi):
            break
        x = np.clip(x + grad, -limit, limit)
    return upper
