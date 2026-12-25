"""Exact angular cap for each projected orbit.

Adapted from the parent brown-dwarfs/moons/orbit_limit.py. Keep all observed
coefficients and continue the null maxima from one frequency batch to the next.
"""
import numpy as np
from numba import njit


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
def update(projected, triangular, limit, lmax, momentum, tol, best):
    nf, _, count = projected.shape
    values = np.zeros(nf)
    vec = np.zeros((nf, 4))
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
            if j and gain <= best[j]:
                continue
            if j and gain > radius * radius and radius * (2 * np.sqrt(gain) - radius) <= best[j]:
                continue
            v, x, y, w, k, iterations = solve(
                triangular[i],
                a,
                b,
                c,
                d,
                limit[i],
                scale,
                momentum[i],
                best[j] if j else 0.0,
                tol * (1 + gain),
            )
            steps = max(steps, iterations)
            if v > best[j]:
                best[j] = v
            if j == 0:
                values[i] = v
                vec[i, 0], vec[i, 1], vec[i, 2], vec[i, 3] = x, y, w, k
    return values, vec, steps
