"""Bound the physical 3D astrometric reflex using a six-coefficient ellipsoid.

The first two columns of a 3D rotation, multiplied by the same semimajor
axis, are exactly the physical coefficient matrices. Unit quaternions give
a compact cover independent of the choice of Euler angle conventions.
"""
import numpy as np
from numba import njit
from scipy.stats import chi2

H = chi2.ppf(0.99, 6)
RTOL = 5.0e-4


@njit
def orientation(q, w):
    """First two columns, row-major. Input q need not have unit length."""
    a, b, c, d = q
    n = a * a + b * b + c * c + d * d
    w[0] = (a * a + b * b - c * c - d * d) / n
    w[1] = 2.0 * (b * c - a * d) / n
    w[2] = 2.0 * (b * c + a * d) / n
    w[3] = (a * a - b * b + c * c - d * d) / n
    w[4] = 2.0 * (b * d - a * c) / n
    w[5] = 2.0 * (c * d + a * b) / n


@njit
def linear_form(u, T):
    """q' T q = (q' q) u' w(q) for the rotation columns w(q)."""
    T[0, 0] = u[0] + u[3]
    T[1, 1] = u[0] - u[3]
    T[2, 2] = -T[1, 1]
    T[3, 3] = -T[0, 0]
    T[0, 1] = T[1, 0] = u[5]
    T[0, 2] = T[2, 0] = -u[4]
    T[0, 3] = T[3, 0] = u[2] - u[1]
    T[1, 2] = T[2, 1] = u[2] + u[1]
    T[1, 3] = T[3, 1] = u[4]
    T[2, 3] = T[3, 2] = u[5]


@njit
def reject(q, fixed, width, T, lo, hi, support):
    """Exclude a whole orientation box with one separating hyperplane.

    The ellipsoid implies alpha * u'w <= support. If support >= 0
    consider the lower end of the radius interval. A strictly positive
    lower bound for lo*u'w - support then forces u'w > 0. For negative
    support check hi instead. This covers every radius between the ends.
    """
    test = lo if support >= 0 else hi
    value = 0.0
    error = 0.0
    norm = 0.0
    for j in range(4):
        d = 0.0
        for k in range(4):
            v = test * T[j, k] - (support if j == k else 0.0)
            d += v * q[k]
            norm += abs(v)
            if j != fixed and k != fixed:
                # Positive diagonal terms cannot lower the quadratic.
                if k != j or v < 0.0:
                    error += width * width * abs(v)
        value += q[j] * d
        if j != fixed:
            error += 2.0 * width * abs(d)
    return value > error + 1.0e-10 * max(1.0e-8, norm)


@njit
def search(Q, b, h, upper, tol, budget, warm=None):
    """Branch over four orientation charts. Return a feasible lower witness.

    Represent a quaternion by choosing a component of largest absolute
    value, normalizing that component to +1. The other three lie in [-1,1].
    The quadratic along a ray gives a candidate lower bound at the center.
    A support inequality prunes the rest of each box above that radius.
    """
    B = np.zeros(6)
    base = -h
    for j in range(6):
        for k in range(6):
            B[j] += Q[j, k] * b[k]
        base += B[j] * b[j]
    nboxes = 0
    depth = 0
    w = np.zeros(6)
    opt = np.zeros(6)
    u = np.zeros(6)
    T = np.zeros((4, 4))
    z = np.zeros(6)
    q = np.empty(4)
    # Stack holds one chart at a time. At most seven pending siblings
    # per subdivision level, with a generous numerical-depth safeguard.
    stack = np.zeros((432, 5))
    best = -1.0
    if warm is not None:
        t = 0.0
        a = 0.0
        for j in range(6):
            t += warm[j] * B[j]
            for k in range(6):
                a += warm[j] * Q[j, k] * warm[k]
        disc = t * t - a * base
        if disc >= 0.0 and t + np.sqrt(disc) > 0.0:
            best = (t + np.sqrt(disc)) / a
            for j in range(6):
                opt[j] = warm[j] * best
    # Deterministic initial rays include both face-on orientations.
    for fixed in range(4):
        for idx in range(729):
            d = idx
            for j in range(4):
                if j == fixed:
                    q[j] = 1.0
                else:
                    q[j] = 0.25 * (d % 9 - 4)
                    d = d // 9
            orientation(q, w)
            a = 0.0
            t = 0.0
            for j in range(6):
                t += w[j] * B[j]
                for k in range(6):
                    a += w[j] * Q[j, k] * w[k]
            disc = t * t - a * base
            if disc < 0.0:
                continue
            upper_ray = (t + np.sqrt(disc)) / a
            if upper_ray > best and upper_ray >= 0.0:
                best = upper_ray
                for k in range(6):
                    opt[k] = best * w[k]

    for fixed in range(4):
        stack[0, :] = 0.0
        stack[0, fixed] = 1.0
        n = 1
        while n > 0:
            n -= 1
            level = int(stack[n, 4])
            for j in range(4):
                q[j] = stack[n, j]
            nboxes += 1
            depth = max(depth, level)
            if nboxes > budget or level >= 56:
                return best, upper, opt, nboxes, depth, False
            width = 0.5 ** level
            orientation(q, w)
            a = 0.0
            t = 0.0
            for j in range(6):
                z[j] = 0.0
                for k in range(6):
                    z[j] += Q[j, k] * w[k]
                a += w[j] * z[j]
                t += w[j] * B[j]
            disc = t * t - a * base
            if disc >= 0.0:
                upper_ray = (t + np.sqrt(disc)) / a
                if upper_ray > best and upper_ray >= 0.0:
                    best = upper_ray
                    for k in range(6):
                        opt[k] = best * w[k]
            lo = max(0.0, best * (1.0 + tol))
            if lo >= upper:
                return best, upper, opt, nboxes, depth, True
            # The ellipsoid gradient at the closest point along this
            # radius interval supplies a valid separating direction.
            point = min(upper, max(lo, t / a))
            s = 0.0
            dist = 0.0
            for j in range(6):
                u[j] = z[j] * point - B[j]
                s += u[j] * b[j]
                dist += u[j] * (w[j] * point - b[j])
            support = s + np.sqrt(h * max(0.0, dist))
            support += 1.0e-9 * max(1.0e-7, abs(s), np.sqrt(h * abs(dist)))
            linear_form(u, T)
            if reject(q, fixed, width, T, lo, upper, support):
                continue
            # Subdivide only when a larger radius has not been excluded.
            for i in range(8):
                bit = 1
                for j in range(4):
                    if j == fixed:
                        stack[n, j] = 1.0
                    else:
                        stack[n, j] = q[j] + (0.5 * width if i & bit else -0.5 * width)
                        bit *= 2
                stack[n, 4] = level + 1
                n += 1
    return best, min(upper, max(0.0, best * (1.0 + tol))), opt, nboxes, depth, True


def bound(Q, b, upper, h=H, tol=RTOL, warm=None):
    """Upper is any independent upper bound for the six-coordinate region."""
    if warm is not None:
        W = warm.reshape(3, 2)
        np.testing.assert_allclose(W.T @ W, np.eye(2), atol=1.0e-9)
    best, a, v, n, d, done = search(Q, b, h, upper, tol, 5000000, warm)
    if not done:
        raise ArithmeticError(("Orientation subdivision incomplete", n, d, best, a))
    if best < 0.0:
        return dict(status="empty", boxes=n, depth=d, tolerance=tol)
    assert best <= a + 1.0e-8 and best > 0.0
    W = v.reshape(3, 2) / best
    np.testing.assert_allclose(W.T @ W, np.eye(2), atol=1.0e-9)
    delta = (v - b) @ Q @ (v - b)
    np.testing.assert_allclose(delta, h, rtol=2.0e-7)
    out = dict(
        status="bounded",
        boxes=n,
        depth=d,
        tolerance=tol,
        upper=a,
        witness=best,
        gap=1.0 - best / a,
        witness_delta=delta,
    )
    out.update({"w" + str(i): z for i, z in enumerate(v)})
    return out
