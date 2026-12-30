"""One common 3-D reflex orbit. The two columns of the displacement in
eccentric-anomaly coordinates must have equal length and zero inner product.
Angles are in radians internally. Sky offsets in microarcseconds. RVs in m/s.
"""
import numpy as np

KFAC = 2 * np.pi * 149597870700.0 / 86400.0
from scipy.optimize import least_squares
from functools import lru_cache

TWOPI = 2 * np.pi


def Esolve(M, e):
    # Reduce before iteration. Bisection fallback for extreme eccentricity.
    M = (np.asarray(M) + np.pi) % (2 * np.pi) - np.pi
    e = np.asarray(e)
    E = M + 0.85 * np.sign(np.sin(M)) * e
    for _ in range(13):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E -= d
        if np.max(abs(d)) < 3e-13:
            break
    if np.max(abs(E - e * np.sin(E) - M)) > 5e-12:
        lo = M - e
        hi = M + e
        for _ in range(53):
            E = (lo + hi) / 2
            test = E - e * np.sin(E) < M
            lo = np.where(test, E, lo)
            hi = np.where(test, hi, E)
    assert np.max(abs(E - e * np.sin(E) - M)) < 3.0e-10
    return E


def sky(inc, Om, w):
    """Radians in, [B,A,G,F] out. Orientation of the luminous primary."""
    s = np.sin(Om)
    c = np.cos(Om)
    si = np.sin(w)
    co = np.cos(w)
    ci = np.cos(inc)
    return np.stack(
        [s * co + c * si * ci, c * co - s * si * ci, -s * si + c * co * ci, -c * si - s * co * ci],
        axis=-1,
    )


def nominal(r, sign=1):
    inc, Om, w = np.radians([r.inc, r.node, r.omega])
    return (
        1.0e3
        * r.alpha
        * np.r_[sky(inc, Om, w), sign * np.sin(inc) * np.array([np.cos(w), np.sin(w)])]
    )


def triad(q):
    # Periastron, 90 degrees later in eccentric anomaly (before sqrt factor).
    return np.array([[q[0], q[2]], [q[1], q[3]], [q[5], q[4]]])


def angles(q, P, e, plx):
    m = triad(q)
    a = np.linalg.norm(m[:, 0])
    np.testing.assert_allclose(m.T @ m, np.eye(2) * a ** 2, atol=max(1.0, a * a) * 2e-9)
    si = np.hypot(q[4], q[5]) / max(1e-20, a)
    ci = (q[1] * q[2] - q[0] * q[3]) / max(1.0e-40, a * a)
    inc = np.arctan2(si, ci)
    w = np.arctan2(q[5], q[4])
    Om = np.arctan2(q[0] * np.cos(w) - q[2] * np.sin(w), q[1] * np.cos(w) - q[3] * np.sin(w))
    if a > 1.0e-6:
        np.testing.assert_allclose(q[:4], a * sky(inc, Om, w), atol=max(1, a) * 1.0e-7)
    return dict(
        alpha_mas=a / 1000,
        inc=np.degrees(inc),
        node=np.degrees(Om) % 360,
        omega=np.degrees(w) % 360,
        K=KFAC * a * si / (plx * 1.0e3 * P * np.sqrt(1 - e * e)),
    )


def basis(x, y, h, jac=True):
    """Two stereographic charts for angular momentum. Linear combinations
    solve for the scale and arbitrary argument of pericentre in this plane.
    h = +/-1 chooses the hemisphere of the chart centre. Face-on fits are regular.
    """
    d = 1.0 + x * x + y * y
    v = np.array([x, y, 1.0])
    p = (2.0 / d) * v
    A = np.array([1.0, 0.0, 0.0]) - x * p
    B = np.array([0.0, 1.0, 0.0]) - y * p

    def design(e, b):
        a, c, z = e
        g, f, u = b
        return np.array(
            [[a, g], [h * c, h * f], [g, -a], [h * f, -h * c], [h * u, -h * z], [h * z, h * u]]
        )

    D = design(A, B)
    if not jac:
        return D
    u = (2.0 / d) * A
    w = (2.0 / d) * B
    return D, design(-p - x * u, -y * u), design(-x * w, -p - y * w)


def locate(q):
    T = triad(q)
    t = np.cross(T[:, 0], T[:, 1])
    t /= np.linalg.norm(t)
    h = 1 if t[2] >= 0 else -1
    return h, np.array([t[0], h * t[1]]) / (1.0 + abs(t[2]))


def ephemeris(r):
    return np.array([r.P, r.e, -TWOPI * r.t0 / r.P])


def dynamical(t, par, plx, velocity=False, jac=False):
    """Return two time factors and their P, e, M0 derivatives.
    The radial coefficients multiply q[4:] = (a sin i cos w, a sin i sin w).
    """
    P, e, M = par
    L = TWOPI * t / P
    E = Esolve(L + M, e)
    c, s = np.cos(E), np.sin(E)
    root = np.sqrt(1.0 - e * e)
    d = 1.0 - e * c
    if velocity:
        fac = KFAC / (1000.0 * plx * P * d)
        f = fac * root * c
        g = -fac * s
    else:
        f = c - e
        g = root * s
    if not jac:
        return np.column_stack([f, g])
    df = []
    for i, vi in enumerate([-L / d / P, s / d, 1.0 / d]):
        de = float(i == 1)
        if velocity:
            ratio = (de * c - e * s * vi) / d - float(i == 0) / P
            u = f * ratio - fac * (root * s * vi + e * c * de / root)
            v = g * ratio - fac * c * vi
        else:
            u = -s * vi - de
            v = root * c * vi - e * s * de / root
        df.append(np.column_stack([u, v]))
    return np.column_stack([f, g]), df


def sky_matrix(A, L):
    return np.c_[A[:, 0, None] * L, A[:, 1, None] * L]


def linear(F, y):
    b = np.linalg.lstsq(F, y, rcond=None)[0]
    return b, y - F @ b


class Profile:
    """Variable projection with the exact Jacobian of the projected residual."""

    def __init__(self, call, h):
        self.h = h
        self.call = call
        self.pos = None

    def evaluate(self, x):
        if self.pos is not None and np.array_equal(x, self.pos):
            return
        B, Bp = self.call(x[2:])
        D, Dx, Dy = basis(x[0], x[1], self.h)
        F = B @ D
        # F has two independent columns in all applications here.
        DF = np.stack([B @ Dx, B @ Dy] + [v @ D for v in Bp], axis=-1)
        y = self.call.y
        U, R = np.linalg.qr(F)
        pinv = np.linalg.solve(R, U.T)
        b = pinv @ y
        res = y - F @ b
        T = DF[:, 0, :] * b[0] + DF[:, 1, :] * b[1]
        V = np.einsum("j,jik->ik", res, DF)
        jac = U @ (U.T @ T) - T - pinv.T @ V
        self.pos = x.copy()
        self.err = res
        self.J = jac
        self.q = D @ b

    def residual(self, x):
        self.evaluate(x)
        return self.err

    def jacobian(self, x):
        self.evaluate(x)
        return self.J


@lru_cache(None)
def directions():
    # Overlapping quasi-uniform sphere plus face-on starts at each pole.
    out = []
    for h in [-1, 1]:
        out.append((h, np.zeros(2)))
        for i in range(40):
            x = i * np.pi * (3.0 - np.sqrt(5.0))
            cos = (i + 0.5) / 40.0
            rad = np.sqrt((1.0 - cos) / (1.0 + cos))
            out.append((h, rad * np.array([np.cos(x), np.sin(x)])))
    return out


def choose(B, y, options):
    d = np.array([basis(*p, h, False) for h, p in options])
    H = B.T @ B
    f = (B.T @ y) @ d
    S = d.transpose(0, 2, 1) @ H @ d
    b = np.linalg.solve(S, f[..., None])[..., 0]
    gain = np.sum(b * f, axis=1)
    return gain


def compress(B, y):
    Q, T = np.linalg.qr(B)
    v = Q.T @ y

    def call(x):
        return T, []

    call.y = v
    return call


def fitter(call, hh, x, bounds=(-np.inf, np.inf), n=120):
    z = Profile(call, hh)
    solution = least_squares(
        z.residual,
        x,
        jac=z.jacobian,
        bounds=bounds,
        method="trf",
        xtol=1.0e-11,
        ftol=3.0e-12,
        gtol=1.0e-9,
        x_scale="jac",
        max_nfev=n,
    )
    z.evaluate(solution.x)
    return dict(
        q=z.q.copy(),
        loss=float(z.err @ z.err),
        x=z.pos.copy(),
        nfev=solution.nfev,
        ok=solution.success,
        h=hh,
    )


def optimality(B, y, q):
    # When the Lagrangian Hessian is PSD the stationary point is a global
    # minimum for the equal-length, orthogonal-columns problem.
    S1 = np.diag([1.0, 1.0, -1.0, -1.0, -1.0, 1.0])
    S2 = np.eye(6)[[2, 3, 0, 1, 5, 4]]
    D = np.c_[S1 @ q, S2 @ q]
    H = B.T @ B
    b = B.T @ y
    l = np.linalg.lstsq(D, b - H @ q, rcond=None)[0]
    L = H + l[0] * S1 + l[1] * S2
    eps = np.linalg.norm(L @ q - b) / max(1.0e-10, np.linalg.norm(b))
    lower = np.linalg.eigvalsh(L)[0]
    return dict(stationary=eps, lambda_min=lower, psd_check=(lower >= 0 and eps < 1.0e-5))


def best_fixed(B, y, r, extra=False):
    call = compress(B, y)
    dirs = [locate(nominal(r, sign)) for sign in [1, -1]] + directions()
    starts = np.array([i for i in range(len(dirs))])
    gain = choose(call([])[0], call.y, dirs)
    selected = [0, 1, 2, 43]
    for h in [-1, 1]:
        which = starts[np.array([v[0] == h for v in dirs])]
        selected.extend(which[np.argsort(-gain[which])[: (15 if extra else 3)]])
    results = [fitter(call, *dirs[i]) for i in sorted(set(selected))]
    best = min(results, key=lambda x: x["loss"])
    q = best["q"]
    res = y - B @ q
    assert (y @ y - res @ res) >= gain.max() - 1.0e-4
    record = optimality(B, y, q)
    record.update(
        starts=len(results), repeats=sum(u["loss"] - best["loss"] < 1.0e-5 for u in results)
    )
    if not extra and (record["repeats"] < 2 or not best["ok"] or record["stationary"] > 1.0e-4):
        return best_fixed(B, y, r, True)
    return q, record
