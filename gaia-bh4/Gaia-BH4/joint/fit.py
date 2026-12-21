import numpy as np, ctypes as ct, sys, emcee
from scipy.optimize import least_squares
from scipy.special import logsumexp
from numpy import pi, cos, sin, sqrt, log

num = int(sys.argv[1])
A = np.loadtxt("a" + str(num))
V = np.loadtxt("v" + str(num))
if "norvs" in sys.argv:
    V = V[V[:, 3] > 0]
if "allrv" in sys.argv:
    from astropy.table import Table
    from astropy.time import Time
    import glob

    t = Table.read(glob.glob("data/r608*")[0], format="votable")
    ok = np.isfinite(
        t["radial_velocity"].filled(np.nan) + t["radial_velocity_error"].filled(np.nan)
    ) & (t["radial_velocity_error"].filled(0) > 0)
    t = t[ok]
    V = np.array(
        [
            Time(t["obs_time_rv"] + 2455197.5, format="jd", scale="tcb").tdb.jd
            - 2458000,
            t["radial_velocity"],
            t["radial_velocity_error"],
            np.zeros(len(t)),
        ]
    ).T
t, th, pf, y, er, _ = A.T
T = np.r_[t, V[:, 0]]
na = len(t)
lib = ct.CDLL("./qk.so")
func = lib.calc
ptr = np.ctypeslib.ndpointer(dtype="float64", flags="C_CONTIGUOUS")
func.argtypes = [ct.c_int] * 3 + [ptr] * 4 + [ct.c_double] * 2
func.restype = None


def orbit(q, d=0, r=0):
    q = np.ascontiguousarray(np.atleast_2d(q), dtype=float)
    z = np.empty((len(q), len(T), 3))
    m = np.empty((len(q), 5))
    func(len(T), len(q), num, T, q, z, m, d, r)
    return z, m


X = np.c_[sin(th), cos(th), t * sin(th) / 365.25, t * cos(th) / 365.25]
H = np.eye(4) / 100**2
groups = [V[:, 3] == j for j in np.unique(V[:, 3])]


# normal priors for AL and RV offsets, prior sd 100 mas or mas/yr and 300 km/s
def like(q, d=0, r=0, res=False):
    z, meta = orbit(q, d, r)
    a = y - q[:, 7, None] * (pf + z[:, :na, 0] * sin(th) + z[:, :na, 1] * cos(th))
    var = er**2 + np.exp(2 * q[:, 9, None])
    W = X.T[None, :, :] / var[:, None, :]
    F = W @ X + H
    b = np.linalg.solve(F, W @ a[:, :, None])
    al = a - (X @ b)[:, :, 0]
    chi = (al**2 / var).sum(1) + (b[:, :, 0] ** 2).sum(1) / 100**2
    L = chi + log(2 * pi * var).sum(1) + np.linalg.slogdet(F)[1] + 8 * log(100.0)
    R = V[:, 1] - z[:, na:, 2]
    out = [al / np.sqrt(var), b[:, :, 0] / 100]
    for g in groups:
        j = int(V[g, 3][0])
        v = V[g, 2] ** 2 + (
            np.exp(2 * q[:, 10, None])
            if j == 0
            else (np.exp(2 * q[:, 11, None]) if num == 22 or j == 2 else 0.0)
        )
        v = np.atleast_2d(v)
        f = (1 / v).sum(1) + 1 / 300**2
        gam = (R[:, g] / v).sum(1) / f
        dr = (R[:, g] - gam[:, None]) / sqrt(v)
        L += (
            np.sum(dr**2 + log(2 * pi * v), axis=1) + (gam / 300) ** 2 + log(f * 300**2)
        )
        out.extend([dr, gam[:, None] / 300])
    if res:
        return np.hstack(out)
    return -L / 2


if num == 1:
    init = [
        185.387,
        1986.493,
        0.43230,
        0.28814,
        65.378,
        -0.57,
        1.66,
        2.06,
        0.93,
        -3,
        1.0,
        -5.5,
    ]
    lo = [180, 1900, 0, -pi, 20, -0.98, 0, 0.5]
    hi = [190, 2070, 0.89, pi, 110, 0.98, 2 * pi, 4]
    sm = 0.08
elif num == 22:
    init = [104.1988, 19.60, 0.709, 4.875, 136, 0.25, 0.404, 0.98, 0.93, -3, 1.0, -2]
    lo = [103, -30, 0, pi, 50, -0.95, -pi / 2, 0.2]
    hi = [105, 70, 0.89, 2 * pi, 230, 0.95, 3 * pi / 2, 2]
    sm = 0.06
else:
    init = [1.877795, 2.464, -0.019, -0.025, 318, -0.14, 5.994, 1.26, 1.12, -3, 2.5, -2]
    lo = [1.877, 0, -0.35, -0.35, 200, -0.94, pi, 0.5]
    hi = [1.8785, 2 * pi, 0.35, 0.35, 450, 0.94, 3 * pi, 2]
    sm = 0.04
init = np.array(init)
lo = np.array(lo)
hi = np.array(hi)
mu = init[8:]
sd = np.array([sm, 1.0, 1.0, 1.0])


def lp(q, d=0, r=0):
    ok = ((q[:, :8] > lo) & (q[:, :8] < hi)).all(1) & (q[:, 8] > 0.1)
    l = np.full(len(q), -np.inf)
    if ok.any():
        l[ok] = (
            like(q[ok], d, r)
            - 0.5 * (((q[ok, 8:] - mu) / sd) ** 2).sum(1)
            - log(hi - lo).sum()
            - log(sd * sqrt(2 * pi)).sum()
        )
    return l


def best():
    def cost(x):
        return like(np.r_[x, init[9:]][None, :], res=True)[0].tolist() + [
            (x[8] - mu[0]) / sm
        ]

    fit = least_squares(
        cost, init[:9], bounds=(np.r_[lo, 0.2], np.r_[hi, 2]), x_scale="jac", ftol=1e-11
    )
    q = np.r_[fit.x, init[9:]]
    print(
        num,
        fit.cost,
        q,
        orbit(q, 1, 1)[1],
        np.std(fit.fun[:na]),
        np.round(fit.fun[na + 4 : na + 12], 2),
        flush=True,
    )
    return q, np.linalg.inv(fit.jac.T @ fit.jac)


if __name__ == "__main__":
    best()
