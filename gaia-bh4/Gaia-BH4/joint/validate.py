from fit import *
import fit
from scipy.integrate import solve_ivp

x, _ = best()
fit.T = np.linspace(0, x[0] * 1.2, 140, dtype=float)
fit.T += x[1] if num != 4 else 0
z, mm = orbit(x, 1, 0)
# integrate relative motion in the orbital plane at pericentre
c = 299792.458
GM = 1.32712440018e11
AU = 149597870.7
P, tp, e, w, K, ci, O, par, m = x[:9]
b = mm[0, 0]
B = b / (b + m)
eta = B * (1 - B)
mu = GM * (m + b)
n = 2 * pi / P / 86400
if num == 4:
    e = np.hypot(x[2], x[3])
    w = np.arctan2(x[3], x[2]) + 2 * pi
    tp = (w - x[1]) * P / (2 * pi)
    fit.T += tp
    z, mm = orbit(x, 1, 0)
    # periapsis may differ by 2pi k, use same branch
    w -= 2 * pi
    tp = (w - x[1]) * P / (2 * pi)
    n -= mm[0, 3] / 206264.806 / 31557600
an = (mu / n**2) ** (1 / 3)
u = mu / an / c**2
k = 3 * u / (1 - e * e)
ar = an * (1 + (-3 + eta / 3) * u)
er = e * (1 + (4 - 1.5 * eta) * u)
ep = er * (1 + 0.5 * eta * u)
r0 = ar * (1 - er)
v0 = r0 * (1 + k) * sqrt((1 + ep) / (1 - ep)) * n / (1 - e)


def fun(t, q):
    R = q[:2]
    V = q[2:]
    r = np.linalg.norm(R)
    u = R / r
    dr = u @ V
    return np.r_[
        V,
        -mu * u / r**2
        + mu
        / (r * c) ** 2
        * (
            u * ((4 + 2 * eta) * mu / r - (1 + 3 * eta) * (V @ V) + 1.5 * eta * dr**2)
            + (4 - 2 * eta) * dr * V
        ),
    ]


def integ(end):
    return solve_ivp(
        fun,
        (0, end),
        [r0, 0, 0, v0],
        method="DOP853",
        rtol=1e-12,
        atol=1e-11,
        dense_output=True,
    ).sol


times = (fit.T - tp) * 86400
sol = integ(times.max() + 20000)
back = integ(-20000)


def vals(tt):
    Q = sol(tt)
    if (tt < 0).any():
        Q[:, tt < 0] = back(tt[tt < 0])
    R = Q[:2]
    V = Q[2:]
    r = np.linalg.norm(R, axis=0)
    D = eta * (1 - 2 * B) / 2 / c**2
    b1 = B + D * ((V * V).sum(0) - mu / r)
    RV = b1 * V - D * mu * (R * V).sum(0) / r**3 * R
    proj = np.array([sin(w), cos(w)]) * sqrt(1 - ci * ci)
    return proj @ (R * b1), proj @ RV


tt = times
for _ in range(4):
    lt, v = vals(tt)
    tt = times - lt / c
print("peak RV difference m/s", abs(v - z[0, :, 2]).max() * 1e3)
