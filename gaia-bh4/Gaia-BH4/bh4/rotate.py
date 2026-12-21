from lc import *
from scipy.optimize import minimize_scalar

d = np.load("phaseb.npz")
dat = d["d"].copy()
for j, s in enumerate(S):
    a = np.load("s%d.npz" % s)
    t = a["t"]
    b = a["b"]
    M = a["M"][:, :12]
    if s not in [11, 37, 38, 64]:
        continue

    def rv(Ps):
        arg = 2 * np.pi * t / Ps
        return np.stack(
            [np.cos(arg * i + u) for i in [1, 2, 3] for u in [0, -np.pi / 2]], 1
        )

    def resid(Ps):
        X = np.c_[M, rv(Ps), t * 0 + 1]
        coef = np.linalg.lstsq(X, b, rcond=None)[0]
        return np.mean((b - X @ coef) ** 2)

    r = minimize_scalar(resid, bounds=[1.925, 2.10], method="bounded")
    F = rv(r.x)
    fit = np.linalg.lstsq(np.c_[M, F, t * 0 + 1], b, rcond=None)[0]
    print(s, r.x, np.hypot(*fit[12:14]), np.linalg.cond(np.c_[M, F]))
    phase = ((t - Tc) / P + 0.5) % 1 - 0.5
    ix = np.floor(phase * 96 + 0.5).astype(int) % 96
    dat[j] -= np.bincount(ix, F @ fit[12:18]) / np.bincount(ix)
np.savez("phaserot.npz", d=dat, t=d["t"])
