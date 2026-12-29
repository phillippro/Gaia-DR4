import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, pandas as pd, emcee
from scipy.optimize import least_squares, minimize_scalar
from scipy.stats import spearmanr
from scipy.linalg import block_diag
from pathlib import Path

pi = np.pi
C = 299792.458
rv = pd.read_csv("rv.csv")
al = dict(np.load("al.npz"))
p0 = al["p"].copy()
p0[3] = 2.08
t, s, c, _ = al["A"].T
T = np.r_[t, rv.time - 2457936.875]
N = len(t)
y = np.r_[al["y"], rv.rv]
z = rv.inst.values
active = ["Ha", "Na", "HK", "chrom"]


def design(sigma, act=True):
    g = pd.get_dummies(rv.inst).values.astype(float)
    for col in active if act else []:
        v = rv[col].copy()
        for label in ["E23", "E25"]:
            ix = z == label
            v[ix] = (v[ix] - v[ix].mean()) / v[ix].std()
        g = np.c_[g, v.fillna(0)]
    if act:
        g = np.vstack([g, np.eye(4, g.shape[1], k=g.shape[1] - 4) / 0.003])
    D = block_diag(al["D"][:, [0, 1, 3, 4]], g)
    weight = np.r_[np.ones(N), 1 / sigma, np.ones(4 if act else 0)]
    D *= weight[:, None]
    return D, weight


def xy(t, P, e, m):
    M = m + 2 * pi * t / P
    E = M + e * np.sin(M)
    for _ in range(6):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E), 1 - e * np.cos(E)


def orbit(T, P, e, m, i, o, w, K, a):
    X, Y, d = xy(T, P, e, m)
    x = X * np.cos(w) - Y * np.sin(w)
    u = X * np.sin(w) + Y * np.cos(w)
    return (
        np.r_[
            a
            * (
                x[:N] * (c * np.cos(o) + s * np.sin(o))
                + u[:N] * np.cos(i) * (s * np.cos(o) - c * np.sin(o))
            ),
            K * (x[N:] / d[N:] + e * np.cos(w)),
        ],
        u,
    )


def model(p, returntime=False):
    l, e, m, pl, i, o, w, K = p[:8]
    P = np.exp(l)
    asin = K * P * np.sqrt(1 - e**2) / (2 * pi)
    a = pl * asin / 1731.45684 / np.sin(i)
    args = (P, e, m, i, o, w, K, a)
    _, u = orbit(T, *args)
    te = T - asin * u / C
    v, u = orbit(te, *args)
    v[:N] += pl * al["D"][:, 2]
    if returntime:
        return te
    if len(p) > 8:
        lp, ep, mp, ci, node, wp, lm = p[8:]
        per = np.exp(lp)
        mass = np.exp(lm) / 332946
        ax = (per / 365.25) ** (2 / 3) * mass / (0.93 + mass) ** (2 / 3)
        k = 2 * pi * 1731.45684 * ax * np.sqrt(1 - ci**2) / per / np.sqrt(1 - ep**2)
        v += orbit(te, per, ep, mp, np.arccos(ci), node, wp, k, ax * pl)[0]
    return v


def setup(sig, act=True):
    D, w = design(sig, act)
    inv = np.linalg.pinv(D)
    Q = np.linalg.qr(D)[0]

    def res(p, details=False):
        u = np.zeros(len(w))
        u[: len(y)] = (y - model(p)) * w[: len(y)]
        r = u - Q @ (Q.T @ u)
        return (r, inv @ u) if details else r

    return D, w, res


def fit(act=True, omit="", template=False):
    sig = rv.err.values.copy()
    sig[z == "G"] = np.hypot(sig[z == "G"], 0.3)
    if template:
        sig[z == "E23"] = rv.serr[z == "E23"]
    if omit:
        sig[z == omit] = 1e6
    orig = sig.copy()
    p = p0.copy()
    for n in range(5):
        D, w, res = setup(sig, act)
        fit = least_squares(res, p, x_scale="jac", ftol=1e-11)
        p = fit.x
        r, b = res(p, True)
        rr = r[N : N + len(rv)] * sig
        if n == 4:
            break
        for label in ["E23", "E25", "FEROS", "TRES", "HIRES"]:
            ix = z == label

            def obj(j):
                var = orig[ix] ** 2 + j**2
                return np.sum(rr[ix] ** 2 / var + np.log(var))

            sig[ix] = np.hypot(
                orig[ix], minimize_scalar(obj, bounds=(0, 0.2), method="bounded").x
            )
    return fit, D, w, res, sig


if __name__ == "__main__":
    f, D, w, res, sig = fit()
    p = f.x
    r, b = res(p, True)
    print(p, np.exp(p[0]), b, r @ r, len(r) - len(b) - 8)
    tab = rv.copy()
    tab["sigma"] = sig
    tab["resid"] = r[N : N + len(rv)] * sig
    print(
        tab.groupby("inst")[["sigma", "resid"]].agg({"sigma": "median", "resid": "std"})
    )
    tab.to_csv("residuals.csv", index=False)
    f0, _, _, _, sg = fit(False)
    tab["noact"] = f0.fun[N : N + len(rv)] * sg
    esp = tab[tab.inst.isin(["E23", "E25"])].copy()
    esp["diff"] = esp.pipeline - esp.rv
    out = []
    for col in active + ["bis", "fwhm", "contrast", "berv"]:
        sub = (
            esp
            if col not in ["bis", "fwhm", "contrast"]
            else esp[abs(esp["diff"]) < 0.1]
        )
        for kind in ["noact", "resid"]:
            rho, pv = spearmanr(sub[col], sub[kind])
            out.append([col, kind, len(sub), rho, pv])
    print(pd.DataFrame(out).round(4))
    pd.DataFrame(out, columns="indicator model n rho p".split()).to_csv(
        "corr.csv", index=False
    )
    np.savez("base.npz", p=p, sig=sig)
