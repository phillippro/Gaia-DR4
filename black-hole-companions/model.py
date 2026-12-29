"""Conditional Kepler posterior and whitened residuals. t in days, angles in radians."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, pandas as pd, emcee, sys, traceback, hashlib
from scipy.optimize import least_squares
from pathlib import Path
from multiprocessing import Pool

pi = np.pi
df = pd.read_csv("input.csv", dtype={"id": str}).set_index("id")


def ellipse(p, t):
    l, e, m = p[:3]
    M = (m + 2 * pi * t / np.exp(l) + pi) % (2 * pi) - pi
    E = M + np.copysign(0.85 * e, M)
    for k in range(8):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E), 1 - e * np.cos(E)


def orbit(p, A):
    t, s, c, r = A.T
    l, e, m, a, i, o, w = p[:7]
    K = p[7] if len(p) > 7 else 0.0
    X, Y, d = ellipse(p, t)
    x = X * np.cos(w) - Y * np.sin(w)
    z = X * np.sin(w) + Y * np.cos(w)
    return a * (
        x * (c * np.cos(o) + s * np.sin(o))
        + z * np.cos(i) * (s * np.cos(o) - c * np.sin(o))
    ) + r * K * (x / d + e * np.cos(w))


def run(i):
    path = Path("data/" + i + ".npz")
    out = Path("chain/" + i + ".npz")
    if not path.exists():
        return
    z = np.load(path)
    A, y, D = z["A"], z["y"], z["D"]
    tag = hashlib.sha256(A.tobytes() + D.tobytes() + y.tobytes()).hexdigest()
    if out.exists() and np.load(out)["tag"] == tag:
        return
    np.random.seed(int(i) % 2147483647)
    t, s, c, r = A.T
    row = df.loc[i]
    lp = np.log(row.P)
    e0 = np.clip(row.eccentricity, 0.005, 0.97)
    inv = np.linalg.pinv(D)

    def proj(y):
        return y - D @ (inv @ y)

    b = proj(y)
    nr = int(z["nr"])
    rv = nr > 1

    def lin(u, ret=False):
        x, z1, d = ellipse(u, t)
        H = np.array([c * x, s * x, c * z1, s * z1, r * (x / d + u[1]), r * z1 / d]).T
        H = proj(H)
        k = np.linalg.lstsq(H, b, rcond=1e-9)[0]
        return k if ret else b - H @ k

    width = 0.35 if row.P > 1900 else 0.045
    if row.P < 10:
        width = 0.0003

    def res(p):
        return b - proj(orbit(p, A))

    sols = []
    for m in np.linspace(-pi, pi, 16, endpoint=False):
        v = [lp, e0, m]
        a = lin(v)
        sols.append((a @ a, v))
    best = []
    for _, v in sorted(sols)[:4]:
        u = least_squares(
            lin,
            v,
            bounds=([lp - width, 0.00001, -20], [lp + width, 0.9799, 20]),
            x_scale="jac",
            max_nfev=90,
        ).x
        a, b1, f, g, k, h = lin(u, True)
        plus = np.hypot(a + g, b1 - f)
        minus = np.hypot(a - g, b1 + f)
        o = (np.arctan2(b1 - f, a + g) + np.arctan2(b1 + f, a - g)) / 2
        w = np.arctan2(b1 - f, a + g) - o
        for d in ([0, pi] if rv else [0]):
            q = [
                *u,
                (plus + minus) / 2,
                2 * np.arctan2(np.sqrt(minus), np.sqrt(plus)),
                o + d,
                w + d,
            ]
            lo = [lp - width, 0.000001, -40, 1e-6, 0.00001, -40, -40]
            hi = [lp + width, 0.98, 40, 2000, pi - 0.00001, 40, 40]
            if rv:
                q += [np.hypot(k, h)]
                lo += [0]
                hi += [600]
            fit = least_squares(
                res, np.clip(q, lo, hi), bounds=(lo, hi), x_scale="jac", max_nfev=150
            )
            best.append(fit)
    fit = min(best, key=lambda a: a.cost)
    p = fit.x
    R = res(p)
    B = np.c_[D, fit.jac]
    Q = np.linalg.svd(B, full_matrices=False)[0][:, : np.linalg.matrix_rank(B)]
    chi = R @ R / (len(R) - Q.shape[1])
    scale = max(1, np.sqrt(chi))
    pl = (inv @ (y - orbit(p, A)))[2]

    def logpost(q):
        if not (np.all(q > lo) and np.all(q < hi)):
            return -np.inf
        rr = res(q)
        return -0.5 * (rr @ rr) / scale**2 + np.log(np.sin(q[4]))

    start = p + np.random.randn(24, len(p)) * np.maximum(
        np.minimum(np.linalg.norm(np.linalg.pinv(fit.jac), axis=1) * 0.15, 0.02), 1e-8
    )
    start = (
        np.clip(start, np.array(lo) + 1e-9, np.array(hi) - 1e-9)
        + np.random.rand(*start.shape) * 1e-12
    )
    sampler = emcee.EnsembleSampler(24, len(p), logpost)
    sampler.run_mcmc(start, 450, skip_initial_state_check=True)
    chain = sampler.get_chain(discard=150, thin=3)
    np.savez_compressed(
        out,
        tag=tag,
        p=p,
        R=R,
        Q=Q,
        pl=pl,
        chi=chi,
        chain=chain,
        acc=sampler.acceptance_fraction.mean(),
    )
    print(
        i,
        row.origin,
        round(np.exp(p[0]), 3),
        round(p[1], 3),
        round(pl, 3),
        round(chi, 2),
        nr,
        flush=True,
    )


def safe(i):
    try:
        run(i)
    except Exception:
        traceback.print_exc()


if __name__ == "__main__":
    Path("chain").mkdir(exist_ok=True)
    with Pool(6) as pool:
        pool.map(safe, df.index, chunksize=1)
