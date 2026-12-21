import numpy as np, pandas as pd, sys
from scipy.special import softmax, ndtr
from numpy import sin, cos, pi, sqrt


def load(n):
    a = [np.load(f"{n}_{i}.npz") for i in (101, 252)]
    return np.vstack([x["q"] for x in a]), np.concatenate(
        [softmax(x["ln_ratio"]) / 2 for x in a]
    )


def orbit(n, x, t, fix=0):
    P, b, e, w, K, ci, _, _, m = x[:, :9].T
    if n == 4:
        w = np.arctan2(x[:, 3], x[:, 2])
        e = np.hypot(x[:, 2], x[:, 3])
        b = (w - b) * P / (2 * pi)
    if fix:
        e = np.full_like(e, fix)
    mf = (
        (K * sqrt((1 - e * e) / (1 - ci * ci))) ** 3
        * P
        * 86400
        / (2 * pi * 1.3271244e11)
    )
    M = mf + 2 * m
    for i in range(7):
        M = np.cbrt(mf * (M + m) ** 2)
    rate = (
        6
        * pi
        * (2 * pi * 1.3271244e11 * (M + m) / (P * 86400)) ** (2 / 3)
        / (1 - e**2)
        / 299792.458**2
        / P
    )
    e = e[:, None]
    w = w[:, None]
    tt = t - t.mean(axis=1, keepdims=True)
    ma = 2 * pi * ((t - b[:, None]) / P[:, None] % 1)
    E = ma + e * sin(ma)
    for i in range(8):
        E -= (E - e * sin(E) - ma) / (1 - e * cos(E))
    nu = np.arctan2(sqrt(1 - e**2) * sin(E), cos(E) - e)
    S = sin(nu + w)
    dm = -S * (1 + e * cos(nu)) ** 2 / (1 - e * e) ** 1.5
    dw = -S - e * sin(w)
    de = cos(w) - S * sin(nu) * (2 + e * cos(nu)) / (1 - e * e)
    # Fit mean phase, frequency, eccentricity, periapse, amplitude, offset.
    D = np.stack(
        [t * 0 + 1, cos(nu + w) + e * cos(w), dm, dm * tt / 365.25, de, dw], -1
    )
    g = dw * tt * (K * 1000 * rate)[:, None]
    return D, g


def plan(n, y, c, ref, rng, opt):
    # Heliocentric time proxy: first seasonal centre early Feb / mid-Apr 2027
    t = (
        np.arange(y)[:, None] * 365.25
        + (3450 if n == 22 else 3520)
        + np.arange(-90, 90)[None, :]
    ).ravel()
    s = np.arange(y) * 180
    if not opt:
        return t[np.array([rng.choice(180, c, False) + i for i in s]).ravel()]
    D, g = orbit(n, ref, t[None, :])
    L = np.c_[D[0], g[0]]
    L /= np.sqrt(np.mean(L**2, axis=0))
    base = round(c * 0.6)
    sel = np.zeros(len(t), bool)
    for i in s:
        sel[i + rng.choice(180, base, False)] = True
    H = L[sel].T @ L[sel]
    for _ in range(c - base):
        for i in rng.permutation(s):
            u = slice(i, i + 180)
            B = L[u]
            V = np.linalg.inv(H + np.eye(7) * 1e-10)
            score = (B @ V[:, -1]) ** 2 / (1 + ((B @ V) * B).sum(1))
            score[sel[u]] = -1
            k = i + score.argmax()
            sel[k] = True
            H += np.outer(L[k], L[k])
    return t[sel]


def proj(D, g, y, c, annual):
    if annual:
        D = D[:, :, 1:]
        D = D.reshape(len(D), y, c, -1)
        D = (D - D.mean(2, keepdims=True)).reshape(len(g), -1, 5)
        g = g.reshape(len(g), y, c)
        g = (g - g.mean(2, keepdims=True)).reshape(len(g), -1)
    Q = np.linalg.qr(D, mode="reduced")[0]
    return g - (Q @ (Q.transpose(0, 2, 1) @ g[:, :, None]))[:, :, 0]


def refq(q):
    return q[
        np.argmin(
            np.sum(((q[:, :6] - np.median(q[:, :6], 0)) / q[:, :6].std(0)) ** 2, 1)
        ) :
    ][:1]


if __name__ == "__main__":
    n = int(sys.argv[1])
    rng = np.random.default_rng(1990 + n)
    q, p = load(n)
    ref = refq(q)
    ys = [3, 5, 8, 10, 12, 15, 20] if n == 22 else [2, 3, 5, 8, 10, 15, 20]
    sig = (
        [1, 2, 3, 5, 7, 10, 15, 20]
        if n == 22
        else [3, 5, 10, 20, 30, 50, 100, 200, 300, 500, 1000]
    )
    rows = []
    N = 1000
    for y in ys:
        for c in [6, 10, 15, 20, 30, 40]:
            x = q[rng.choice(len(p), N, p=p)]
            for opt in [0, 1]:
                plans = np.array([plan(n, y, c, ref, rng, opt) for i in range(20)])
                t = plans[np.arange(N) % len(plans)]
                noise = rng.normal(size=t.shape)
                for fix in ([0, 0.003, 0.01, 0.03] if n == 4 and opt else [0]):
                    D, g = orbit(n, x, t, fix)
                    for annual in ([False, True] if opt and not fix else [False]):
                        r = proj(D, g, y, c, annual)
                        norm = np.linalg.norm(r, axis=1)
                        z = (r * noise).sum(1) / norm
                        for s in sig:
                            a = norm / s
                            rows.append(
                                [
                                    n,
                                    y,
                                    c,
                                    y * c,
                                    ["random", "target", "annual"][opt + annual],
                                    fix,
                                    s,
                                    *np.percentile(a, [10, 50, 90]),
                                    (z + a >= 5).mean(),
                                    ndtr(a - 5).mean(),
                                    (z >= 5).sum(),
                                    z.std(),
                                ]
                            )
        print(n, y, flush=True)
    pd.DataFrame(
        rows,
        columns="BH seasons visits_per_season N strategy e_override sigma_ms sn10 sn50 sn90 recovered expected null_hits null_sd".split(),
    ).to_csv(f"grid{n}.csv", index=False)
