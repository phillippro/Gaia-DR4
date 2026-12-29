"""Catalogue-period profile fit. Units days, mas, solar/Jupiter masses."""

import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar


def matrices(d):
    l, m = np.sin(d.psi.values), np.cos(d.psi.values)
    t = (d.t.values - d.t.mean()) / 365.25
    X = np.array([l, m, t * l, t * m, d.pf.values]).T
    B = np.c_[X, np.ones(len(d))]
    g = d[["g" + str(i) for i in range(13)]].values
    ref = g.sum(0).argmax()
    active = np.where((g.sum(0) >= 3) & (np.arange(13) != ref))[0]
    D = np.c_[B, g[:, active]]
    return [X, B, D], ref, active


def kepler(M, e):
    E = M + e * np.sin(M)
    for _ in range(12):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)


def H(t, l, m, P, e, phase):
    x, y = kepler(2 * np.pi * t / P + phase, e)
    return np.stack([l * x, m * x, l * y, m * y], axis=-1)


def mass(a, p, P, m):
    f = np.where(p > 0, (a / np.maximum(p, 1e-10)) ** 3 / (P / 365.25) ** 2, np.nan)
    k = np.maximum(np.cbrt(f * m * m), f)
    for j in range(10):
        k -= (k**3 - f * (m + k) ** 2) / (k * (3 * k) - 2 * f * (m + k))
    return k * 1047.5655


def derived(b, P, m):
    B, A, G, F = b[-4:]
    a = (np.hypot(A + G, B - F) + np.hypot(A - G, B + F)) / 2
    inc = np.degrees(np.arccos(np.clip((A * G - B * F) / a**2, -1, 1)))
    return a, inc, mass(a, b[4], P, m)


def proj(X, y):
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


def solve(d, X, P, e, m):
    t = d.tb.values - d.tb.mean()
    l = np.sin(d.psi.values)
    n = np.cos(d.psi.values)
    y = d.y.values

    def design(w):
        return np.c_[X, H(t, l, n, P, e, w)]

    def rss(w):
        return np.sum(proj(design(w), y) ** 2)

    phases = np.arange(48) * 2 * np.pi / 48
    init = min(phases, key=rss)
    w = minimize_scalar(rss, bounds=(init - 0.135, init + 0.135), method="bounded").x
    A = design(w)
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    r = y - A @ b
    r0 = proj(X, y)
    k = A.shape[1] + 1
    bic = len(y) * np.log((r0 @ r0) / (r @ r)) - 5 * np.log(len(y))
    a, i, M = derived(b, P, m)
    return (
        dict(
            bic=bic,
            phase=w,
            plx=b[4],
            a=a,
            i=i,
            mass=M,
            offset=b[5] if X.shape[1] > 5 else 0.0,
            rms=np.std(r),
            rank=np.linalg.matrix_rank(A),
            cond=np.linalg.cond(A),
        ),
        b,
        r,
        A,
    )


def groups(d):
    return np.cumsum(np.r_[True, np.diff(d.t.values) > 1])


def run(d, row):
    X, ref, active = matrices(d)
    L = []
    for j, x in enumerate(X):
        v, b, r, A = solve(d, x, row.P, row.e, row.M1)
        # Block sign bootstrap, allowing phase to move on a grid for each resample.
        rng = np.random.default_rng(row.source_id)
        g = groups(d)
        R = r[:, None] * rng.choice([-1, 1], (g.max() + 1, 300))[g]
        Y = d.y.values[:, None] - r[:, None] + R
        best = np.full(300, np.inf)
        coef = np.zeros((len(b), 300))
        for phi in v["phase"] + np.arange(32) * 2 * np.pi / 32:
            W = np.c_[
                x,
                H(
                    d.tb.values - d.tb.mean(),
                    np.sin(d.psi.values),
                    np.cos(d.psi.values),
                    row.P,
                    row.e,
                    phi,
                ),
            ]
            B = np.linalg.pinv(W) @ Y
            score = ((Y - W @ B) ** 2).sum(0)
            take = score < best
            best[take] = score[take]
            coef[:, take] = B[:, take]
        _, inc, ma = derived(coef, row.P, row.M1)
        for key, z in [("i", inc), ("mass", ma)]:
            v[key + "16"], v[key + "84"] = np.nanpercentile(z, [16, 84])
        v.update(
            source_id=row.source_id,
            cat=row.cat,
            model=j,
            P=row.P,
            e=row.e,
            N=len(d),
            ng=len(active),
            ref=ref,
            gate_terms=(
                " ".join("%s:%.6g" % (k, x) for k, x in zip(active, b[6:-4]))
                if j == 2
                else ""
            ),
            blocks=g.max(),
        )
        L.append(v)
    return L


if __name__ == "__main__":
    V = pd.read_csv("visits.csv.gz")
    res = []
    for row in pd.read_csv("geometry.csv").itertuples():
        d = V[V.source_id == row.source_id].sort_values("t")
        if len(d) >= 20:
            res.extend(run(d, row))
    f = pd.DataFrame(res)
    f.to_csv("fits.csv", index=False)
    print(f.groupby("model")[["mass", "i", "bic", "rms"]].median())
    print(
        f[f.model == 0]
        .merge(pd.read_csv("geometry.csv"), on=["source_id", "cat"])
        .filter(regex="mass|inc|^i$|plx|bic")
        .head(8)
    )
