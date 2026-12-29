"""Robust magnitude/colour calibration and gate contrasts. Units mas, days, radians."""

import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.special import softmax
from extract import baseline

GG = ["g" + str(i) for i in range(13)]


def basis(d):
    return np.array(
        [
            np.ones(len(d)),
            np.clip(d.G, 3, 15.999) % 1 - 0.5,
            np.clip(d.c.fillna(1.2), -0.2, 4.2) - 1.2,
        ]
    ).T


def fit_cell(v):
    x = basis(v)
    y = v.b.to_numpy()
    s = v.se.to_numpy()

    # Normal hyperpriors on regression; log-normal intrinsic scatter.
    # The t4 likelihood handles residual excess in the reference-star offsets.
    def obj(w):
        u = w[:3]
        r = y - x @ u
        t = np.exp(w[3])
        S = s * s + t * t
        return (
            0.5 * np.sum((u / [0.06, 0.03, 0.02]) ** 2)
            + 0.5 * ((w[3] - np.log(0.01)) / 1.25) ** 2
            + np.sum(0.5 * np.log(S) + 2.5 * np.log1p(r * r / (4 * S)))
        )

    res = minimize(obj, [0, 0, 0, np.log(0.01)], method="BFGS", tol=1e-5)
    u = res.x
    h = np.array([1e-6, 1e-6, 1e-6, 1e-4])
    E = np.diag(h)
    D = np.array(
        [
            [
                (obj(u + i + j) - obj(u + i - j) - obj(u - i + j) + obj(u - i - j))
                / (4 * h[k] * h[l])
                for l, j in enumerate(E)
            ]
            for k, i in enumerate(E)
        ]
    )
    assert np.linalg.eigvalsh(D).min() > 0
    return u, np.linalg.inv(D)


def train_ref(df):
    return {k: fit_cell(v) for k, v in df.groupby(df.G.astype(int))}


def predict_ref(par, df):
    a = basis(df)
    out = []
    for x, G in zip(a, df.G):
        u, C = par[int(np.clip(G, 3, 15))]
        scale = np.exp(2 * u[3] + 2 * C[3, 3])
        # Match t4 intrinsic variance, conservatively widen beyond training magnitude range.
        out.append(
            (
                x @ u[:3],
                np.sqrt(x @ C[:3, :3] @ x + 2 * scale) * 10 ** (0.2 * max(0, G - 16)),
            )
        )
    return np.array(out).T


def ref_validation(df):
    fold = np.random.default_rng(119).permutation(len(df)) % 5
    out = []
    for f in range(5):
        d = df.iloc[fold == f].copy()
        u, s = predict_ref(train_ref(df.iloc[fold != f]), d)
        d["pred"] = u
        d["sig"] = s
        d["fold"] = f
        out.append(d)
    return pd.concat(out)


def contrast(d, hip):
    X = baseline(d.t.to_numpy(), d.psi.to_numpy(), d.pf.to_numpy(), hip)
    Q = np.linalg.qr(np.c_[X, np.ones(len(X))])[0]
    g = d[GG].to_numpy()
    y = d.y.to_numpy()
    U, S, V = np.linalg.svd(g - Q @ (Q.T @ g), full_matrices=False)
    ok = S > 1e-5
    U = U[:, ok]
    V = V[ok]
    S = S[ok]
    r = y - Q @ (Q.T @ y)
    z = U.T @ r
    r = r - U @ z
    noise = max(0.003, np.sqrt(r @ r / max(1, len(y) - Q.shape[1] - len(z))))
    return V, S, z, noise


def train_gate(data, meta):
    # Common partial pooling of relative gate offsets; source random coefficients.
    # SVD diagonalizes the per-source low rank marginal covariance.
    rows = []
    for sid, d in data.groupby("id"):
        rec = meta.loc[sid]
        V, S, z, n = contrast(d, bool(rec.hip))
        rows.extend(zip(V * S[:, None], z, S, np.repeat(n, len(z))))
    X, y, s, se = map(np.array, zip(*rows))
    prior = 0.03
    grid = np.geomspace(0.0001, 0.15, 101)
    vals = []
    betas = []
    covs = []
    for t in grid:
        var = se**2 + (s * t) ** 2
        A = X.T / var
        B = A @ X + np.eye(13) / prior**2
        C = np.linalg.inv(B)
        b = C @ (A @ y)
        vals.append(
            -0.5
            * (
                np.sum(np.log(var) + (y - X @ b) ** 2 / var)
                + b @ b / prior**2
                + np.linalg.slogdet(B)[1]
                + (np.log(t / 0.01) / 1.4) ** 2
            )
        )
        betas.append(b)
        covs.append(C)
    w = softmax(vals)
    mean = w @ np.array(betas)
    C = np.einsum("i,ijk->jk", w, covs) + ((np.array(betas) - mean).T * w) @ (
        np.array(betas) - mean
    )
    tau = np.sqrt(w @ grid**2)
    return mean, C, tau


def gate_validation(data, meta):
    out = []
    for j in range(5):
        ids = meta.index[np.arange(len(meta)) % 5 == j]
        mu, C, t = train_gate(data[~data.id.isin(ids)], meta)
        for sid, d in data[data.id.isin(ids)].groupby("id"):
            V, S, z, n = contrast(d, bool(meta.loc[sid, "hip"]))
            x = (V @ mu) * S
            out.append([sid, j, len(z), z @ z, (z - x) @ (z - x), n])
    return pd.DataFrame(out, columns="id fold rank SSE0 SSE1 rms".split())


def prior(d, row, ref, gate):
    b, s = predict_ref(ref, pd.DataFrame([{"G": row.G, "c": row.c}]))
    mu, C, tau = gate
    g = d[GG].to_numpy()
    g = g - g.mean(0)
    mean = b[0] + g @ mu
    cov = s[0] ** 2 + g @ (C + tau**2 * np.eye(13)) @ g.T
    return mean, cov


def whiten(cov, noise):
    e, U = np.linalg.eigh(cov)
    return (U / np.sqrt(1 + np.maximum(0, e) / noise**2)) @ U.T
