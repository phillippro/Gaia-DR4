"""Conditional physical recovery of the Jupiter-Saturn mutual tilt.
Run from the repository directory. No original observations required.
"""
import numpy as np
import pandas as pd
from scipy.spatial.transform import Rotation
from scipy.stats import norm
from make_design import kepler, elements, D, OFFSETS, AUYR
import argparse

DIST = [5, 10, 20, 30, 50, 100]
B = elements()[-1]
axis = np.cross(B[4, :, 2], B[5, :, 2])
THETA = np.arcsin(np.linalg.norm(axis)) / D
axis = axis / np.linalg.norm(axis)


def basis(angle):
    s = Rotation.from_rotvec(axis * ((angle - THETA) * D)).as_matrix() @ B[5]
    return np.concatenate([B[4, :, :2], s[:, :2]], axis=1)


def mats(A, V, d):
    # Columns are planet-plane x/y basis functions for both planets and
    # the three barycentric components from the 8-planet injection.
    X = np.zeros((A.shape[0] + V.shape[0], 21))
    X[: len(A), :14] = A * 1000 / d
    X[len(A) :, 14:] = V
    j = np.arange(21).reshape(3, 7)
    return X[:, j[:, :4].ravel()], X[:, j[:, 4:].ravel()]


def tilt(U):
    a = np.cross(U[:, :, 0], U[:, :, 1])
    b = np.cross(U[:, :, 2], U[:, :, 3])
    return np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), (a * b).sum(1)) / D


GEN = np.cross(np.eye(3)[:, None, :], np.eye(3)[None, :, :]).transpose(0, 2, 1)


def jac(U, X, flat):
    # Local Lie algebra generators in sky coordinates. Under the null,
    # rotations about the shared normal still allow independent periapses.
    n = len(U)
    Z = np.empty((n, 6 if flat else 8, 3, 4))
    Z[:, :3] = GEN @ U[:, None, :, :]
    if flat:
        Z[:, 3] = 0
        Z[:, 3, :, 2] = U[:, :, 3]
        Z[:, 3, :, 3] = -U[:, :, 2]
    else:
        Z[:, 3:6] = Z[:, :3].copy()
        Z[:, 3:6, :, :2] = 0
        Z[:, :3, :, 2:] = 0
    Z[:, -2:] = 0
    Z[:, -2, :, :2] = U[:, :, :2]
    Z[:, -1, :, 2:] = U[:, :, 2:]
    return Z.reshape(n, len(Z[0]), 12) @ X.T


def move(U, q, flat):
    R = Rotation.from_rotvec(q[:, :3]).as_matrix()
    T = R @ U
    if flat:
        co, si = np.cos(q[:, 3, None]), np.sin(q[:, 3, None])
        v = T[:, :, 2].copy()
        T[:, :, 2] = v * co + T[:, :, 3] * si
        T[:, :, 3] = T[:, :, 3] * co - v * si
    else:
        T[:, :, 2:] = Rotation.from_rotvec(q[:, 3:6]).as_matrix() @ U[:, :, 2:]
    T *= np.exp(q[:, None, [-2, -2, -1, -1]])
    return T


def fit(Y, X, U, flat, it=40):
    # Independent batched damped Gauss-Newton steps. Relative amplitudes
    # are free, limited to 0.05 to 20 times Solar values in these tests.
    n = len(Y)
    r = Y - U.reshape(n, 12) @ X.T
    chi = (r * r).sum(1)
    damp = np.full(n, 0.001)
    for _ in range(it):
        J = jac(U, X, flat)
        H = J @ J.transpose(0, 2, 1)
        g = J @ r[:, :, None]
        ii = np.arange(H.shape[1])
        H[:, ii, ii] += damp[:, None] * (1 + H[:, ii, ii])
        q = np.linalg.solve(H, g)[:, :, 0]
        q /= np.maximum(1, np.max(abs(q), axis=1, keepdims=True) / 0.6)
        amp = np.linalg.norm(U[:, :, [0, 2]], axis=1)
        q[:, -2:] = np.clip(q[:, -2:], np.log(0.05 / amp), np.log(20 / amp))
        T = move(U, q, flat)
        rt = Y - T.reshape(n, 12) @ X.T
        test = (rt * rt).sum(1)
        ok = test < chi
        U[ok] = T[ok]
        chi[ok] = test[ok]
        r[ok] = rt[ok]
        damp = np.clip(damp * np.where(ok, 0.35, 5.0), 1.0e-9, 1.0e6)
    return U, chi


def simulate(A, V, dist, seed, n=128, stress=True, it=40):
    rng = np.random.default_rng(seed)
    R = Rotation.random(n, random_state=rng).as_matrix()
    X, E = mats(A, V, dist)
    # Start with a common pole, with a random orientation perturbation.
    start = Rotation.from_rotvec(rng.normal(0, 0.15, (n, 3))).as_matrix() @ R @ basis(0)

    def sig(angle):
        return (R @ basis(angle)).reshape(n, 12) @ X.T

    flat = sig(0)
    js = sig(THETA)
    diff = js - flat
    sep = np.linalg.norm(diff, axis=1)
    # Find a feasible coplanar rival for the noiseless mean. Any residual
    # norm is an upper bound on distance to the full composite null.
    rival, rss = fit(js, X, R @ basis(0), True, it)
    near = np.sqrt(rss)
    z = rng.normal(size=flat.shape)
    inputs = {"flat": flat, "tilt": js}
    if stress:
        inputs.update(wide=sig(10), eight=R.reshape(n, 9) @ E.T)
    Y = np.concatenate([y + z for y in inputs.values()])
    U0, chi0 = fit(Y, X, np.tile(start, (len(inputs), 1, 1)), True, it)
    U, chi = fit(Y, X, U0.copy(), False, it)
    offsets = chi0 - chi
    pole = np.abs(R[:, 2, :] @ B[4, :, 2])
    out = dict(cosi=pole, sep=sep, near=near, oracle=norm.cdf(sep - norm.isf(0.05)))
    for j, k in enumerate(inputs):
        sl = slice(j * n, (j + 1) * n)
        out[k + "_est"] = tilt(U[sl])
        out[k + "_lr"] = offsets[sl]
        scale = np.linalg.norm(U[sl][:, :, [0, 2]], axis=1)
        out[k + "_bound"] = ((scale < 0.05001) | (scale > 19.999)).any(1)
    return pd.DataFrame(out)


def summarize(t, cut=None):
    # Alternate directions for calibration and testing. One null threshold
    # per configuration. Identical sky/phase/noise draws for each contrast.
    a = t[t.draw % 2 == 0]
    b = t[t.draw % 2 == 1]
    if cut is None:
        cut = np.percentile(a.flat_lr, 95)
    z = dict(
        n=len(b),
        cut=cut,
        sep50=b.sep.median(),
        sep95=b.sep.quantile(0.95),
        oracle=b.oracle.mean(),
        near50=b.near.median(),
        near95=b.near.quantile(0.95),
        nearmax=b.near.max(),
        rival_power=norm.cdf(b.near - norm.isf(0.05)).mean(),
        gain=int(((b.tilt_lr > cut) & (b.flat_lr <= cut)).sum()),
        loss=int(((b.tilt_lr <= cut) & (b.flat_lr > cut)).sum()),
    )
    for k in ["flat", "tilt", "wide", "eight"]:
        if k + "_lr" not in b or b[k + "_lr"].isna().all():
            continue
        f = b[k + "_est"]
        target = {"flat": 0.0, "wide": 10.0, "tilt": THETA, "eight": THETA}[k]
        z.update(
            {
                k + "_p": (b[k + "_lr"] > cut).mean(),
                k + "_median": f.median(),
                k + "_q16": f.quantile(0.16),
                k + "_q84": f.quantile(0.84),
                k + "_hit": (abs(f - target) < 1).mean(),
                k + "_bound": b[k + "_bound"].mean(),
            }
        )
    return z


def main(n=128, it=40):
    design = np.load("solar_design.npz")
    cad = pd.read_csv("cadences.csv")
    output = []
    bins = []
    templates = []
    for mode in ("base", "noHip", "floor100", "longRV"):
        for d in DIST:
            frames = []
            for k in range(len(cad)):
                for j, dt in enumerate(OFFSETS):
                    key = f"{k}_{j}_"
                    A = design[key + ("base" if mode == "longRV" else mode)]
                    V = design[key + "rv"]
                    if mode == "longRV":
                        # Additional idealized observations. Independent zero point.
                        W = kepler(np.arange(480) / 12 - 14, dt)[1] * AUYR / 0.3
                        V = np.vstack(
                            [
                                V,
                                np.c_[
                                    np.linalg.qr(W - W.mean(0), mode="r"),
                                    np.zeros((4, 3)),
                                ],
                            ]
                        )
                    t = simulate(A, V, d, 993300 + 31 * k + j, n, mode == "base", it)
                    frames.append(t.assign(draw=np.arange(n), template=k, phase=j))
            data = pd.concat(frames)
            res = summarize(data)
            output.append(dict(mode=mode, pc=d, **res))
            print(
                mode,
                d,
                "N",
                res["n"],
                "med",
                round(res["tilt_median"], 2),
                "rates",
                np.round([res["flat_p"], res["tilt_p"], res["oracle"]], 4),
                flush=True,
            )
            if mode == "base":
                for a, b in [(0, 0.25), (0.25, 0.75), (0.75, 1.0)]:
                    row = summarize(data[(data.cosi >= a) & (data.cosi < b)])
                    bins.append(dict(pc=d, cos_min=a, cos_max=b, **row))
                for kk, sub in data.groupby("template"):
                    templates.append(dict(pc=d, host=cad.host[kk], **summarize(sub)))
            pd.DataFrame(output).to_csv(
                "recovery.csv", index=False, float_format="%.7g"
            )
    pd.DataFrame(bins).to_csv("orientations.csv", index=False, float_format="%.7g")
    pd.DataFrame(templates).to_csv("by_template.csv", index=False, float_format="%.7g")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--n", type=int, default=128)
    p.add_argument("--it", type=int, default=40)
    main(**vars(p.parse_args()))
