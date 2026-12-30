"""Common astrometric calculations. Inputs use days from J2017.5, microarcseconds."""
from types import SimpleNamespace
from pathlib import Path
import numpy as np
from select_stars import read

SKY = "east north mu_e mu_n pf".split()


def design(rows):
    items = "t_day sigma_uas mean_uas median_uas group fov ccd gate4 saturated".split()
    a = np.array([[float(r[k]) for k in items + SKY] for r in rows])
    assert np.isfinite(a).all() and np.all(a[:, 1] > 0)
    # A pair of different transit identifiers can be separated by seconds.
    # The precision-weighted CCD epoch can reverse their median-time order.
    a = a[a[:, 0].argsort(kind="stable")]
    assert np.all(np.diff(a[:, 4]) >= 0)
    src = SimpleNamespace(X=a[:, len(items) :], **dict(zip(items, a.T)))
    src.t = src.t_day
    src.y = src.mean_uas
    src.sigma = src.sigma_uas
    return src


def ellipse(t, p, e, t0):
    # Solve for eccentric anomaly with Newton iterations plus a safe fallback.
    M = (2 * np.pi * (t - t0) / p + np.pi) % (2 * np.pi) - np.pi
    E = M + 0.85 * np.sign(np.sin(M)) * e
    for i in range(13):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E -= d
        if np.max(np.abs(d)) < 5.0e-13:
            break
    if np.max(np.abs(E - e * np.sin(E) - M)) > 1.0e-10:
        a, b = M - e, M + e
        for _ in range(56):
            E = 0.5 * (a + b)
            above = E - e * np.sin(E) > M
            a, b = np.where(above, a, E), np.where(above, E, b)
    assert np.max(np.abs(E - e * np.sin(E) - M)) < 1.0e-10
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)


def projection(D, o):
    u, v = ellipse(D.t, *[float(o[k]) for k in ("period", "eccentricity", "t_periastron")])
    b, a, g, f = [1000 * float(o[k + "_thiele_innes"]) for k in ("b", "a", "g", "f")]
    east = u * b + v * g
    north = u * a + v * f
    return D.X[:, 0] * east + D.X[:, 1] * north


def white(M, sigma, group, rho=0):
    y = M / sigma[:, None]
    if rho == 0:
        return y
    _, k, n = np.unique(group, return_inverse=True, return_counts=True)
    sums = np.zeros((len(n), M.shape[1]))
    np.add.at(sums, k, y)
    common = (sums / n[:, None])[k]
    return (y - common) / np.sqrt(1 - rho) + common / np.sqrt(1 - rho + rho * n[k, None])


def residual(X, A):
    q = np.linalg.qr(X, mode="reduced")[0]
    return A - q @ (q.T @ A)


def analyze(D, orbit=None, metric="precision"):
    if metric == "equal":
        y, sig, rho = D.median_uas, np.ones(len(D.t)), 0.0
    elif metric == "rho50":
        y, sig, rho = D.y, D.sigma, 0.5
    else:
        assert metric == "precision"
        y, sig, rho = D.y, D.sigma, 0.0
    xy = np.column_stack((D.X, np.ones(len(y)), y, D.fov - 1.5))
    if orbit is not None:
        xy = np.column_stack([xy, orbit])
    z = white(xy, sig, D.group, rho)
    X = z[:, :5]
    temp = residual(X, z[:, 5:])
    d = -temp[:, 0]
    r = temp[:, 1]
    dd = d @ d
    if dd < 1.0e-18 * (z[:, 5] @ z[:, 5]):
        raise ValueError("No projected constant")
    b = -(r @ d) / dd
    B, _, rank, _ = np.linalg.lstsq(z[:, :6], z[:, 6], rcond=None)
    assert rank == 6 and abs(B[5] - b) < 1e-5
    f, _, f_rank, _ = np.linalg.lstsq(z[:, [0, 1, 2, 3, 4, 5, 7]], z[:, 6], rcond=None)
    values = dict(offset=b, contrast=f[-1] if f_rank == 7 else np.nan)
    if orbit is None:
        return values
    v = temp[:, 3]
    vv = v @ v
    dv = d @ v
    if vv < 1.0e-18 * (z[:, 8] @ z[:, 8]):
        raise ValueError("No residual track")
    C = dv / np.sqrt(dd * vv)
    assert abs(C) <= 1 + 1.0e-10
    # Verify power loss independently with nested SVD least-squares fits.
    loss = []
    for k in [5, 6]:
        H = z[:, :k]
        rhs = z[:, 8]
        coef = np.linalg.lstsq(H, rhs, rcond=None)[0]
        rem = rhs - H @ coef
        loss.append(rem @ rem)
    err = abs(1 - loss[1] / loss[0] - C * C)
    assert err < 1.0e-9
    fac = (r @ v) / vv
    coeff = np.linalg.lstsq(z[:, [0, 1, 2, 3, 4, 5, 8]], z[:, 6], rcond=None)[0]
    # Subtracting b_ref * 1 from the measured AL data adds b_ref * d.
    # The predicted scale change is b_ref * dv / vv.
    values.update(
        C=C,
        power=C * C,
        scale=fac,
        slope=dv / vv,
        equivalent=-dv / dd,
        free_scale=coeff[-1],
        free_b=coeff[-2],
        identity_error=err,
    )
    return values


def response(D, periods):
    """Projected negative constant absorbed by a four-coefficient circular fit.

    Thin QR for every period. A rank-aware SVD fallback avoids an extra direction
    in a rank-deficient residual model.
    """
    a = D.X / D.sigma[:, None]
    Q = np.linalg.qr(a)[0]
    b = -1 / D.sigma
    d = b - Q @ (Q.T @ b)
    d /= np.linalg.norm(d)
    phase = (2 * np.pi / np.array(periods)[:, None]) * D.t
    H = a[:, 0:2]
    z = np.concatenate((np.cos(phase)[:, :, None] * H, np.sin(phase)[:, :, None] * H), axis=-1)
    z -= Q @ (Q.T @ z)
    L, R = np.linalg.qr(z)
    vals = np.sum((d @ L) ** 2, axis=1)
    bad = np.flatnonzero(
        np.min(abs(np.diagonal(R, axis1=1, axis2=2)), axis=1) < 1.0e-10 * np.linalg.norm(a)
    )
    for j in bad:
        coef = np.linalg.lstsq(z[j], d, rcond=1.0e-10)[0]
        vals[j] = 1 - np.linalg.norm(d - z[j] @ coef) ** 2
    assert np.max(vals) < 1.000000001 and np.min(vals) > -1.0e-10
    return np.clip(vals, 0.0, 1.0)
