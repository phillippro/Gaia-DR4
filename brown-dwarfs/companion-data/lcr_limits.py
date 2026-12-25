"""Invert the night sign test at each specified circular orbit.

For a trial RV waveform subtract it before flipping nights. Test the
residuals at the same frequency. At each phase find the largest amplitude
that the test could still accept. Average the excluded upper rays over
isotropic orientation. No noise injection or independent-pixel likelihood
is needed. No prior over companion occurrence or mass is implied.
"""
import numpy as np
from scipy.optimize import brentq

from inventory import save
from lcr_fast import NightModel, obs
from orbits import KM, MJ, TAU, YR


def invert(obj, P, n=1024, alpha=0.01):
    from lcr_fast import basis

    X = obj.proj @ basis(obj.t, obj.dt, np.array([1.0 / P]))[0]
    # Whiten the two signal coordinates. Q has orthonormal columns.
    Q, R = np.linalg.qr(X)
    signs = obj.signs
    z = (signs @ obj.resid) @ Q
    sections = (obj.window[:, :, None] * Q[None, :, :]).transpose(0, 2, 1) @ X
    v = (signs @ sections.reshape(len(sections), -1)).reshape(len(signs), 2, 2)
    assert np.allclose(v[0], R)
    # Score for a given sign vector is || z - v u K ||^2 with
    # u=(cos phase, sin phase). Compare the observed signs to all others.
    phi = TAU * np.arange(n) / n
    u = np.stack([np.cos(phi), np.sin(phi)])
    mat = v.transpose(0, 2, 1) @ v
    U = np.stack([u[0] ** 2, 2.0 * u[0] * u[1], u[1] ** 2])
    a = (mat[0] - mat).reshape(len(mat), 4)[:, [0, 1, 3]] @ U
    assert a.min() > -1.0e-7
    a = np.maximum(a, 0.0)
    dot = np.sum(z[:, :, None] * v, axis=1)
    b = (dot - dot[0]) @ u  # quadratic coefficient of K is a, linear one is 2b
    yy = np.sum(z * z, axis=1)
    c = yy[0] - yy[:, None] - 1.0e-9
    disc = b * b - a * c
    roots = np.divide(-b + np.sqrt(np.maximum(disc, 0.0)), a, out=np.zeros_like(a), where=a > 0.0)
    roots[disc < 0.0] = 0.0
    # Make degeneracies conservative, including sign pattern 0 itself.
    roots[a < 1.0e-11] = np.inf
    roots = np.maximum(roots, 0.0)
    allowed = int(np.floor(len(z) * alpha))
    upper = np.partition(roots, -allowed - 1, axis=0)[-allowed - 1]
    assert np.isfinite(upper).all()
    # Direct sign enumeration at selected phases just above the boundary.
    for i in range(0, n, 23):
        amp = upper[i] + max(1e-4, 0.001 * upper[i])
        r = obj.y - X @ (amp * u[:, i])
        h = (signs @ (obj.window * r[None, :])) @ Q
        stat = np.sum(h * h, axis=1)
        assert np.mean(stat >= stat[0] - 1.0e-10) <= alpha
    return upper


def orientations(kmax, k):
    return np.mean(np.sqrt(np.maximum(0.0, 1.0 - (kmax / k) ** 2)))


def main():
    t, dt, y, err, g, d = obs()
    records = []
    thresholds = []
    for mode, alpha in [
        ("night", 0.01),
        ("equal", 0.01),
        ("trend", 0.01),
        ("night5", 0.05),
        ("cluster5", 0.05),
    ]:
        obj = NightModel(t, dt, y, err, g, mode.rstrip("5"))
        for P in [0.25, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0]:
            upper = invert(obj, P, alpha=alpha)
            bound = lambda u: brentq(
                lambda k: orientations(u, k) - 0.95, 1.0e-6, max(1.0, 10.0 * u.max())
            )
            k95 = bound(upper)
            for h, M in zip("AB", d["masses"]):
                k1 = TAU * KM * (M / MJ * (P / YR) ** 2) ** (1.0 / 3.0) / P / M
                thresholds.append(
                    dict(
                        mode=mode,
                        host=h,
                        total_mj=M,
                        period_d=P,
                        nphase=len(upper),
                        nnull=len(obj.signs),
                        test_alpha=alpha,
                        upper_min_kms=upper.min(),
                        upper_med_kms=np.median(upper),
                        upper_max_kms=upper.max(),
                        K95_edge_kms=k95,
                        coarse95=bound(upper[::2]),
                        mass95_orientation_mj=k95 / k1 if k95 / k1 <= min(13.0, M / 2.0) else "",
                    )
                )
                for m in [0.01, 0.03, 0.1, 0.1793, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 13.0]:
                    k = k1 * m
                    frac = orientations(upper, k)
                    records.append(
                        dict(
                            mode=mode,
                            test_alpha=alpha,
                            host=h,
                            period_d=P,
                            total_mj=M,
                            mass_mj=m,
                            K_edge_kms=k,
                            rejected_fraction=frac,
                            coarse_fraction=orientations(upper[::2], k),
                        )
                    )
            print(mode, P, k95, flush=True)
    save("results/lcr_limits.csv", thresholds)
    save("results/lcr_orientations.csv", records)


if __name__ == "__main__":
    main()
