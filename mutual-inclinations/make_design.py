"""Produce noise-weighted sufficient designs with no observed signals.
python make_design.py ARCHIVE ARCHIVE/gaia_dr4_search_20261219/pilot
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.spatial.transform import Rotation
from fetch_epochs import transits

GM_SUN = 132712440041.27942
AUYR = 149597870700 / 31557600
D = np.pi / 180
OFFSETS = np.array([0.0, 7.0, 17.0, 26.0])


def elements():
    a, e, i, L, w, O, gm = pd.read_csv("solar_elements.csv").iloc[:, 1:].values.T
    q = gm / GM_SUN
    n = np.sqrt(4 * np.pi ** 2 * (1 + q) / a ** 3)
    B = Rotation.from_euler("ZXZ", np.c_[O, i, w - O], degrees=True).as_matrix()
    return a, e, (L - w) * D, q, n, B


def templates(root, pilot):
    out = {}
    for row in pd.read_csv(pilot / "epoch_data_audit.csv", dtype=str).itertuples():
        h = row.target
        b = (pilot / (h + "_epoch_astrometry.xml")).read_bytes()
        g = transits(b, row.source_id, 1.0, floor=0)
        hi = np.loadtxt(root / h / (h + "_hip2.abs"), skiprows=1)
        hi = hi[(hi[:, -1] > 0) & np.isfinite(hi).all(axis=1)]
        r = pd.read_csv(pilot / (h + "_rv.csv"))
        r = r[(r.erv > 0) & np.isfinite(r.time_bjd + r.erv)].drop_duplicates(
            ["dataset", "time_bjd"]
        )
        t = np.r_[hi[:, 0], g.jd_tdb, r.time_bjd]
        meta = dict(
            host=h,
            source_id=row.source_id,
            nhip=len(hi),
            nccd=g.n_ccd.sum(),
            ngaia=len(g),
            nrv=len(r),
            rv_years=np.ptp(r.time_bjd) / 365.25,
            rv_groups=r.dataset.nunique(),
            hip_med_mas=np.median(hi[:, -1]),
            gaia_formal_mas=np.median(g.err_mas),
            rv_formal_mps=np.median(r.erv),
        )
        out[h] = (hi, g, r, (t - 2451545) / 365.25, meta)
    return out


def solar(t, offset):
    # Approximate JPL J2000 mean elements as osculating initial conditions.
    # Shift the whole configuration in mean anomaly, preserving both poles.
    import rebound

    a, e, M, q, n, B = elements()
    M = M + offset * n
    sim = rebound.Simulation()
    sim.G = 4 * np.pi ** 2
    sim.add(m=1)
    for j in range(8):
        E = M[j]
        for _ in range(12):
            E -= (E - e[j] * np.sin(E) - M[j]) / (1 - e[j] * np.cos(E))
        c, s = np.cos(E), np.sin(E)
        u = a[j] * B[j, :, :2] @ np.array([c - e[j], np.sqrt(1 - e[j] ** 2) * s])
        v = (
            n[j]
            * a[j]
            / (1 - e[j] * c)
            * B[j, :, :2]
            @ np.array([-s, np.sqrt(1 - e[j] ** 2) * c])
        )
        sim.add(m=q[j], x=u[0], y=u[1], z=u[2], vx=v[0], vy=v[1], vz=v[2])
    sim.move_to_com()
    state = np.empty((len(t), 6))
    for sign in [1, -1]:
        ss = sim.copy()
        ss.integrator = "ias15"
        for j in np.argsort(sign * t):
            if sign * t[j] < 0:
                continue
            ss.integrate(t[j])
            p = ss.particles[0]
            state[j] = p.xyz + p.vxyz
    xy, vel = kepler(t, offset)
    return np.c_[xy, state[:, :3]], np.c_[vel, state[:, 3:]]


def kepler(t, offset):
    a, e, M, q, n, B = elements()
    x = []
    v = []
    for j in (4, 5):
        m = M[j] + (t + offset) * n[j]
        E = m.copy()
        for _ in range(6):
            E -= (E - e[j] * np.sin(E) - m) / (1 - e[j] * np.cos(E))
        c, s = np.cos(E), np.sin(E)
        f = np.sqrt(1 - e[j] ** 2)
        A = -q[j] * a[j] / (1 + q[j])
        x.append(A * np.c_[c - e[j], s * f])
        v.append((A * n[j] / (1 - e[j] * c))[:, None] * np.c_[-s, c * f])
    return np.hstack(x), np.hstack(v)


def reduce_design(X, Z, err):
    # Profile all linear nuisance parameters, preserving Gaussian inner products.
    Z = Z / err[:, None]
    X = X / err[:, None]
    Q = np.linalg.svd(Z, full_matrices=False)[0][:, : np.linalg.matrix_rank(Z)]
    A = X - Q @ (Q.T @ X)
    R = np.linalg.qr(A, mode="r")
    assert np.allclose(A.T @ A, R.T @ R, atol=1e-10)
    return R


def compress(
    hi, g, r, t, pos, vel, h_floor=2.16, g_floor=0.05, rv_floor=1.0, mode="base"
):
    h = len(hi)
    na = h + len(g)
    l = np.r_[hi[:, 4], g.east]
    m = np.r_[hi[:, 5], g.north]
    x = t[:na] - 17.5
    Z = np.c_[l, m, l * x, m * x, np.r_[hi[:, 3], g.pf], np.r_[np.zeros(h), g.colour]]
    X = np.hstack([pos[:na] * l[:, None], pos[:na] * m[:, None]])
    err = np.hypot(
        np.r_[hi[:, -1], g.err_mas],
        np.r_[np.full(h, h_floor), np.full(len(g), g_floor)],
    )
    if mode == "noHip":
        A = reduce_design(X[h:], Z[h:], err[h:])
    else:
        A = reduce_design(X, Z, err)
    V = reduce_design(
        vel[na:] * AUYR,
        pd.get_dummies(r.dataset).values,
        np.hypot(r.erv.values, rv_floor),
    )
    return A, V


def build(root, pilot):
    data = templates(root, pilot)
    pd.DataFrame(v[-1] for v in data.values()).to_csv(
        "cadences.csv", index=False, float_format="%.7g"
    )
    t, ids = np.unique(
        np.concatenate([r[3] for r in data.values()]), return_inverse=True
    )
    designs = {}
    for j, dt in enumerate(OFFSETS):
        pos, vel = solar(t, dt)
        i = 0
        for k, (hi, g, r, tt, meta) in enumerate(data.values()):
            pick = ids[i : i + len(tt)]
            i += len(tt)
            for mode, kw in [
                ("base", {}),
                ("noHip", {}),
                ("floor100", dict(g_floor=0.1)),
            ]:
                A, V = compress(hi, g, r, tt, pos[pick], vel[pick], mode=mode, **kw)
                designs[f"{k}_{j}_{mode}"] = A
                if mode == "base":
                    designs[f"{k}_{j}_rv"] = V
        print("phase", j, flush=True)
    np.savez_compressed("solar_design.npz", **designs)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("pilot", type=Path)
    args = p.parse_args()
    build(args.root, args.pilot)
