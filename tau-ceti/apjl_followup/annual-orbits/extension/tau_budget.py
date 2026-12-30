"""Reconstruct the AF4 annual residual budget for tau Ceti.

Use only the bundled 79 transit rows for tau Ceti. Chi-square sums here
use one unit of weight per retained AF4. Absolute directions are recovered
from the two parallax factors and the barycentric time correction. The
allocation in this diagnostic is conditional on a specified Kepler reference.
"""
import numpy as np
import erfa
from geometry import TAU, YEAR, factors, vals, read, DATA, TARGET, dump
from projection import ellipse

E = 0.01671
PERI = 2457758.096401967
EPOCH = 2451545.0 + 10 * YEAR
C_AU_SEC = 1.0 / 499.00478383615643


def unit(x):
    return x / np.linalg.norm(x, axis=-1)[..., None]


def dot(x, y):
    return np.sum(x * y, axis=-1)


def earth(t):
    """Barycentric positions, TCB to TDB. Solar direction at reception, no aberration."""
    td1, td2 = erfa.tcbtdb(EPOCH, np.asarray(t))
    h, b = erfa.epv00(td1, td2)
    return b["p"], b["p"] - h["p"]


def solve():
    rows = list(read(DATA / (TAU + ".csv.gz")))
    m = (vals(rows, "used_by_agis_al") == 1).sum(1) >= 5
    picked = [x for x, include in zip(rows, m) if include]
    assert len(picked) == 59 and len(set((x["ra0"], x["dec0"]) for x in picked)) == 1

    def v(k):
        return np.array([float(q[k]) for q in picked])

    a, d = np.deg2rad([v("ra0")[0], v("dec0")[0]])
    t = vals(picked, "obs_time_tcb")[:, 3] / 8.64e13
    psi = np.deg2rad(vals(picked, "scan_pos_angle")[:, 3])
    zeta = np.deg2rad(v("zeta"))
    al, ac = v("parallax_factor_al"), v("parallax_factor_ac")
    dt = v("obs_time_bary_corr") * 1.0e-9
    n = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    east = np.array([-np.sin(a), np.cos(a), 0.0])
    north = np.cross(n, east)
    u = np.sin(psi[:, None]) * east + np.cos(psi[:, None]) * north
    h = np.cross(n, u)
    z = np.cos(zeta[:, None]) * h + np.sin(zeta[:, None]) * n
    g = C_AU_SEC * dt[:, None] * n - al[:, None] * u - ac[:, None] * h
    geocentre, sun = earth(t)
    sE = unit(sun - geocentre)
    sG = unit(sun - g)
    aspect = dot(z, sG)
    dist = np.linalg.norm(g - geocentre, axis=1)
    # Reference plane and longitude specified explicitly. Changing them
    # changes a decomposition, never the result of fitting the unit offset.
    mat = erfa.ecm06(2451545.0, 0.0)
    pe, ps = earth(PERI - EPOCH)
    q = mat @ (ps - pe)
    lam = np.arctan2(q[1], q[0])
    P = np.cos(lam) * mat[0] + np.sin(lam) * mat[1]
    Q = -np.sin(lam) * mat[0] + np.cos(lam) * mat[1]

    def ray(e):
        x, y = ellipse(t, YEAR, e, PERI - EPOCH)
        return unit(x[:, None] * P + y[:, None] * Q)

    s0, sK = ray(0.0), ray(E)
    c = np.sqrt(0.5)
    labels = [
        "uniform",
        "earth_eccentricity",
        "earth_ephemeris",
        "observer_direction",
        "field_angle",
        "aspect_and_reconstruction",
    ]
    parts = (
        np.array(
            [
                dot(h, s0),
                dot(h, sK - s0),
                dot(h, sE - sK),
                dot(h, sG - sE),
                dot(z - h, sG),
                c - aspect,
            ]
        ).T
        / c
    )
    x = (t - t.mean()) / YEAR
    L = np.sin(psi)
    M = np.cos(psi)
    X = np.column_stack([L, M, x * L, x * M, al])
    H = np.column_stack([X, factors(t, X, YEAR)])

    def residual(A, y):
        return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]

    const = np.ones(len(t))
    d = residual(X, const)
    r = residual(H, const)
    post = residual(H, parts)
    value = float(r @ r / (d @ d) * 1e6)
    closure = float(max(np.max(abs(parts.sum(1) - 1)), np.max(abs(post.sum(1) - r))))
    assert closure < 1.0e-11 and np.linalg.norm(post[:, 0]) < 1.0e-10
    assert abs(value - 47.7768) < 0.0002
    indiv = 1.0e6 * (post * post).sum(0) / (d @ d)
    signed = 1.0e6 * post.T @ r / (d @ d)
    omit = 1.0e6 * ((r[:, None] - post) ** 2).sum(0) / (d @ d)
    assert abs(signed.sum() - value) < 1.0e-7
    result = {
        k: dict(standalone_ppm=p, allocated_ppm=s, omission_ppm=q)
        for k, p, s, q in zip(labels, indiv, signed, omit)
    }

    def bounds(a):
        return [float(min(a)), float(max(a))]

    return dict(
        visits=len(t),
        tcb_span_days=np.ptp(t),
        pericentre_jd_tcb=PERI,
        e=E,
        reference_longitude_deg=np.rad2deg(lam) % 360,
        separation_au=bounds(dist),
        angle_deg=bounds(np.rad2deg(np.arccos(aspect))),
        max_abs_zeta_deg=float(max(abs(v("zeta")))),
        max_closure=closure,
        residual_ppm=value,
        components=result,
        erfa=erfa.__version__,
    )


if __name__ == "__main__":
    r = solve()
    print(r)
    dump(TARGET / "tau_budget.json", r)
