import numpy as np, csv, re
from scipy.optimize import least_squares
from numpy import sin, cos, pi, sqrt
from astropy.time import Time

D = pi / 180
mas = D / 3600000
ref = 2451545 + 17.5 * 365.25
pers = 10.63 * 1.022712e-6 * 0.05469


def frame(a, d):
    a *= D
    d *= D
    return np.array(
        [
            [-sin(a), cos(a), 0],
            [-cos(a) * sin(d), -sin(a) * sin(d), cos(d)],
            [cos(a) * cos(d), sin(a) * cos(d), sin(d)],
        ]
    )


R = frame(84.28663598, -80.47167450) @ frame(84.30031972757254, -80.46402106374167).T
g = []
for r in csv.DictReader(open("gcsv")):
    for j, ok in enumerate(r["used_by_agis_al"][1:-1].split(", ")):
        if ok != "true":
            continue

        def a(k):
            return float(r[k][1:-1].split(",")[j])

        g.append(
            [
                (a("obs_time_tcb") + float(r["obs_time_bary_corr"])) / 86400e9
                + 2455197.5,
                a("scan_pos_angle") * D,
                float(r["parallax_factor_al"]),
                a("colour_factor_al"),
                a("centroid_pos_al"),
                a("centroid_pos_error_al"),
                int(r["transit_id"]),
            ]
        )
gt, psi, pf, cf, y, s, ids = np.array(g).T
dt = (gt - ref) / 365.25
ge = sin(psi)
gn = cos(psi)
L = np.array([ge, gn, pf, ge * dt, gn * dt, cf]).T
print("single", len(y), np.linalg.lstsq(L, y, rcond=None)[0])
uni, ix = np.unique(ids, return_inverse=True)
n = len(uni)


def avg(q):
    return np.bincount(ix, q) / np.bincount(ix)


T = Time(avg(gt), format="jd", scale="tcb").tdb.jd
G = np.stack([avg(l) for l in L.T], axis=1)
gy = avg(y)
gs = sqrt(avg(s**2) / np.bincount(ix))
h = [l.split("|") for l in open("hipiad") if re.match(r"^ *[0-9]+\|[NF]", l)]
o, he, hn, hp, hx, hy, hr, hs, rho = np.array(
    [[float(l[k].strip() or 0) for k in [0, 2, 3, 4, 5, 6, 7, 8, 9]] for l in h]
).T
dh = (hx * he + hy * hn) / (he**2 + hn**2)
ht = 2451545 + (dh - 8.75) * 365.25
H = np.array([he, hn]).T @ R[:2, :2]
hd = (ht - ref) / 365.25
HL = np.array([H[:, 0], H[:, 1], hp, H[:, 0] * hd, H[:, 1] * hd, np.zeros(len(h))]).T
yh = hr + hx * 311.97 + hy * 1050.19 + hp * 54.92 - (he * R[0, 2] + hn * R[1, 2]) / mas
C = np.where(np.equal.outer(o, o), rho[:, None], 0.0)
np.fill_diagonal(C, 1)
W = np.linalg.inv(np.linalg.cholesky(C * hs[:, None] * hs))


def rvread(fn, skip):
    t, v, e = np.loadtxt(fn, skiprows=skip, usecols=(0, 1, 2)).T
    print(fn, len(t))
    return nightly(t, v, e)


def nightly(t, v, e):
    # nightly means, preserve formal weights
    days = np.floor(t)
    return np.array(
        [
            [np.average(q[days == k], weights=e[days == k] ** -2) for q in [t, v]]
            + [sum(e[days == k] ** -2) ** -0.5]
            for k in np.unique(days)
        ]
    ).T


rv = [rvread("butler", 22), rvread("h1", 24)]
names = [
    "UCLES",
    "HARPS",
    "ESPRESSO-pre",
    "ESPRESSO-post",
    "CORALIE-98",
    "CORALIE-07",
    "CORALIE-14",
]
data = {k: [] for k in names[2:]}
for line in open("vdam"):
    if not re.match(r"^ *[0-9]+[.]", line):
        continue
    fields = line.split()
    t, v, e = map(float, fields[:3])
    k = fields[3] if "CORALIE" in line else names[2 + int(t > 8400)]
    data[k].append([2450000 + t, v, e])
for k in names[2:]:
    print(k, len(data[k]))
    rv.append(nightly(*np.array(data[k]).T))
rt, rvv, re0 = np.hstack(rv)
inst = np.repeat(np.arange(7), [len(x[0]) for x in rv])
rerr = np.hypot(re0, np.array([5.0, 1.6, 1.5, 1.5, 6.0, 6.0, 6.0])[inst])
ang = 2 * pi * (rt - 2458388) / 124.6
Z = np.column_stack(
    [np.eye(7)[inst], -sin(2 * pi * (rt - 2458519.8068) / 6.267852), sin(ang), cos(ang)]
)
print("epochs", n, len(h), [len(x[0]) for x in rv], np.percentile(gs, [0, 50, 100]))


def kepler(t, p):
    P, e, w, tp, K, i, node = p
    M = 2 * pi * (t - 2458388 - tp) / P
    E = M + e * sin(M)
    for k in range(6):
        E -= (E - e * sin(E) - M) / (1 - e * cos(E))
    X = cos(E) - e
    Y = sqrt(1 - e * e) * sin(E)
    return (
        X * cos(w * D) - Y * sin(w * D),
        X * sin(w * D) + Y * cos(w * D),
        1 - e * cos(E),
    )


def orb(t, p, l, m):
    P, e, w, tp, K, i, node = p
    x, z, _ = kepler(t, p)
    N = D * node
    a = K * P * sqrt(1 - e**2) / (2 * pi * 1731456.84 * sin(i * D))
    return a * (
        x * (l * sin(N) + m * cos(N)) + z * cos(i * D) * (l * cos(N) - m * sin(N))
    )


def rvmodel(t, p):
    x, z, f = kepler(t, p)
    return p[4] * (x / f + p[1] * cos(p[2] * D))


def residual(
    p,
    hip=1,
    jit=0.075,
    mask=None,
    rvuse=True,
    cal=0.0,
    extra=True,
    omit=(),
    block=False,
    freehip=False,
    detail=False,
):
    if mask is None:
        mask = np.ones(n, bool)
    A = G.copy()
    A[:, 2] += orb(T, p, G[:, 0], G[:, 1])
    A[:, 3:5] *= 1 - pers * avg(dt)[:, None]
    err = sqrt(gs**2 + jit**2)
    B = HL.copy()
    B[:, 2] += orb(ht, p, H[:, 0], H[:, 1])
    B[:, 3:5] *= 1 - pers * hd[:, None]
    WW = W * hip
    if cal > 0:
        WW = (
            np.linalg.inv(np.linalg.cholesky(C * hs[:, None] * hs + cal**2 * (H @ H.T)))
            * hip
        )
    if freehip:
        M = WW @ B[:, :2]
        WW = WW - M @ np.linalg.pinv(M) @ WW
    a = np.vstack([A[mask] / err[mask, None], WW @ B])
    b = np.r_[gy[mask] / err[mask], WW @ yh]
    if block:
        dif = T[mask, None] - T[None, mask]
        lower = np.linalg.cholesky(
            np.diag(gs[mask] ** 2 + jit**2 / 2) + jit**2 / 2 * np.exp(-abs(dif) / 5)
        )
        a[: mask.sum()] = np.linalg.solve(lower, A[mask])
        b[: mask.sum()] = np.linalg.solve(lower, gy[mask])
    beta = np.linalg.lstsq(a, b, rcond=None)[0]
    res = a @ beta - b
    er = rerr.copy()
    for k in omit:
        er[inst == k] = 1e12
    z = Z if extra else Z[:, :7]
    f = rvmodel(rt, p) + 0.106 * (rt - ref) / 365.25
    co = np.linalg.lstsq(z / er[:, None], (rvv - f) / er, rcond=None)[0]
    rr = f + z @ co - rvv
    if rvuse:
        res = np.r_[res, rr / er]
    if detail:
        return beta, A @ beta - gy, WW @ (B @ beta - yh), (rr, er, co)
    return res


p0 = np.array([2088.8, 0.642, -30.1, 0.6, 196.1, 63, 274])


def fit(start=p0, **kw):
    r = least_squares(
        lambda p: residual(p, **kw),
        start,
        x_scale="jac",
        bounds=(
            [1600, 0.2, -110, -200, 100, 5, 0],
            [3100, 0.93, 70, 200, 360, 175, 360],
        ),
        ftol=1e-10,
    )
    return r.x, np.sqrt(np.diag(np.linalg.pinv(r.jac.T @ r.jac))), 2 * r.cost
