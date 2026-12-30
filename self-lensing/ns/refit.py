"""Local consistency check and Laplace ephemerides from Gaia epoch data.
Units: mas, days BTJD, km/s, solar masses. Single dark companion, fixed M1.
The catalog fixes the search basin only; no second catalog likelihood.
"""

from rv_diag import *
from signals import mad
from reduce import btime
from scipy.special import expit, logit
from scipy.stats import chi2

C = 2 * np.pi
REF = 936.8747706403956
tmp = Path("chains")
tmp.mkdir(exist_ok=True)


def observations():
    return pd.concat(
        [
            pd.read_parquet(Path(k) / "epoch_astrometry.parquet")
            for k in ["cache", "additional"]
        ],
        ignore_index=True,
    )


def pt(P, e, w, l):
    return REF + P * (w - l) / C


def axes(t, P, e, w, l):
    E = kepler(C * (t - REF) / P + l - w, e)
    X = np.cos(E) - e
    Y = np.sqrt(1 - e * e) * np.sin(E)
    U = X * np.cos(w) - Y * np.sin(w)
    return U, X * np.sin(w) + Y * np.cos(w), U / (1 - e * np.cos(E)) + e * np.cos(w)


def m2(ax, P, m):
    fn = ax**3 / (P / 365.25) ** 2
    b = fn + np.cbrt(fn * m * m)
    for _ in range(7):
        b -= (b**3 / (m + b) ** 2 - fn) * (m + b) ** 3 / (b * b * (b + 3 * m))
    return b


def fit(job):
    r, a, v = job
    sid = r.source_id
    v = v.sort_values("btjd")
    t, sa, ca, pf, y, err = [
        a[n].to_numpy() for n in ["btjd", "sa", "ca", "pf", "y", "sig"]
    ]
    tv, yv, ev = [
        v[k].to_numpy() for k in ["btjd", "radial_velocity", "radial_velocity_error"]
    ]
    # Four linear barycentre parameters plus parallax. Separate the two projected orbital axes.
    dt = (t - REF) / 365.25
    B = np.stack([sa, ca, sa * dt, ca * dt, pf], axis=1)
    w = np.radians(r.w)
    ci = np.cos(np.radians(r.i))
    l = (w + C * (REF - r.tp) / r.P + np.pi) % C - np.pi
    u, b, _ = axes(t, r.P, r.e, w, l)
    H = np.column_stack([B, sa * u - ca * b * ci, ca * u + sa * b * ci])
    sig = np.hypot(err, 0.04)

    def solve(X):
        s = sig
        for _ in range(4):
            beta = np.linalg.lstsq(X / s[:, None], y / s, rcond=None)[0]
            resid = y - X @ beta
            s = sig * np.sqrt(1 + (resid / (3 * sig)) ** 2)
        return beta, resid

    init, res = solve(H)
    al0 = mad(solve(B)[1])
    al1 = mad(res)
    z = dict(
        source_id=sid,
        origin=r.origin,
        active=r.active,
        n_AL=len(y),
        n_RV=len(v),
        al_single_mad=al0,
        al_orbit_mad=al1,
        pi_nom=init[4],
        aph_nom=np.hypot(*init[-2:]),
    )
    if len(v) < 8 or len(y) < 16 or init[4] <= 0:
        return z
    ja = np.clip(np.sqrt(max(0, al1**2 - np.median(err) ** 2)), 0.04, 0.6)
    err = np.hypot(err, ja)
    ev = np.hypot(ev, 2.0)
    O = np.arctan2(init[-2], init[-1])
    a1 = (r.P / 365.25) ** (2 / 3) * r.m2 / (r.m1 + r.m2) ** (2 / 3)
    tt = np.r_[t, tv]
    n = len(t)

    # h,k are e cos omega, e sin omega. Use a longitude at a fixed reference date.
    def resid(p):
        P, h, k, L, cosi, node, ax, pi, ga = p[:9]
        ecc = np.hypot(h, k)
        e = min(ecc, 0.988)
        w = np.arctan2(k, h)
        U, V, R = axes(tt, P, e, w, L)
        Q = sa * (np.sin(node) * U[:n] + np.cos(node) * cosi * V[:n]) + ca * (
            np.cos(node) * U[:n] - np.sin(node) * cosi * V[:n]
        )
        al = B[:, :4] @ p[9:] + pi * (pf + ax * Q)
        K1 = (
            C * 149597870.7 / (86400 * P) * ax * np.sqrt((1 - cosi * cosi) / (1 - e**2))
        )
        return np.r_[
            (y - al) / err, (yv - ga - K1 * R[n:]) / ev, max(0, ecc - 0.988) * 1e4
        ]

    # Restrict the nonlinear search to the catalog frequency basin and physical domain.
    dP = min(0.12 * r.P, max(5 * r.sP, 0.05 * r.P**2 / np.ptp(t)))
    lo = np.r_[
        r.P - dP,
        -0.989,
        -0.989,
        l - 1.8,
        -0.99999,
        O - 1.8,
        a1 * 0.08,
        0.02,
        -2000,
        np.full(4, -np.inf),
    ]
    hi = np.r_[
        r.P + dP,
        0.989,
        0.989,
        l + 1.8,
        0.99999,
        O + 1.8,
        a1 * 4,
        200.0,
        2000,
        np.full(4, np.inf),
    ]
    results = []
    for flip in [0, 1]:
        ang = w + flip * np.pi
        start = np.r_[
            r.P,
            r.e * np.cos(ang),
            r.e * np.sin(ang),
            l + np.pi * flip,
            ci,
            O + np.pi * flip,
            a1,
            init[4],
            np.median(yv),
            init[:4],
        ]
        delta = np.zeros(len(lo))
        delta[[3, 5]] = np.pi * flip
        bounds = lo + delta, hi + delta
        start = np.clip(start, bounds[0] + 1e-7, bounds[1] - 1e-7)
        opt = least_squares(
            resid,
            start,
            bounds=bounds,
            x_scale="jac",
            loss="soft_l1",
            f_scale=2.0,
            max_nfev=175,
        )
        results.append(opt)
    j = int(results[1].cost < results[0].cost)
    best = results[j]
    p = best.x
    P, h, k, L, cosi, node, ax, pi, ga = p[:9]
    e = np.hypot(h, k)
    w = np.arctan2(k, h)
    pred = shape(tv, P, min(0.988, e), w, pt(P, e, w, L))
    Kfit = (
        C
        * 149597870.7
        * ax
        / (86400 * P)
        * np.sqrt((1 - cosi * cosi) / (1 - min(0.988, e) ** 2))
    )
    alr = best.fun[:n]
    vr = best.fun[n:-1]
    redv = vr @ vr / max(1, len(v) - 1)
    reda = alr @ alr / max(1, n - 12)
    delta = 2 * (results[1 - j].cost - best.cost)
    z.update(
        flip=j,
        delta_loss=delta,
        pi_fit=pi,
        P_fit=P,
        e_fit=e,
        i_fit=np.degrees(np.arccos(cosi)),
        K_fit=Kfit,
        m2_fit=m2(ax, P, r.m1),
        rms_RV=np.std(vr * ev),
        chi_AL_red=reda,
        chi_RV_red=redv,
        n_bound=sum(best.active_mask != 0),
        converged=best.success,
        j_AL=ja,
    )
    # Screen pathological or underconstrained local minima, without interpreting the cuts as a likelihood ratio.
    ok = bool(
        best.success
        and not best.active_mask.any()
        and reda < 5
        and redv < 5
        and delta > 9
        and e < 0.975
        and abs(z["m2_fit"] / r.m2 - 1) < 0.4
    )
    z["local_ok"] = ok
    if not ok:
        return z
    scale = 1 / np.linalg.norm(best.jac, axis=0)
    J = best.jac * scale[None, :]
    if np.linalg.cond(J) > 1e7:
        z["local_ok"] = False
        return z
    cov = (
        np.linalg.inv(J.T @ J)
        * np.outer(scale, scale)
        * max(1, (alr @ alr + vr @ vr) / (len(tt) - 13))
    )
    rng = np.random.default_rng(sid % 2**31)
    S = rng.multivariate_normal(p[:9], cov[:9, :9], size=32768)
    P, h, k, L, ci, _, ax, pi, _ = S.T
    e = np.hypot(h, k)
    test = (abs(ci) < 1) & (e < 0.99) & (P > lo[0]) & (P < hi[0]) & (pi > 0) & (ax > 0)
    P, h, k, L, ci, _, ax, pi, _ = S[test].T
    if len(P) < 16384:
        z["local_ok"] = False
        return z
    w = np.arctan2(k, h)
    e = np.hypot(h, k)
    M = m2(ax, P, r.m1)
    a = ax * (r.m1 + M) / M * 215.032
    f = np.pi / 2 - w
    for _ in range(3):
        sin = np.sin(f + w)
        cos = np.cos(f + w)
        fac = 1 - ci**2
        q = 1 - fac * sin**2
        der = e * np.sin(f) / (1 + e * np.cos(f))
        g = der * q - fac * sin * cos
        cur = (
            (e * np.cos(f) + e * e) / (1 + e * np.cos(f)) ** 2 * q
            - 2 * fac * sin * cos * der
            + fac * (sin**2 - cos**2)
        )
        f -= np.where(
            (abs(ci) < 0.38) & (cur > 0.2),
            np.clip(g / np.maximum(cur, 0.2), -0.08, 0.08),
            0,
        )
    E = np.arctan2(np.sqrt(1 - e * e) * np.sin(f), e + np.cos(f))
    tc = REF + P * ((E - e * np.sin(E) + w - L + np.pi) % C - np.pi) / C
    R = a * (1 - e**2) / (1 + e * np.cos(f))
    D = R * np.sin(f + w) * np.sqrt(1 - ci**2)
    b = np.sqrt(np.maximum(0, R * R - D * D)) / r.r1
    tau = r.r1 / (
        C
        * a
        / P
        / np.sqrt(1 - e * e)
        * np.hypot(np.sin(w + f) + e * np.sin(w), ci * (np.cos(w + f) + e * np.cos(w)))
    )
    re = np.sqrt(np.maximum(0, 8.490e-6 * M * D)) / r.r1
    t0 = tc + np.rint((REF - tc) / P) * P
    ref = np.median(t0)
    com = tc + np.rint((ref - tc) / P) * P
    cross = (b < 1) & (D > 0) & (a * (1 - e) > r.r1)
    z.update(
        n_draw=len(P),
        p_cross=cross.mean(),
        P_err=np.std(P),
        m2_err=np.std(M),
        tc16=np.quantile(com, 0.16),
        tc50=np.median(com),
        tc84=np.quantile(com, 0.84),
    )
    if cross.any():
        x = np.column_stack(
            [
                P,
                tc,
                b,
                tau,
                2e6 * re**2 / (1 - 0.5 / 3),
                2e6 * re**2,
                re,
                np.zeros_like(P),
            ]
        )[cross]
        z.update(
            dur_h=np.median(duration(x)) * 24,
            peak_ppm=np.median(x[:, 4] * (0.5 + 0.5 * np.sqrt(1 - x[:, 2] ** 2))),
        )
        np.savez_compressed(tmp / f"{sid}.npz", x=x, n=len(P))
    return z


if __name__ == "__main__":
    d = cohort()
    a = observations()
    v = rvdata()
    rows = [
        (
            SimpleNamespace(**r._asdict()),
            a[a.source_id == r.source_id],
            v[v.source_id == r.source_id],
        )
        for r in d[d.preferred].itertuples()
    ]
    with Pool(5) as pool:
        tab = pd.DataFrame(pool.map(fit, rows, chunksize=5))
    tab.to_csv(out / "epoch_fit.csv", index=False, float_format="%.11g")
    print(tab[["n_AL", "n_RV", "active", "local_ok"]].sum())
    print(
        tab[(tab.n_RV >= 8) & tab.active][
            [
                "source_id",
                "n_RV",
                "flip",
                "delta_loss",
                "P_fit",
                "m2_fit",
                "chi_AL_red",
                "chi_RV_red",
                "local_ok",
                "p_cross",
                "peak_ppm",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )
