"""Local conditional orbit diagnostics. RV and Hip2 in archive format.
Optional validated Gaia AF transit data, or a separate catalogue mode.
No DR4 means are manufactured from Gaia scanning predictions.
"""
import argparse, csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from numpy import pi, cos, sin, sqrt

# Search centres only, from Xiao E1, Masuda T1 and NASA pscomppars.
P0 = {
    "HAT-P-13": 446,
    "HAT-P-17": 5584,
    "HAT-P-2": 8225,
    "HAT-P-44": 872,
    "HD219134": 2212,
    "HD75732": 5084,
    "HD80653": 871,
    "HD86226": 1628,
    "HIP54597": 3283,
    "KELT-6": 1276,
    "Kepler-407": 2096,
    "TIC139270665": 1010,
    "TOI-969": 803,
    "WASP-41": 421,
    "WASP-8": 9608,
    "HAT-P-11": 3632,
    "HD118203": 4997,
    "HD73344": 5849,
    "TOI-2295": 966,
    "TOI-2537": 1886,
    "WASP-53": 2862,
    "WASP-81": 1297,
    "HD137496": 480,
    "TOI-1736": 570,
    "pi Men": 2089,
    "HD50554": 1223,
    "Kepler-94": 816,
    "WASP-132": 1817,
}
# Orbital and OrbitalAlternative inclinations only, Masuda Table 1.
GI = {
    "HD137496": (109.9, 15.8),
    "TOI-1736": (89.1, 10.4),
    "pi Men": (63.8, 2.3),
    "HD50554": (81.4, 5.2),
    "Kepler-94": (112.5, 5.7),
    "WASP-132": (89.4, 5.6),
}
INNER = {
    "pi Men": [6.267852, 124.6],
    "HD75732": [0.7365474, 14.6516, 44.39, 260.58],
    "HD219134": [3.092926, 6.76458, 22.717, 46.859, 94.2],
    "HAT-P-11": [4.8878024],
    "HD73344": [15.611, 65.94],
    "WASP-132": [1.01154, 7.13352],
}


def xy(t, P, e, M):
    a = (2 * pi * t / P + M + pi) % (2 * pi) - pi
    E = a + 0.85 * e * np.sign(a)
    for _ in range(9):
        E -= (E - e * sin(E) - a) / (1 - e * cos(E))
    return cos(E) - e, sqrt(1 - e * e) * sin(E), 1 - e * cos(E)


def projector(B, error):
    Q = np.linalg.qr(B / error[:, None], mode="reduced")[0]

    def apply(y):
        z = y / error if y.ndim == 1 else y / error[:, None]
        return z - Q @ (Q.T @ z)

    return apply


def load_rv(root, name):
    n = "HD39091" if name == "pi Men" else name
    rows = []
    for path in sorted((root / n).glob(n + "_*")):
        if path.suffix not in [".dat", ".vels"] or "ELODIE2" in path.name:
            continue
        if name == "WASP-41" and path.stem.endswith("_HARPS"):
            continue
        t, v, s = np.loadtxt(path, skiprows=1, usecols=(0, 1, 2), ndmin=2).T
        t[t < 100000] += 2400000
        if name == "pi Men":
            v -= 0.106 * (t - 2458000) / 365.25
        for time, vel, err in zip(t, v, s):
            if (
                2400000 < time < 2462000
                and err > 0
                and np.isfinite([time, vel, err]).all()
            ):
                rows.append(
                    (
                        time,
                        vel,
                        err,
                        path.stem
                        + (
                            "_post"
                            if "ESPRESSO" in path.stem and time > 2458400
                            else ""
                        ),
                    )
                )
    return rows


def hip(root, n, hp):
    if n == "pi Men":
        n = "HD39091"
    for label in [n, "HIP" + hp]:
        path = root / label / (label + "_hip2.abs")
        if not path.exists():
            continue
        t, orb, dt, pf, l, m, y, err = np.loadtxt(path, skiprows=1).T
        B = np.column_stack([l, m, l * dt, m * dt, pf])
        ok = (err > 0) & np.isfinite(y + err + B.sum(1) + t)
        plx = float(
            (root / label / (label + "_hipgaia.hg123"))
            .read_text()
            .splitlines()[1]
            .split()[5]
        )
        return (
            t[ok],
            l[ok],
            m[ok],
            y[ok],
            projector(B[ok], np.hypot(err[ok], 2.16)),
            plx,
        )


def gaia(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    if (
        not rows
        or any(r["source_id"] != path.stem for r in rows)
        or len(set(r["transit_id"] for r in rows)) != len(rows)
    ):
        raise ValueError("Mismatched source or duplicate transit")
    d = np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))
    t, l, m, pf, col, y, err = [
        d[k] for k in ("jd_tdb", "east", "north", "pf", "colour", "al_mas", "err_mas")
    ]
    dt = (t - 2457936.875) / 365.25
    B = np.column_stack([l, m, l * dt, m * dt, pf])
    if np.linalg.matrix_rank(np.column_stack([B, col])) > 5:
        B = np.column_stack([B, col])
    if (
        len(t) < 12
        or np.any(err <= 0)
        or np.linalg.matrix_rank(B) < 5
        or not np.isfinite(t + l + m + pf + col + y + err).all()
    ):
        raise ValueError(path)
    return t, l, m, y, projector(B, err), float(d["parallax_mas"][0])


def fit(root, row, gdir=None, no_summary=False, curves=None, drift=True):
    name = row["host"]
    data = load_rv(root, name)
    out = dict(
        host=name, nrv=len(data), nhip=0, ngaia=0, summary=0, status="no RV input"
    )
    if not data:
        return out
    t, v, err, inst = zip(*data)
    t = np.array(t)
    if name not in P0:
        out["status"] = "unseeded or sparse"
        return out
    P = P0[name]
    out["cycles"] = round(np.ptp(t) / P, 2)
    if np.ptp(t) / P < 0.35:
        out["status"] = "short arc"
        return out
    ti = np.median(t)
    ix = np.unique(inst, return_inverse=True)[1]
    B = list(np.eye(ix.max() + 1)[ix].T)
    if name == "HAT-P-13" or (drift and name == "TOI-1736"):
        B.append((t - ti) / 365.25)
    for period in INNER.get(name, [float(row["period_min_d"] or 0)]):
        if not period:
            continue
        for j in range(
            1,
            {
                "HAT-P-2": 10,
                "TOI-2295": 3,
                "HAT-P-13": 2,
                "HD118203": 6,
                "HAT-P-11": 3,
                "WASP-8": 4,
                "TOI-2537": 3,
                "HAT-P-17": 3,
            }.get(name, 1)
            + 1,
        ):
            a = 2 * pi * j * (t - ti) / period
            B.extend([sin(a), cos(a)])
    floor = max(3.0, np.median(err))
    proj = projector(np.column_stack(B), np.hypot(err, floor))
    obs = proj(np.array(v))

    def basis(q):
        X, Y, D = xy(t - ti, *q)
        return proj(np.column_stack([X / D + q[1], -Y / D]))

    def trial(q):
        Z = basis(q)
        a, b = np.linalg.lstsq(Z, obs, rcond=None)[0]
        return np.r_[q, np.hypot(a, b), np.arctan2(b, a)]

    def rv(u):
        return obs - basis(u[:3]) @ (u[3] * np.array([cos(u[4]), sin(u[4])]))

    def score(z):
        return np.sum(np.hypot(z, 2) - 2)

    starts = [
        trial([P, e, M])
        for e in (0.1, 0.45, 0.75, 0.85)
        for M in np.arange(24) * pi / 12
    ]
    lo = [0.7 * P, 0.00001, -np.inf, 0, -np.inf]
    hi = [1.3 * P, 0.93, np.inf, 5000, np.inf]

    def opt(fun, q, low, high, n=180):
        return least_squares(
            fun,
            q,
            bounds=(low, high),
            loss="soft_l1",
            f_scale=2.0,
            max_nfev=n,
            x_scale="jac",
        )

    best = min(
        [opt(rv, q, lo, hi) for q in sorted(starts, key=lambda u: score(rv(u)))[:4]],
        key=lambda a: a.cost,
    )
    u = best.x
    h = hip(root, name, row["hip"])
    astro = [] if h is None else [h]
    if h is not None:
        out["nhip"] = len(h[0])
    gp = gdir / (row["dr4"] + ".csv") if gdir and row["dr4"] else None
    summary = None
    if gp and gp.exists() and row.get("epoch_status", "ready") == "ready":
        astro.append(gaia(gp))
        out["ngaia"] = len(astro[-1][0])
    elif not no_summary and name in GI:
        summary = GI[name]
        out["summary"] = 1

    def joint(q):
        P1, e, M, K, w, i, node = q
        res = [rv(q)]
        if summary:
            res.append([(np.degrees(i) - summary[0]) / summary[1]])
        for ta, l, m, y, pr, parallax in astro:
            X, Y, D = xy(ta - ti, P1, e, M)
            a = K * P1 * sqrt(1 - e * e) * parallax / (2 * pi * 1731456.8368 * sin(i))
            x = X * cos(w) - Y * sin(w)
            z = X * sin(w) + Y * cos(w)
            signal = a * (
                x * (l * sin(node) + m * cos(node))
                + z * cos(i) * (l * cos(node) - m * sin(node))
            )
            res.append(pr(y - signal))
        return np.concatenate(res)

    if astro:
        ip = np.deg2rad(summary[0]) if summary else pi / 2
        starts = [
            np.r_[u, i, node]
            for i in ([ip] if summary else [pi / 4, pi / 2, 3 * pi / 4])
            for node in np.arange(6) * pi / 3
        ]
        best = min(
            [
                opt(joint, q, lo + [0.1, -np.inf], hi + [pi - 0.1, np.inf], 100)
                for q in sorted(starts, key=lambda q: score(joint(q)))[:3]
            ],
            key=lambda a: a.cost,
        )
        u = best.x
        out["i_profile"] = round(np.degrees(u[5]), 3)
        out["node_profile"] = round(np.degrees(u[6]) % 360, 3)
    elif summary:
        out["i_profile"] = summary[0]
    P1, e, M, K, w = u[:5]
    out.update(
        P_days=round(P1, 4),
        e=round(e, 5),
        K_mps=round(K, 3),
        M_rad=round(M % (2 * pi), 6),
        omega_rad=round(w % (2 * pi), 6),
        ref_jd=ti,
        mad_sigma=round(np.median(abs(rv(u))) * 1.4826, 2),
        status="screen",
    )
    if not best.success or abs(P1 / P - 1) > 0.295 or e > 0.925 or K > 4999:
        out["status"] = "boundary or convergence"
    elif out["cycles"] < 1:
        out["status"] = "partial orbit"
    elif out["mad_sigma"] > 3:
        out["status"] = "large residuals"
    if astro or summary:
        # Conditional nodal marginal at fixed profiled spectroscopic elements.
        from scipy.special import logsumexp

        inc = np.deg2rad(np.arange(0.125, 180, 0.25))[:, None]
        no = np.arange(180)[None, :] * pi / 90
        chi = np.zeros((len(inc), 180))
        for ta, l, m, y, pr, parallax in astro:
            X, Y, D = xy(ta - ti, P1, e, M)
            a = K * P1 * sqrt(1 - e * e) * parallax / (2 * pi * 1731456.8368)
            x = X * cos(w) - Y * sin(w)
            z = X * sin(w) + Y * cos(w)
            A = pr(np.column_stack([y, a * x * l, a * x * m, a * z * l, a * z * m]))
            cs, sn = cos(no) / sin(inc), sin(no) / sin(inc)
            F = np.stack(
                [np.ones_like(cs), -sn, -cs, -cos(inc) * cs, cos(inc) * sn], axis=-1
            )
            chi += np.sum((F @ (A.T @ A)) * F, axis=2)

        def stats(L):
            q = logsumexp(-L / 2, axis=1) + np.log(sin(inc[:, 0]))
            q = np.exp(q - logsumexp(q))
            return np.interp(
                [0.16, 0.5, 0.84], np.cumsum(q) - q / 2, np.degrees(inc[:, 0])
            )

        if summary:
            chi += ((np.degrees(inc) - summary[0]) / summary[1]) ** 2
        # Pass the conditional likelihood without an isotropic prior.
        if (
            curves is not None
            and astro
            and (summary or out["ngaia"])
            and out["status"] == "screen"
        ):
            ll = logsumexp(-chi / 2, axis=1)
            if not curves:
                curves["i_deg"] = np.degrees(inc[:, 0])
            curves[name] = ll - ll.max()
        out.update(dict(zip(["i16", "i50", "i84"], np.round(stats(chi), 2))))
        # A Hip-only maximum can pile up at very low sin i. Never use it as a detection.
        if not summary and not out["ngaia"]:
            out["i_profile"] = out["node_profile"] = ""
        if summary and not astro:
            out["i_profile"] = ""
    return out


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("archive", type=Path)
    a.add_argument("--gaia", type=Path)
    a.add_argument("--coverage", default="coverage.csv")
    a.add_argument("--curves", type=Path)
    a.add_argument(
        "--without-drift", action="store_true", help="Omit the TOI-1736 linear trend"
    )
    a.add_argument("--no-summary", action="store_true")
    a.add_argument("--out", default="orbit_screen.csv")
    a = a.parse_args()
    rows = []
    curves = {}
    for row in csv.DictReader(open(a.coverage)):
        r = fit(a.archive, row, a.gaia, a.no_summary, curves, not a.without_drift)
        rows.append(r)
        print(
            row["host"],
            r["status"],
            r.get("P_days"),
            r.get("e"),
            r.get("K_mps"),
            r.get("i_profile"),
            r.get("mad_sigma"),
            flush=True,
        )
    with open(a.out, "w") as f:
        w = csv.DictWriter(
            f,
            fieldnames=list(dict.fromkeys(k for r in rows for k in r)),
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)
    if a.curves:
        if not curves:
            raise RuntimeError("No usable astrometric likelihoods")
        np.savetxt(
            a.curves,
            np.column_stack(list(curves.values())),
            fmt="%.8g",
            header=",".join(curves),
            delimiter=",",
            comments="",
        )
