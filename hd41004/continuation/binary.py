"""HD 41004. Conditional two-Keplerian reflex model plus an outer A–B orbit."""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import least_squares

TAU = 2 * np.pi
YEAR = 365.25
AU = 149597870700.0
SPEED = AU / (YEAR * 86400)
EPOCH = 2451545.0 + 17.5 * YEAR
REF_A, REF_B = 2452500.0, 2452250.0
DEFAULT = Path(__file__).resolve().parents[4] / "dwarfs/data/combined/HD41004"
FILES = ("HD41004_COR04.dat", "bkp/HD41004AB_COR04.dat", "HD41004_SOAR.rel2")
PARAMS = (
    "east_mas north_mas z_au east_rate_masyr north_rate_masyr vz_fraction "
    "P_A_d e_A M_A_rad omega_A_rad K_A_mps cos_i_A node_A_rad "
    "P_B_d e_B M_B_rad omega_B_rad K_B_mps"
).split()


def provenance(paths):
    return {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in paths}


def save_json(path, result):
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def write_table(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, delimiter="\t", fieldnames=list(rows[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def load(folder):
    for name, header in zip(FILES, ("BJD RV eRV", "BJD RVA RVB", "BJD sep esep pa epa")):
        with (folder / name).open() as stream:
            if stream.readline().split() != header.split():
                raise ValueError(f"Unexpected column layout in {name}")
    a, ab, rel = [np.loadtxt(folder / name, skiprows=1, ndmin=2) for name in FILES]
    for table, width in zip((a, ab, rel), (3, 3, 5)):
        if (
            len(table) == 0
            or table.shape[1] != width
            or not np.isfinite(table).all()
            or np.any(np.diff(table[:, 0]) <= 0)
        ):
            raise ValueError("Expected finite, sorted, unique observations")
    # Only accept this original CORALIE98 snapshot. Never use a publication
    # year as a hardware era or pool a later setup under the same RV offset.
    if min(a[0, 0], ab[0, 0]) < 2450814.5 or max(a[-1, 0], ab[-1, 0]) >= 2454101.5:
        raise ValueError("Check instrument epochs before combining additional RVs")
    indices = np.searchsorted(a[:, 0], ab[:, 0])
    if (
        np.any(indices >= len(a))
        or not np.array_equal(a[indices, 0], ab[:, 0])
        or not np.allclose(a[indices, 1], ab[:, 1] * 1000, rtol=0, atol=1e-6)
    ):
        raise ValueError("Shared CORALIE A exposures do not match")
    if np.any(rel[:, [1, 2, 4]] <= 0):
        raise ValueError("Invalid separation or uncertainty")
    return a[:, :2].T, (ab[:, 0], ab[:, 2] * 1000), rel.T


def kepler(mean, e):
    m = (mean + np.pi) % TAU - np.pi
    E = m + 0.85 * e * np.sign(m)
    for _ in range(12):
        step = (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
        E -= step
        if np.max(np.abs(step)) < 2e-13:
            break
    return E


def ellipse(mean, e, omega):
    E = kepler(mean, e)
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    c, s = np.cos(omega), np.sin(omega)
    # u on the receding node, v perpendicular to it in the orbit.
    return x * c - y * s, x * s + y * c, (x * c - y * s) / (1 - e * np.cos(E)) + e * c


def sky(u, v, node, ci):
    s, c = np.sin(node), np.cos(node)
    return np.array([s * u + c * ci * v, c * u - s * ci * v])


def state(params, mtot, plx):
    """Relative Cartesian state at J2017.5, with positive z receding.

    The last coordinate is a fraction of the available radial velocity at
    a semimajor axis of 600 AU. This keeps every fit bound.
    """
    east, north, z, ve, vn, fraction = params[:6]
    r = np.array([east / plx, north / plx, z])
    r0 = np.linalg.norm(r)
    mu = TAU ** 2 * mtot
    vz = fraction * np.sqrt(mu * (2 / r0 - 1 / 600.0) - (ve ** 2 + vn ** 2) / plx ** 2)
    v = np.array([ve / plx, vn / plx, vz])
    a = 1 / (2 / r0 - v @ v / mu)
    ecos, esin = 1 - r0 / a, r @ v / np.sqrt(mu * a)
    return r, v, a, np.hypot(ecos, esin), np.arctan2(esin, ecos), esin


def outer(t, params, mtot, plx):
    """B minus A, (east, north) in AU and receding RV in m/s, via f,g."""
    r, v, a, e, e0, esin = state(params, mtot, plx)
    r0 = np.linalg.norm(r)
    dt = (t - EPOCH) / YEAR
    n = TAU * np.sqrt(mtot / a ** 3)
    E = kepler(e0 - esin + n * dt, e)
    c, s = 1 - np.cos(E - e0), np.sin(E - e0)
    # Equivalent to dt - (delta_E - sin(delta_E))/n, without branch jumps.
    f, g = 1 - a * c / r0, (r0 / a * s + esin * c) / n
    radius = a * (1 - e * np.cos(E))
    fd, gd = -n * a * a * s / (radius * r0), 1 - a * c / radius
    return r[:2, None] * f + v[:2, None] * g, SPEED * (r[2] * fd + v[2] * gd)


def inner(t, params, ref):
    p, e, m, omega, k = params[:5]
    u, v, rv = ellipse(m + TAU * (t - ref) / p, e, omega)
    return u, v, k * rv


def reflex_axis(params):
    p, e, _, _, k, ci = params[:6]
    return k * p * 86400 / TAU / AU * np.sqrt((1 - e * e) / (1 - ci * ci))


def reflex(t, params):
    u, v, _ = inner(t, params, REF_A)
    return reflex_axis(params) * sky(u, v, params[6], params[5])


class Joint:
    def __init__(self, data, ma=0.70, mb=0.40, plx=25.17, floor=0.0, gamma_width=None):
        (self.ta, self.ya), (self.tb, self.yb), self.rel = data
        self.ma, self.mb, self.plx, self.floor = ma, mb, plx, floor
        self.total = ma + mb
        self.gamma_width = gamma_width
        self.t = np.r_[self.ta, self.tb, self.rel[0]]
        self.na, self.nb = len(self.ta), len(self.tb)
        self.settings = dict(
            mass_A_system_solar=ma,
            mass_B_system_solar=mb,
            parallax_mas=plx,
            relative_floor_mas=floor,
            weight_scales_mps=[10.0, 600.0],
            gamma_width_mps=gamma_width,
        )

    def predict(self, params):
        tas, tbs, tr = np.split(self.t, [self.na, self.na + self.nb])
        pos, vel = outer(self.t, params, self.total, self.plx)
        a = -vel[: self.na] * self.mb / self.total
        b = vel[self.na : self.na + self.nb] * self.ma / self.total
        rv_a = inner(tas, params[6:], REF_A)[2]
        rv_b = inner(tbs, params[13:], REF_B)[2]
        xy = self.plx * (pos[:, -len(tr) :] - reflex(tr, params[6:]))
        return a, b, rv_a, rv_b, xy

    def offsets(self, da, db):
        ga, gb = da.mean(), db.mean()
        if self.gamma_width is not None:
            va, vb = 10.0 ** 2 / self.na, 600.0 ** 2 / self.nb
            diff = (ga - gb) / (self.gamma_width ** 2 + va + vb)
            ga, gb = ga - va * diff, gb + vb * diff
        return ga, gb

    def residual(self, params):
        a, b, va, vb, (east, north) = self.predict(params)
        da, db = self.ya - a - va, self.yb - b - vb
        _, sep, esep, pa, epa = self.rel
        angle = (np.arctan2(east, north) - np.radians(pa) + np.pi) % TAU - np.pi
        ga, gb = self.offsets(da, db)
        link = [] if self.gamma_width is None else [(ga - gb) / self.gamma_width]
        return np.r_[
            (da - ga) / 10,
            (db - gb) / 600,
            (np.hypot(east, north) - sep) / np.hypot(esep, self.floor),
            angle / np.hypot(np.radians(epa), self.floor / sep),
            link,
        ]

    def fit(self, start, period=None, emax=0.95, max_nfev=200, method="trf", cos_i=None):
        # Profile over independent gamma velocities. No free linear drift.
        lo = [
            90.0,
            -275.0,
            -120.0,
            1.0,
            9.0,
            -1.0,
            500.0,
            0.001,
            -30,
            -30,
            5.0,
            -0.985,
            -30,
            1.327,
            0.001,
            -30,
            -30,
            1000.0,
        ]
        hi = [
            125.0,
            -235.0,
            120.0,
            6.0,
            16.0,
            1.0,
            1600.0,
            emax,
            30,
            30,
            500.0,
            0.985,
            30,
            1.330,
            0.45,
            30,
            30,
            10000.0,
        ]
        x = np.clip(start, lo, hi)
        active = np.ones(len(x), bool)
        if period is not None:
            x[6] = period
            active[6] = False
        if cos_i is not None:
            if not lo[11] <= cos_i <= hi[11]:
                raise ValueError("Requested inclination is outside the search range")
            x[11] = cos_i
            active[11] = False

        def residual(subset):
            x[active] = subset
            return self.residual(x)

        result = least_squares(
            residual,
            x[active],
            bounds=(np.array(lo)[active], np.array(hi)[active]),
            x_scale="jac",
            max_nfev=max_nfev,
            method=method,
            ftol=1e-9,
            xtol=1e-10,
        )
        x[active] = result.x
        return x, result

    def summary(self, x, result):
        a, b, va, vb, _ = self.predict(x)
        ra, rb, rr = np.split(self.residual(x), [self.na, self.na + self.nb])
        ga, gb = self.offsets(self.ya - a - va, self.yb - b - vb)
        phase = ((EPOCH - REF_A) / x[6] + x[8] / TAU) % 1
        rr = rr[: 2 * len(self.rel[0])]
        _, vel, axis, ecc, _, _ = state(x, self.total, self.plx)
        return dict(
            converged=bool(result.success),
            nfev=result.nfev,
            chi2=float(result.fun @ result.fun),
            chi2_relative=rr @ rr,
            rms_A_mps=np.sqrt(np.mean(ra ** 2)) * 10,
            rms_B_mps=np.sqrt(np.mean(rb ** 2)) * 600,
            offset_A_mps=ga,
            offset_B_mps=gb,
            drift_A_mps_yr=np.polyfit((self.ta - REF_A) / YEAR, a, 1)[0],
            P_outer_yr=np.sqrt(axis ** 3 / self.total),
            pericentre_au=axis * (1 - ecc),
            a_au=axis,
            e_outer=ecc,
            vz_auyr=vel[2],
            A_phase_2017p5=phase,
            A_axis_mas=self.plx * reflex_axis(x[6:]),
            A_apocentre_au=(self.ma * (x[6] / YEAR) ** 2) ** (1 / 3) * (1 + x[7]),
            **dict(zip(PARAMS, x)),
        )


def initial(z, vz, period, node):
    return np.r_[
        107.0,
        -254.0,
        z,
        3.1,
        12.8,
        vz,
        period,
        0.70,
        TAU * 75 / period,
        np.radians(97),
        95.0,
        0.35,
        node,
        1.3283,
        0.08,
        TAU * ((REF_B - 2452434.88) / 1.3283 % 1),
        np.radians(178.5),
        6100.0,
    ]


def trials(model, starts, period=None, emax=0.95):
    rows = []
    for start in starts:
        x, res = model.fit(start, period, emax)
        rows.append(model.summary(x, res))
    # Revisit a stalled best score using a rectangular trust region.
    best = min(rows, key=lambda r: r["chi2"])
    if not best["converged"]:
        x, res = model.fit(unpack(best), period, emax, method="dogbox")
        rows.append(model.summary(x, res))
    rows.sort(key=lambda r: (not r["converged"], r["chi2"]))
    if not rows[0]["converged"]:
        raise RuntimeError("No converged fit")
    return rows


def unpack(row):
    return np.array([row[k] for k in PARAMS], dtype=float)


def forecast_branch(directory):
    with (directory / "fixed.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if (
                row["converged"] == "True"
                and float(row["e_A"]) < 0.8
                and float(row["pericentre_au"]) > float(row["A_apocentre_au"])
            ):
                return row
    raise ValueError("No converged, radially separated moderate-e branch")


def sensitivity(data, fixed, free, directory):
    # Follow several distinct branches. These are local minima, not posterior draws.
    all_starts = []
    for rows, predicates in [
        (fixed, [lambda r: r["z_au"] < 0, lambda r: r["z_au"] >= 0]),
        (
            free,
            [
                lambda r: True,
                lambda r: r["e_A"] < 0.8,
                lambda r: r["pericentre_au"] > r["A_apocentre_au"],
                lambda r: r["P_A_d"] > 1599.0,
            ],
        ),
    ]:
        for pred in predicates:
            row = next((r for r in rows if r["converged"] and pred(r)), None)
            if row is not None and row not in all_starts:
                all_starts.append(row)
    all_starts = [unpack(r) for r in all_starts]
    scenarios = [
        ("e80", {}, 0.8),
        ("floor1p5", dict(floor=1.5), 0.95),
        ("mass085", dict(ma=0.85), 0.95),
        ("link500", dict(gamma_width=500.0), 0.95),
    ]
    rows = []
    for name, settings, emax in scenarios:
        model = Joint(data, **settings)
        for label, period in [("fixed", 963.0), ("free", None)]:
            fits = trials(model, all_starts, period, emax)
            rows.extend(dict(test=name, mode=label, **r) for r in fits)
            print(name, label, round(fits[0]["P_A_d"], 2), round(fits[0]["chi2"], 3), flush=True)
            write_table(directory / "sensitivity.tsv", rows)


def record(folder, directory, model, fixed, free):
    counts = dict(
        CORALIE98_A_input=model.na + model.nb,
        A_exact_repeats=model.nb,
        A_used=model.na,
        B_used=model.nb,
        relative_used=len(model.rel[0]),
    )
    save_json(
        directory / "fit.json",
        dict(
            kind="local observational fits",
            input_sha256=provenance([folder / name for name in FILES]),
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            counts=counts,
            settings=model.settings,
            JD_A=[min(model.ta), max(model.ta)],
            JD_B=[min(model.tb), max(model.tb)],
            fixed=fixed[0],
            free=free[0],
        ),
    )
    rows = []
    for label, fit in (("fixed", fixed[0]), ("free", free[0])):
        x = unpack(fit)
        rs, rp = model.residual(x)[model.na + model.nb :].reshape(2, -1)
        for t, ds, dp in zip(model.rel[0], rs, rp):
            rows.append(
                dict(
                    fit=label,
                    jd=t,
                    year=2000 + (t - 2451545) / YEAR,
                    model_minus_sep_sigma=ds,
                    model_minus_PA_sigma=dp,
                )
            )
    write_table(directory / "relative_residuals.tsv", rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=DEFAULT)
    cli.add_argument("--out", type=Path, default=Path("results"))
    args = cli.parse_args()
    data = load(args.data)
    model = Joint(data)
    args.out.mkdir(parents=True, exist_ok=True)
    starts = [
        initial(z, v, 963, node)
        for z in (-30, 30, -55, 55)
        for v in (-0.55, 0.55)
        for node in (0.0, np.pi)
    ]
    fixed = trials(model, starts, 963.0)
    write_table(args.out / "fixed.tsv", fixed)
    print("Fixed period, best chi²", fixed[0]["chi2"], flush=True)
    seeds = [unpack(r) for r in fixed[::2] if r["converged"]]
    free = trials(
        model, seeds + [initial(z, 0.4, p, 0.0) for z in (-30, 30) for p in (730, 1100, 1350)]
    )
    write_table(args.out / "free.tsv", free)
    print("Free period, best chi²", free[0]["chi2"], flush=True)
    record(args.data, args.out, model, fixed, free)
    sensitivity(data, fixed, free, args.out)
