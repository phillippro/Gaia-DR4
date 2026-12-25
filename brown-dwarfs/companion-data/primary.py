"""Separate the 100-day bright binary from the long-period motion of J1726."""


import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize_scalar
from scipy.stats import chi2

from inventory import FOCUS, save
from orbits import (
    EPOCH,
    KM,
    TAU,
    calc_mass,
    design,
    nss,
    ordinary_rv,
    projected,
    scans,
    solve,
    wave,
)
from pair import binary, info, relative

FAINT = FOCUS[2]
BRIGHT = info(FAINT)["companion_id"]
SRC = nss(BRIGHT)
PLX = float(SRC["parallax"])
P, E, PH = binary(BRIGHT)
TP = -P * PH


def elements():
    return np.array(
        [
            P,
            E,
            TP,
            *np.deg2rad(
                [float(SRC[k]) for k in ["inclination", "arg_periastron", "pos_ascending_node"]]
            ),
            float(SRC["semi_major_axis"]),
        ]
    )


def eastnorth(i, w, n, a):
    # conventional Campbell node measured E of N, projected in (east,north).
    c, s, co, so, ci = np.cos(w), np.sin(w), np.cos(n), np.sin(n), np.cos(i)
    return a * np.array(
        [so * c + co * s * ci, -so * s + co * c * ci, co * c - so * s * ci, -co * s - so * c * ci]
    )


def orbit(d, param):
    p, e, tp, i, w, om, a = param
    return wave(d, p, e, -tp / p) @ eastnorth(i, w, om, a)


def data():
    d = pd.read_csv("raw/transits_00.csv", dtype={"source_id": str, "transit_id": str})
    d = (
        d[(d.source_id == BRIGHT) & d.rv_validity_flag]
        .sort_values("obs_time_rv")
        .reset_index(drop=True)
    )
    assert len(d) == 21 and d.outlier_status.isin([0, 8]).all()
    d["group"] = np.r_[0, np.cumsum(np.diff(d.obs_time_rv) > 7)]
    d["time"] = d.obs_time_rv - EPOCH
    d["orbphase"] = ((d.time - TP) / P) % 1
    return d


def signed(d, param=None, jitter=0.0, grouped=False):
    p, e, tp, i, w, om, a = elements() if param is None else param
    v = ordinary_rv(d.time.values, p, e, tp, w)
    y = d.radial_velocity.values
    s = np.hypot(d.radial_velocity_error.values, jitter)
    if grouped:
        s = s * np.sqrt(d.groupby("group").time.transform("size").values)
    x = np.column_stack([np.ones(len(d)), v])
    null = (y - np.average(y, weights=s ** -2)) / s
    b, r, c = solve(x, y, s)
    return (
        dict(
            n=len(y),
            groups=d.group.nunique(),
            gamma=b[0],
            K_signed=b[1],
            K_se=np.sqrt(c[1, 1]),
            K_scaled_se=np.sqrt(c[1, 1] * np.dot(r, r) / (len(y) - 2)),
            chi_flat=null @ null,
            chi_phase=r @ r,
            chi_gain=null @ null - r @ r,
            dof=len(y) - 2,
            p_gof=chi2.sf(r @ r, len(y) - 2),
        ),
        x @ b,
    )


def fix(d):
    rows = []
    for label, s, j, g in [
        ("all", d, 0.0, False),
        ("no low CCF", d[d.outlier_status == 0], 0.0, False),
        ("same group weight", d, 0.0, True),
        ("extra 2 km/s", d, 2.0, False),
        ("extra 3 km/s", d, 3.0, False),
    ]:
        r, pred = signed(s, jitter=j, grouped=g)
        if label == "all":
            d["rv_at_gaia_phase"] = pred
        rows.append(dict(sample=label, **r))
    cv = []
    for group in d.group.unique():
        cut = d.group != group
        r, v = signed(d[cut])
        rows.append(dict(sample="drop " + str(group), **r))
        sub = d[~cut]
        pred = r["gamma"] + r["K_signed"] * ordinary_rv(sub.time.values, P, E, TP, elements()[4])
        mean = np.average(d[cut].radial_velocity, weights=d[cut].radial_velocity_error ** -2)
        loss = lambda model: np.sum(
            ((model - sub.radial_velocity.values) / sub.radial_velocity_error.values) ** 2
        )
        cv.append(
            dict(
                group=group,
                n=len(sub),
                mean_day=sub.obs_time_rv.mean(),
                gamma_train=mean,
                train_K=r["K_signed"],
                constant_loss=loss(mean),
                phase_loss=loss(pred),
                gain=loss(mean) - loss(pred),
            )
        )
    save("results/bright_phase.csv", rows)
    save("results/bright_holdout.csv", cv)
    d[
        [
            "source_id",
            "transit_id",
            "obs_time_rv",
            "outlier_status",
            "group",
            "orbphase",
            "radial_velocity",
            "radial_velocity_error",
            "rv_at_gaia_phase",
        ]
    ].to_csv("results/bright_rv.csv", index=False)
    print("Phase", rows[0], rows[-1], flush=True)


def blind(d):
    # RV-only circular periodogram. Compare the free maximum with fixed 100.56 d
    # and count independent separated aliases. No use of the RVS orbital table.
    rows = []
    for kind, test in [
        ("all", d),
        ("no last date", d[d.group < d.group.max()]),
        ("no low CCF", d[d.outlier_status == 0]),
    ]:
        t = test.time.values
        y = test.radial_velocity.values
        s = test.radial_velocity_error.values
        null = (y - np.average(y, weights=s ** -2)) / s
        f = np.linspace(1.0 / 600.0, 1.0 / 2.0, int(10 * 0.5 * np.ptp(t)) + 2)

        def basis(freq):
            x = TAU * np.atleast_1d(freq)[:, None] * t[None, :]
            return np.linalg.qr(
                np.stack([np.ones_like(x), np.sin(x), np.cos(x)], axis=2) / s[None, :, None]
            )[0][:, :, 1:]

        mat = basis(f)
        score = lambda a: ((a.transpose(0, 2, 1) @ null) ** 2).sum(axis=1)
        gain = score(mat)
        used = []
        base = score(basis(1.0 / P))[0]
        for i in np.argsort(gain)[::-1]:
            if used and min(abs(np.array(used) - f[i])) < 1.0 / np.ptp(t):
                continue
            w = f[1] - f[0]
            opt = minimize_scalar(
                lambda fr: -score(basis(fr))[0],
                bounds=(max(f[0], f[i] - w), min(f[-1], f[i] + w)),
                method="bounded",
                options={"xatol": 1.0e-12},
            )
            used.append(opt.x)
            rows.append(
                dict(
                    sample=kind,
                    rank=len(used),
                    days=1 / opt.x,
                    gain=-opt.fun,
                    gain_100=base,
                    frequency_grid=len(f),
                )
            )
            if len(used) == 12:
                break
    save("results/bright_aliases.csv", rows)
    print("Blind", rows[0], flush=True)


def refine(d, rv=None, jitter=0.0, fixed=False):
    # The photocentre can have a different amplitude from the spectroscopic
    # primary. Keep the orbit geometry linked and profile a signed K and gamma.
    start = elements()
    x = design(d, 2)
    v = d.y.values
    s = d.sigma.values

    def residual(theta):
        r = solve(x, v - orbit(d, theta), s)[1]
        if rv is None:
            return r
        b = signed(rv, theta, jitter)[1]
        return np.r_[
            r, (rv.radial_velocity.values - b) / np.hypot(rv.radial_velocity_error.values, jitter)
        ]

    if fixed:
        theta = start
        se = np.zeros_like(start)
    else:
        lower = [96.0, 0.01, -18.0, 0.1, -np.inf, -np.inf, 0.02]
        upper = [105.0, 0.89, 22.0, 3.12, np.inf, np.inf, 4.0]
        fit = least_squares(
            residual,
            start,
            bounds=(lower, upper),
            x_scale="jac",
            ftol=1.0e-11,
            xtol=1.0e-11,
            gtol=1.0e-11,
        )
        if not fit.success:
            raise RuntimeError(fit.message)
        theta = fit.x
        se = np.sqrt(np.linalg.inv(fit.jac.T @ fit.jac).diagonal())
    p, e, tp, i, w, om, a = theta
    vec = orbit(d, theta)
    b, r, cov = solve(x, v - vec, s)
    vals = dict(
        period_d=p,
        fit_se_d=se[0],
        e=e,
        tperi=tp,
        i_deg=np.degrees(i),
        omega_deg=np.degrees(w) % 360,
        node_deg=np.degrees(om) % 360,
        axis_mas=a,
        parallax=b[4],
        amp_photo_kms=TAU * KM / (PLX * p) * a * np.sin(i) / np.sqrt(1 - e * e),
        ast_chi2=r @ r,
        max_change=np.max(abs(orbit(d, start) - vec)),
    )
    return theta, vals


def long_search(d, x, y):
    s = d.sigma.values
    chi = lambda p: solve(np.column_stack([x, wave(d, p)]), y, s)
    b, r, c = solve(x, y, s)
    q = r @ r
    grid = np.linspace(600.0, 1900.0, 131)

    def obj(p):
        v = chi(p)[1]
        return v @ v

    k = np.argmin([obj(p) for p in grid])
    fit = minimize_scalar(
        obj, bounds=(grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]), method="bounded"
    )
    p = fit.x
    beta, rr, c = chi(p)
    co = beta[-4:]
    axis = np.linalg.norm(co.reshape(2, 2), 2)
    motion = projected(co, np.array([0.0]), p, 0, 0, PLX)[1]
    return dict(
        period_d=p,
        axis_mas=axis,
        A=co[0],
        F=co[1],
        B=co[2],
        G=co[3],
        dark_mj_if_50=calc_mass(p, axis, 50, PLX),
        K_dark_kms=motion,
        chi_flat=q,
        chi_fit=rr @ rr,
        profiled_gain=q - rr @ rr,
        df=len(y) - len(beta),
    )


def coupled(d):
    f = scans(BRIGHT)
    a, x, r = relative(FAINT, False)
    y = a.y.values
    rows = []
    ls = []
    _, initial = refine(f)
    scaled = np.sqrt(initial["ast_chi2"] / (len(f) - design(f).shape[1] - 7))
    for label, rv, jitter, fixed in [
        ("catalogue", None, 0.0, True),
        ("sky only", None, 0.0, False),
        ("sky and RV", d, 0.0, False),
        ("omit last RV", d.iloc[:-1], 0.0, False),
        ("sky and RV plus 2", d, 2.0, False),
        ("calibrated sky", d, 0.0, False),
        ("calibrated sky plus 2", d, 2.0, False),
    ]:
        fac = scaled if label.startswith("calibrated") else 1.0
        th, fit = refine(f.assign(sigma=f.sigma * fac), rv, jitter, fixed)
        pred = signed(d if rv is None else rv, th, jitter)[0]
        rows.append(dict(model=label, sky_scale=fac, **fit, **pred))
        ls.append(dict(primary=label, **long_search(a, x, y + orbit(r, th))))
    for label, mat in [
        ("no correction", x),
        ("free amplitudes", np.column_stack([x, wave(r, P, E, PH)])),
    ]:
        ls.append(dict(primary=label, **long_search(a, mat, y)))
    save("results/bright_joint.csv", rows)
    save("results/faint_robust.csv", ls)
    for m in ls:
        print(
            m["primary"],
            *(round(m[k], 3) for k in ["period_d", "axis_mas", "dark_mj_if_50", "K_dark_kms"])
        )


def run():
    d = data()
    fix(d)
    blind(d)
    coupled(d)


if __name__ == "__main__":
    run()
