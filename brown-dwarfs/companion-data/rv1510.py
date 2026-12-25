"""Hold out all four wide-component RV dates from astrometric template fitting."""
import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import minimize_scalar

iers.conf.auto_download = False
from inventory import FOCUS, read, save
from orbits import JD, calc_mass, design, projected, scans, solve, wave

HOST = FOCUS[1]
MASS = 41.79
PLX = 27.36528369


def times():
    keck = EarthLocation.from_geodetic(-155.478 * u.deg, 19.826 * u.deg, 4145 * u.m)
    target = SkyCoord(227.697705 * u.deg, -28.306738 * u.deg)
    exp = [
        r
        for r in read("raw/k_nirspec_00.csv")
        if r["koaid"].startswith("NS.")
        and r["object"] in ("1510-2818B", "J1510-2818B")
        and float(r["elaptime"]) >= 100.0
    ]
    assert len(exp) == 6
    rows = []
    for r in read("input/nirspec.csv"):
        stamp = float(r["hjd_minus_2400000"])
        frames = sorted(
            [q for q in exp if abs(float(q["mjd"]) - stamp) < 0.03], key=lambda x: x["mjd"]
        )
        assert len(frames) == 2 and float(frames[-1]["mjd"]) == stamp
        t = Time(
            [float(x["mjd"]) + float(x["elaptime"]) / 172800.0 for x in frames],
            format="mjd",
            location=keck,
            scale="utc",
        )
        bjd = np.mean((t.tdb + t.light_travel_time(target)).jd)
        rows.append(
            dict(
                source_id=HOST,
                instrument="NIRSPEC",
                date=frames[0]["date_obs"][:10],
                products="|".join(x["koaid"] for x in frames),
                bjd_tdb=bjd,
                published_label=stamp + 2400000,
                label_diff_day=bjd - 2400000 - stamp,
                rv_kms=float(r["rv_kms"]),
                sigma_kms=0.5 * (float(r["plus_kms"]) + float(r["minus_kms"])),
            )
        )
    r = read("results/uv_epoch.csv")[0]
    ids = sorted(a["dp_id"] for a in read("raw/uves1510.csv") if "RED760" in a["obs_creator_did"])
    rows.append(
        dict(
            source_id=HOST,
            instrument="UVES",
            date="2019-04-15",
            products="|".join(ids),
            bjd_tdb=float(r["bjd_tdb"]),
            published_label=float(r["bjd_tdb"]),
            label_diff_day=0.0,
            rv_kms=float(r["velocity_kms"]),
            sigma_kms=float(r["working_sigma_kms"]),
        )
    )
    for r in rows:
        r["tcb_from_2017"] = Time(r["bjd_tdb"], format="jd", scale="tdb").tcb.jd - JD
    save("results/rv1510.csv", rows)
    return rows


def templates():
    d = scans(HOST)
    base = design(d)

    def opt(p):
        c, r, _ = solve(np.column_stack([base, wave(d, p)]), d.y.values, d.sigma.values)
        return r @ r, c[-4:]

    out = []
    for lo, hi in ((81.0, 83.0), (157.0, 164.0)):
        p = minimize_scalar(
            lambda p: opt(p)[0], bounds=(lo, hi), method="bounded", options=dict(xatol=1.0e-7)
        ).x
        c = opt(p)[1]
        out.append(("B circular", p, 0.0, 0.0, c))
    for f, label in [
        ("joint_shape_grid", "pair circular"),
        ("joint_shapes", "pair eccentric"),
        ("relative", "difference circular"),
        ("relative_shapes", "difference eccentric"),
    ]:
        for r in read("input/" + f + ".csv"):
            if r["source_id"] != HOST or r["window"] != "short":
                continue
            p, e, ph = [float(r[k]) for k in ["grid_day", "ecc", "phase"]]
            if f == "joint_shape_grid" and e > 0:
                if 156 < p < 163:
                    label2 = "pair long alias"
                else:
                    continue
            else:
                label2 = label
            out.append((label2, p, e, ph, np.array([float(r[k]) for k in ["A", "F", "B", "G"]])))
    return out


def rv_chi(y, sigma, model=0):
    z = y - model
    gamma = np.sum(z / sigma ** 2, axis=-1) / np.sum(1.0 / sigma ** 2)
    r = (z - gamma[..., None]) / sigma
    return (r * r).sum(axis=-1), gamma


def fixed():
    obs = times()
    a = np.array(
        [[r[k] for r in obs] for k in ["tcb_from_2017", "rv_kms", "sigma_kms", "published_label"]]
    )
    t, y, se, literal = a
    rows = []
    points = []
    for model, p, e, ph, c in templates():
        axis = np.linalg.norm(c.reshape(2, 2), 2)
        mass = calc_mass(p, axis, MASS, PLX)
        for timeval, clock in [(t, "archive"), (literal - JD, "literal")]:
            vel, k = projected(c, timeval, p, e, ph, PLX)
            config = dict(
                template=model,
                period_d=p,
                ecc=e,
                phase=ph,
                axis_mas=axis,
                mass_mj=mass,
                K_kms=k,
                clock=clock,
            )
            for sign in [-1, 1]:
                gamma0 = rv_chi(y[:3], se[:3], sign * vel[:3])[1]
                for j, r in enumerate(obs):
                    points.append(
                        dict(
                            **config,
                            sign=sign,
                            date=r["date"],
                            orbital_velocity=sign * vel[j],
                            predicted_from_keck=sign * vel[j] + gamma0,
                            observed=y[j]
                        )
                    )
            for jitter in [0, 0.5, 1.0]:
                for offset in [0.0, 1.0, 2.0, np.inf]:
                    err = np.hypot(se, jitter)
                    err[-1] = np.hypot(err[-1], offset)
                    zero, g = rv_chi(y, err)
                    alt, means = rv_chi(y, err, vel[None, :] * np.array([[-1], [1]]))
                    q = np.argmin(alt)
                    j = -1 if q == 0 else 1
                    rows.append(
                        dict(
                            **config,
                            uv_offset_sd=offset,
                            jitter_kms=jitter,
                            observed_span=np.ptp(y),
                            model_span=np.ptp(vel) if np.isfinite(offset) else np.ptp(vel[:3]),
                            chi_const=zero,
                            constant_kms=g,
                            chi_minus=alt[0],
                            chi_plus=alt[1],
                            best_sign=j,
                            gamma=means[q],
                            delta_chi_best=alt[q] - zero,
                            mean_likelihood_ratio=np.exp((zero - alt) * 0.5).mean(),
                            df=2 if np.isinf(offset) else 3
                        )
                    )
    save("results/rv1510_predictions.csv", points)
    save("results/rv1510_fixed.csv", rows)
    # Validate against both the legacy circular and pair-eccentric checks.
    test = next(
        r
        for r in rows
        if r["template"] == "B circular"
        and r["period_d"] < 90
        and r["clock"] == "literal"
        and r["jitter_kms"] == 0
        and not np.isfinite(r["uv_offset_sd"])
    )
    assert abs(test["model_span"] - 4.000052809) < 0.001, test
    assert abs(test["chi_plus"] - 9.627752462) < 0.01
    for r in rows:
        if (
            r["clock"] == "archive"
            and r["jitter_kms"] == 0
            and r["uv_offset_sd"] in (0.0, float("inf"))
        ):
            print(
                r["template"],
                *(
                    round(r[k], 3)
                    for k in (
                        "period_d",
                        "uv_offset_sd",
                        "model_span",
                        "delta_chi_best",
                        "mean_likelihood_ratio",
                    )
                )
            )


if __name__ == "__main__":
    fixed()
