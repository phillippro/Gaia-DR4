"""Network input draws for TIC 119830871 (N) and TIC 52869343 (S).
Synthetic velocities in km/s. Times are BTJD on TDB. Same sky orbit for every cycle of a trial.
"""

from pathlib import Path
import sys, argparse
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import EarthLocation, SkyCoord, AltAz, get_sun, get_body
from astropy import units as u
from astropy.utils import iers

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "rv"))
from design import F, design, vec, grad, calc, std_after
from validate import fit

iers.conf.auto_download = False
iers.conf.auto_max_age = None
T = SkyCoord(102.073642 * u.deg, -33.017858 * u.deg)
LS = EarthLocation.from_geodetic(-(70 + 44 / 60) * u.deg, -29.25 * u.deg, 2400 * u.m)
N = 12000
SIG = 0.5
TAU = 2 * np.pi


def south_grid():
    # La Silla usable UTC midpoints. One unique UTC date per target visit.
    q = pd.date_range("2027-01-06", "2027-02-20 23:59", freq="15min")
    q = q[(q.hour >= 1) & (q.hour < 9)]
    t = Time(q.to_numpy(), scale="utc", location=LS)

    def point(offset):
        tm = t + offset * u.min
        fr = AltAz(obstime=tm, location=LS, pressure=0 * u.hPa)
        return T.transform_to(fr).alt.deg, get_sun(tm).transform_to(fr).alt.deg

    alt, sun = point(0)
    a1, s1 = point(-15)
    a2, s2 = point(15)
    good = (np.minimum.reduce([alt, a1, a2]) >= 35) & (
        np.maximum.reduce([sun, s1, s2]) <= -15
    )
    moon = get_body("moon", t[good], location=LS)
    bt = (t[good].tdb + t[good].light_travel_time(T)).jd - 2457000
    sel = pd.DataFrame(
        dict(
            mid_UTC=q[good],
            BTJD=bt,
            night=q[good].dayofyear,
            alt=alt[good],
            sun=sun[good],
            moon_sep=moon.separation(T.transform_to(moon.frame)).deg,
        )
    )
    return sel[sel.moon_sep >= 30].reset_index(drop=True)


def b1_velocity(d, t):
    """Use B1 minimum-separation phase and first-order light delays from pair/binary.cpp."""
    P, tc, h, k, K = d[F].to_numpy().T
    c = d.abs_cos.to_numpy()
    w = np.arctan2(k, h)
    e = np.hypot(h, k)
    r = np.sqrt(1 - e * e)
    si = np.sqrt(1 - c * c)
    ang = np.full(len(e), np.pi / 2)
    for _ in range(3):
        s = np.sin(ang)
        co = np.cos(ang)
        g = e * np.sin(ang - w) / (1 + e * np.cos(ang - w))
        ell = 1 - (si * s) ** 2
        ang -= (g * ell - si**2 * s * co) / (
            (e * np.cos(ang - w) + e**2) * ell / (1 + e * np.cos(ang - w)) ** 2
            - 2 * g * si**2 * s * co
            + si**2 * (s * s - co * co)
        )
    E0 = np.arctan2(r * np.sin(ang - w), e + np.cos(ang - w))
    z = d.a.to_numpy() * (1 - e**2) / (1 + e * np.cos(ang - w)) * np.sin(ang) * si
    delay = (
        z
        * ((d.M2 - d.M1) / (d.M2 + d.M1)).to_numpy()
        * 149597870.7
        / 299792.458
        / 86400
    )
    base = (
        TAU * (t[None, :] - (tc - delay)[:, None]) / P[:, None]
        + (E0 - e * np.sin(E0))[:, None]
    )
    M = base
    for _ in range(2):
        E = M
        for _ in range(4):
            E = E - (E - e[:, None] * np.sin(E) - M) / (1 - e[:, None] * np.cos(E))
        X = np.cos(E) - e[:, None]
        Y = r[:, None] * np.sin(E)
        A = X * np.cos(w[:, None]) - Y * np.sin(w[:, None])
        B = X * np.sin(w[:, None]) + Y * np.cos(w[:, None])
        M = base - B * (K * r / 299792.458)[:, None]
    return K[:, None] * (h[:, None] + A / (1 - e[:, None] * np.cos(E)))


def median(x, w):
    order = np.argsort(x)
    a = w[order]
    return np.interp(0.5, (a.cumsum() - a * 0.5) / a.sum(), x[order])


def run(tag, d, folder):
    north = tag == "N"
    assert len(d) == (30000 if north else 1600)
    mu = d[F].mean().to_numpy()
    L = np.linalg.cholesky(d[F].cov().to_numpy())
    if north:
        assert abs(d.wt.sum() - 1) < 1e-7
        wt = d.wt.to_numpy() * (d.b.to_numpy() < 1)
        p_cross = wt.sum()
        plan = (
            pd.read_csv(HERE.parent / "rv/plans.csv").query("plan=='robust_6'").copy()
        )
        plan["site"] = "Lenghu"
        cycles = np.arange(346, 394)
    else:
        assert (d.b < 1).all()
        wt = np.ones(len(d)) / len(d)
        p_cross = np.nan
        cycles = np.arange(47, 94)
        grid = south_grid()
        J = grad(mu, grid.BTJD.values, L)
        U = vec([47, 61, 69, 91], L)
        take = design(grid, J, U, 6, SIG, np.random.default_rng(610522), robust=0.55)
        plan = grid.iloc[take].copy()
        plan["site"] = "La Silla"
    plan["target"] = tag
    plan["mid_UTC"] = pd.to_datetime(plan.mid_UTC)
    plan["mid_Beijing"] = plan.mid_UTC + pd.Timedelta(hours=8)
    plan["sigma_kms"] = SIG
    t = plan.BTJD.to_numpy()
    assert len(t) == 6 and plan.night.nunique() == 6
    tvals = d[F].to_numpy()
    plain = calc(tvals, t)
    v0 = plain if north else b1_velocity(d, t)
    correction = (v0 - plain).mean(axis=0)
    residual = np.max(abs(v0 - plain - correction))
    assert residual < 0.02
    plan["mean_RV_minus_gamma_kms"] = v0.mean(0)
    plan["phase"] = ((t - mu[1]) / mu[0]) % 1
    wt /= wt.sum()
    rng = np.random.default_rng(20270107 if north else 20270108)
    ids = rng.choice(len(d), N, p=wt)
    truth = tvals[ids]
    y = v0[ids] + rng.normal(0, SIG, size=(N, 6)) + 18.5
    pred, step = fit(t, y - correction, SIG, mu, L, np.eye(6) - 1 / 6)
    prior = np.array([median(d[k].to_numpy(), wt) for k in ["P", "tc"]])
    sample = d.iloc[ids]
    if north:
        peak = (
            2e6
            * (sample.RE / sample.R1) ** 2
            / (1 - sample.u / 3)
            * (1 - sample.u + sample.u * np.sqrt(1 - sample.b**2))
        )
        dur = sample.duration_h * 60
    else:
        peak = sample.peak_phys
        dur = sample.D_h * 60
    arrays = dict(
        P=truth[:, 0],
        tc=truth[:, 1],
        Pfit=pred[:, 0],
        tcfit=pred[:, 1],
        P0=np.full(N, prior[0]),
        tc0=np.full(N, prior[1]),
        peak=peak.to_numpy(),
        duration=dur.to_numpy(),
        b=sample.b.to_numpy(),
        u=sample.u.to_numpy(),
    )
    assert all(v.shape == (N,) and np.isfinite(v).all() for v in arrays.values())
    assert np.all(arrays["duration"] > 0) and np.all(arrays["peak"] > 0)
    np.savez_compressed(folder / f"network_draws_{tag}.npz", **arrays)
    forecasts = std_after(grad(mu, t, L), SIG, vec(cycles, L))
    records = []
    for c, forecast in zip(cycles, forecasts):
        z = np.array([c, 1]) * 1440
        before = (prior - truth[:, :2]) @ z
        err = (pred[:, :2] - truth[:, :2]) @ z
        q = np.quantile(np.abs(err), [0.5, 0.68, 0.90, 0.95])
        records.append(
            dict(
                target=tag,
                cycle=c,
                n=N,
                p_cross=p_cross,
                source="TESS_given_cross" if north else "B1_given_cross",
                pre_rmse_min=np.sqrt(np.mean(before**2)),
                pre_abs68_min=np.quantile(abs(before), 0.68),
                linear_sd_min=forecast,
                bias_min=err.mean(),
                rmse_min=np.sqrt(np.mean(err**2)),
                median_abs_min=q[0],
                abs68_min=q[1],
                abs90_min=q[2],
                abs95_min=q[3],
                p_abs15=(abs(err) < 15).mean(),
                p_abs30=(abs(err) < 30).mean(),
                last_step_max=step.max(),
                max_model_residual_kms=residual,
            )
        )
    print(
        plan[["target", "mid_UTC", "phase", "alt", "sun", "moon_sep"]].to_string(
            index=False
        ),
        flush=True,
    )
    print(pd.DataFrame(records).iloc[[0, 1, -1]].to_string(index=False), flush=True)
    return plan[
        [
            "target",
            "site",
            "mid_UTC",
            "mid_Beijing",
            "BTJD",
            "alt",
            "sun",
            "moon_sep",
            "phase",
            "mean_RV_minus_gamma_kms",
            "sigma_kms",
        ]
    ], pd.DataFrame(records)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--north", type=Path, default=Path("draws.csv.gz"))
    p.add_argument(
        "--south",
        type=Path,
        default=HERE.parents[2] / "pair/results/posterior_B1.csv.gz",
    )
    p.add_argument("--out", type=Path, default=HERE)
    p.add_argument("--tmp", type=Path, default=Path.cwd())
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    a.tmp.mkdir(exist_ok=True, parents=True)
    r = [run(k, pd.read_csv(f), a.tmp) for k, f in [("N", a.north), ("S", a.south)]]
    for i, n in enumerate(["rv_schedule", "rv_check"]):
        pd.concat([item[i] for item in r], ignore_index=True).to_csv(
            a.out / (n + ".csv"), index=False, float_format="%.12g"
        )
