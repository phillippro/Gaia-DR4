"""Prospective single-instrument RV design for TIC 119830871. All times are exposure midpoints."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord, AltAz, get_sun, get_body
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None
T = SkyCoord(333.679991 * u.deg, 40.083388 * u.deg)
SITE = EarthLocation.from_geodetic(93.8961 * u.deg, 38.6068 * u.deg, 4200 * u.m)
D = Path(__file__).resolve().parent
F = ["P", "tc", "h", "k", "K"]
TAU = 2 * np.pi


def calc(x, t):
    P, tc, h, k, K = np.moveaxis(x, -1, 0)[..., None]
    e = np.hypot(h, k)
    w = np.arctan2(k, h)
    r = np.sqrt(1 - e * e)
    E0 = np.arctan2(r * np.cos(w), e + np.sin(w))
    M = TAU * ((t - tc) / P % 1) + E0 - e * np.sin(E0)
    E = M
    for _ in range(4):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return K * (
        (np.cos(w) * (np.cos(E) - e) - np.sin(w) * r * np.sin(E)) / (1 - e * np.cos(E))
        + h
    )


def grad(x, t, L):
    diff = L.T * 0.0005
    return np.moveaxis(
        (calc(x[..., None, :] + diff, t) - calc(x[..., None, :] - diff, t)) / 0.001,
        -2,
        -1,
    )


def bary(cst):
    t = Time(
        (pd.DatetimeIndex(cst) - pd.Timedelta(hours=8)).to_numpy(),
        scale="utc",
        location=SITE,
    )
    return (t.tdb + t.light_travel_time(T)).jd - 2457000


def slots():
    cst = pd.date_range("2027-05-01 12:00", "2027-08-11 11:45", freq="15min")
    cst = cst[(cst.hour >= 21) | (cst.hour < 6)]
    t = Time((cst - pd.Timedelta(hours=8)).to_numpy(), scale="utc", location=SITE)
    frame = AltAz(obstime=t, location=SITE, pressure=0 * u.hPa)
    good = np.ones(len(t), bool)
    for margin in [-15, 0, 15]:
        temp = AltAz(obstime=t + margin * u.min, location=SITE, pressure=0 * u.hPa)
        good &= (T.transform_to(temp).alt.deg >= 35) & (
            get_sun(temp.obstime).transform_to(temp).alt.deg <= -15
        )
    moon = get_body("moon", t[good], location=SITE)
    sep = moon.separation(T.transform_to(moon.frame)).deg
    grid = pd.DataFrame(
        dict(
            mid_CST=cst[good],
            mid_UTC=cst[good] - pd.Timedelta(hours=8),
            BTJD=bary(cst[good]),
            night=(cst[good] - pd.Timedelta(hours=12)).dayofyear,
            alt=T.transform_to(frame).alt.deg[good],
            sun=get_sun(t).transform_to(frame).alt.deg[good],
            moon_sep=sep,
        )
    )
    return grid[grid.moon_sep >= 30].reset_index(drop=True)


def vec(E, L):
    return np.array([[n, 1, 0, 0, 0] for n in E]) @ L * 1440


def std_after(g, sig, U):
    gc = g - g.mean(-2, keepdims=True)
    mat = np.eye(5) + gc.swapaxes(-1, -2) @ gc / sig**2
    return np.sqrt(((U @ np.linalg.inv(mat)) * U).sum(-1))


def design(grid, J, U, n, sig, rng, robust=0):
    # Coordinate exchange across nights. Add the worst single omission in the robust run.
    nights = grid.night.values
    nd = np.unique(nights)

    def score(X):
        val = (std_after(X, sig, U) ** 2).mean(-1)
        if robust:
            worst = np.maximum.reduce(
                [
                    (std_after(np.delete(X, r, axis=1), sig, U) ** 2).mean(-1)
                    for r in range(n)
                ]
            )
            val += robust * worst
        return val

    best = np.inf
    for _ in range(5 if robust else 4):
        ids = np.array(
            [
                rng.choice(np.where(nights == m)[0])
                for m in rng.choice(nd, size=n, replace=False)
            ]
        )
        for it in range(11):
            start = ids.copy()
            for k in rng.permutation(n):
                design = np.tile(J[ids], (len(grid), 1, 1))
                design[:, k] = J
                costs = score(design)
                costs[np.isin(nights, nights[np.delete(ids, k)])] = np.inf
                ids[k] = np.argmin(costs)
            if np.array_equal(start, ids):
                break
        cost = score(J[ids][None])[0]
        if cost < best:
            best = cost
            answer = np.sort(ids)
    return answer


def main(path):
    rng = np.random.default_rng(20261230)
    d = pd.read_csv(path)
    grid = slots()
    x = d[F].mean().values
    L = np.linalg.cholesky(d[F].cov().to_numpy())
    t = grid.BTJD.values
    J = grad(x, t, L)
    U = vec([347, 350], L)
    grid["rv_pred_Gaia_kms"] = calc(x, t) + d.gamma.mean()
    grid["phase"] = ((t - x[1]) / x[0]) % 1
    grid["slope_kms_hr"] = (calc(x, t + 0.005) - calc(x, t - 0.005)) / 0.24
    print(
        len(grid),
        len(grid.night.unique()),
        "prior",
        np.linalg.norm(U, axis=1),
        flush=True,
    )
    grid.to_csv(D / "slots.csv", index=False, float_format="%.10g")
    records = []
    plans = []
    for sig in [0.5, 0.2, 1.0, 0.1, 2.0]:
        for n in [2, 3, 4, 5, 6, 8]:
            take = design(grid, J, U, n, sig, rng)
            name = "fit_%d_%d" % (n, round(1000 * sig))
            plans.append(grid.loc[take].assign(plan=name, design_kms=sig))
            pred = std_after(J[take], sig, U)
            checks = np.array(
                [std_after(np.delete(J[take], i, axis=0), sig, U) for i in range(n)]
            )
            records.append(
                dict(
                    plan=name,
                    n=n,
                    design_kms=sig,
                    aug_min=pred[0],
                    sep_min=pred[1],
                    worst_loss_aug_min=checks[:, 0].max(),
                )
            )
            print(name, np.round(pred, 2), round(checks[:, 0].max(), 2), flush=True)
    for n in [4, 6]:
        sig = 0.5
        take = design(grid, J, U, n, sig, rng, 0.55)
        name = "robust_%d" % n
        plans.append(grid.loc[take].assign(plan=name, design_kms=sig))
        pred = std_after(J[take], sig, U)
        checks = np.array(
            [std_after(np.delete(J[take], i, axis=0), sig, U) for i in range(n)]
        )
        records.append(
            dict(
                plan=name,
                n=n,
                design_kms=sig,
                aug_min=pred[0],
                sep_min=pred[1],
                worst_loss_aug_min=checks[:, 0].max(),
            )
        )
        print(
            name,
            np.round(pred, 2),
            round(checks[:, 0].max(), 2),
            grid.mid_CST.values[take],
            flush=True,
        )
    pd.concat(plans).to_csv(D / "plans.csv", index=False, float_format="%.12g")
    pd.DataFrame(records).to_csv(D / "linear.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    main(sys.argv[1])
