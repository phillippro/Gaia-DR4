"""New HST and JWST astrometry as a holdout and in a repeated two-host scan."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
from indi_model import Model, physical, relative
from inventory import save
from satellite import DATE_BIN, HOSTS, Scan, jacobian, refit, stability, time_blocks

# Conservative working floors per coordinate per date. The errors from the
# scatter of the reductions are not divided by the number of wavelengths.
FLOOR = dict(NICMOS=4.0, ACS=3.0, MIRI=15.0, NIRSPEC=12.0)


def aggregate():
    d = pd.read_csv("results/image_measures.csv")
    d = d[d.status == "use"].copy()
    d["night"] = np.floor(d.mjd).astype(int)
    name = SkyCoord(331.0795 * u.deg, -56.795 * u.deg)
    rows = []
    for j, f in d.groupby("night"):
        m = f.instrument.iloc[0]
        assert f.instrument.nunique() == 1
        # First give each band equal weight. Preserve a single epoch per night,
        # shared between all its channels and all alternative reductions.
        col = ["east_mas", "north_mas", "gauss_east", "gauss_north", "moment_east", "moment_north"]
        g = f.groupby("band")[col].median()
        v = g.median().to_numpy().reshape(3, 2)
        pos = v[0]
        sigma = max(
            FLOOR[m],
            np.max(abs(v - pos)),
            1.4826 * np.max(np.median(abs(g.iloc[:, :2].values - pos), axis=0)),
        )
        rho = np.linalg.norm(pos)
        start = f.expstart.min()
        end = f.expend.max()
        mid = (start + end) / 2
        t = Time(
            mid,
            format="mjd",
            scale="utc",
            location=EarthLocation.from_geocentric(0, 0, 0, unit=u.m),
        )
        # Geocentre instead of spacecraft contributes at most several seconds.
        year = 2000 + (t.tcb.jd + t.light_travel_time(name).to_value("day") - 2451545.0) / 365.25
        rows.append(
            dict(
                date=t.utc.isot[:10],
                mjd_mid=mid,
                year=year,
                instrument=m,
                days=end - start,
                files=f.parent.nunique(),
                bands=len(g),
                blocks=len(f),
                east=pos[0],
                north=pos[1],
                sep_mas=rho,
                pa_deg=np.degrees(np.arctan2(*pos)) % 360,
                gauss_east=v[1, 0],
                gauss_north=v[1, 1],
                moment_east=v[2, 0],
                moment_north=v[2, 1],
                sigma_mas=sigma,
            )
        )
    save("results/indi_epochs.csv", rows)
    return pd.DataFrame(rows)


def data(epoch, scale=1.0, only=None, method="nominal"):
    n = pd.read_csv("input/indi_relative.csv")
    n = n.assign(
        pa=n.pa_deg,
        rho=n.sep_mas * 0.001,
        srho=n.err_sep_mas * 0.001,
        spa=n.err_pa_deg,
        width_d=DATE_BIN,
    )
    n = n[["year", "instrument", "pa", "rho", "srho", "spa", "width_d"]]
    rows = []
    for r in epoch.to_dict("records"):
        if only is not None and r["instrument"] not in only:
            continue
        x, y = [r[("" if method == "nominal" else method + "_") + k] for k in ["east", "north"]]
        rho = np.hypot(x, y)
        err = r["sigma_mas"] * scale
        rows.append(
            dict(
                year=r["year"],
                instrument=r["instrument"],
                pa=np.degrees(np.arctan2(x, y)) % 360,
                rho=rho * 0.001,
                srho=err * 0.001,
                spa=np.rad2deg(err / rho),
                width_d=r["days"],
            )
        )
    g = pd.read_csv("input/indi_gaia.csv", dtype={"transit": str})
    return (
        g,
        pd.concat([n, pd.DataFrame(rows)], ignore_index=True)
        .sort_values("year")
        .reset_index(drop=True),
    )


def binary():
    epoch = aggregate()
    assert len(epoch) == 6
    cases = {
        "previous": dict(only=[]),
        "HST only added": dict(only=["ACS", "NICMOS"]),
        "JWST only added": dict(only=["NIRSPEC", "MIRI"]),
        "combined": {},
        "twice the floors": dict(scale=2.0),
        "half the floors": dict(scale=0.5),
        "Gaussian cores": dict(method="gauss"),
        "windowed moments": dict(method="moment"),
    }
    rows = []
    check = []
    fits = {}
    for tag, opts in cases.items():
        m = Model(*data(epoch, **opts))
        f = m.fit()
        summary = f.summary()
        if tag == "previous":
            old = json.load(open("input/binary_fits.json"))["indi"]
            for k in ["period", "q", "parallax", "chi2"]:
                assert abs(summary[k] - old[k]) < 0.002, (k, summary[k], old[k])
        j = jacobian(m, f.p)
        cov = np.linalg.inv(j.T @ j)
        rows.append(
            dict(
                reduction=tag,
                **summary,
                images=len(m.n),
                period_se=np.sqrt(cov[0, 0]),
                q_se=np.sqrt(cov[3, 3]),
                pm_e_se=np.sqrt(cov[6, 6]),
                parallax_se=np.sqrt(cov[8, 8])
            )
        )
        y = epoch.year.to_numpy()
        sky = relative(f.p, y).T
        if tag == "previous":
            deriv = []
            for k in range(13):
                step = np.zeros(13)
                step[k] = 1.0e-5 if k in [0, 2] else 1.0e-6
                deriv.append((relative(f.p + step, y) - relative(f.p - step, y)).T / (2 * step[k]))
            jj = np.stack(deriv, axis=2)
            for r, xy, J in zip(epoch.to_dict("records"), sky, jj):
                covxy = J @ cov @ J.T
                res = np.asarray([r["east"], r["north"]]) - xy
                q = covxy + np.eye(2) * r["sigma_mas"] ** 2
                check.append(
                    dict(
                        **r,
                        pred_e=xy[0],
                        pred_n=xy[1],
                        pred_sep=np.linalg.norm(xy),
                        pred_pa=np.rad2deg(np.arctan2(*xy)) % 360,
                        resid_e=res[0],
                        resid_n=res[1],
                        resid_norm=np.linalg.norm(res),
                        pred_e_se=np.sqrt(covxy[0, 0]),
                        pred_n_se=np.sqrt(covxy[1, 1]),
                        norm_2d=np.sqrt(res @ np.linalg.inv(q) @ res)
                    )
                )
        if tag == "combined":
            for row, q in zip(check, sky):
                row.update(post_e=row["east"] - q[0], post_n=row["north"] - q[1])
        fits[tag] = (m, f)
    save("results/indi_holdout.csv", check)
    save("results/indi_binary.csv", rows)
    print("Observed separation, minus prediction, and two-dimensional discrepancy")
    print(
        pd.DataFrame(check)[
            ["date", "instrument", "sep_mas", "sigma_mas", "resid_e", "resid_n", "norm_2d"]
        ]
        .round(3)
        .to_string(index=False),
        flush=True,
    )
    return fits


def calibrate(fits, reps=4095):
    m, f = fits["combined"]
    s = Scan(m, f, oversample=5)
    s.candidates(20).to_csv("results/indi_modes.csv", index=False)
    rng = np.random.default_rng(664813)
    rows = []
    for h, host in enumerate(HOSTS):
        k = int(s.scores[h].argmax())
        p = s.period[k]
        rr = refit(m, f, host, p)
        rows.append(
            dict(
                host=host,
                period_grid=p,
                score=s.scores[h, k],
                prograde_test_day=stability(physical(f.p), host)["period_d"],
                **rr
            )
        )
    info = dict(
        samples=reps,
        grid_points=len(s.period),
        days=np.ptp(m.year) * 365.25,
        blocks=int(time_blocks(m).max() + 1),
    )
    print("Two-host scan", info, flush=True)
    for mode in ("wild", "gaussian"):
        stat, trials = s.calibrate(rng, reps, mode)
        info[mode] = stat
        trials.to_csv("results/indi_" + mode + ".csv", index=False)
        for r in rows:
            r[mode + "_both_fap"] = stat[r["host"]]["both_hosts_fap"]
        print(mode, stat, flush=True)
    save("results/indi_peaks.csv", rows)
    Path("results/indi_null.json").write_text(json.dumps(info, indent=2, default=float) + "\n")
    return s


def compare(fits, scan):
    # Use the same frequencies and host convention for every stress test.
    out = []
    for label, (m, f) in fits.items():
        grid = scan.period
        if label == "combined":
            s = scan
        else:
            s = Scan(m, f, periods=grid)
        for h, host in enumerate(HOSTS):
            j = int(s.scores[h].argmax())
            best = int(scan.scores[h].argmax())
            out.append(
                dict(
                    reduction=label,
                    host=host,
                    winner_day=s.period[j],
                    gain=s.scores[h, j],
                    gain_at_combined=s.scores[h, best],
                )
            )
    save("results/indi_variants.csv", out)


def run():
    fits = binary()
    s = calibrate(fits)
    compare(fits, s)


if __name__ == "__main__":
    run()
