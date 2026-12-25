"""Match the published Ba/Bb relative dates to ESO observing windows.

The article identifies the date and filters without naming every surviving
frame. Use the centre of the archive window, retain both extremes, and test the
old rounded epochs separately. No extra independent measurement is created.
"""
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

from indi import data
from indi_primary import ACAT, Triple, gain_at, geometry
from inventory import read, save
from satellite import DATE_BIN, HOSTS, YEAR, Scan, refit

iers.conf.auto_download = False
AIM = SkyCoord(331.0795 * u.deg, -56.795 * u.deg)
EARTH = EarthLocation.from_geocentric(0, 0, 0, unit=u.m)


def coordinates(mjd):
    t = Time(mjd, format="mjd", scale="utc", location=EARTH)
    return 2000.0 + (t.tcb.jd + t.light_travel_time(AIM).to_value("day") - 2451545.0) / YEAR


def log():
    rel = read("input/indi_relative.csv")
    times = read("input/indi_log.csv")
    eso = [
        r
        for r in read("raw/es_009_science.csv")
        if r["instrument"] == "NAOS+CONICA"
        and r["dp_tech"].startswith("IMAGE")
        and r["dp_type"] == "OBJECT"
    ]
    assert len(rel) == len(times) == 32 and len({r["dp_id"] for r in eso}) == len(eso)
    rows = []
    for image, entry in zip(rel, times):
        date = entry["date"]
        bands = entry["bands"].split("|")
        frames = sorted(
            [r for r in eso if r["dp_id"][5:15] == date and r["filter_path"] in bands],
            key=lambda q: q["mjd_obs"],
        )
        assert set(r["filter_path"] for r in frames) == set(bands)
        starts = np.array([float(r["mjd_obs"]) for r in frames])
        lengths = np.array([float(r["exposure"]) for r in frames]) / 86400.0
        x, y = starts.min(), (starts + lengths).max()
        t = 0.5 * (x + y)
        assert all(
            day == date for day in Time([x, y], format="mjd", scale="utc").isot.astype("U10")
        )
        assert y - x < 0.1 and t > 0
        avg = np.average(starts + 0.5 * lengths, weights=lengths)
        yy = float(image["year"])
        nominal = 51544.5 + (yy - 2000.0) * YEAR
        # The published dates are consistent with rounded decimal calendar year.
        year = Time(t, format="mjd", scale="utc").decimalyear
        rows.append(
            dict(
                date=date,
                bands=entry["bands"],
                n_reported=entry["n_reported"],
                n_archive=len(frames),
                n_short=len(frames) < int(entry["n_reported"]),
                mjd_first=x,
                mjd_last=y,
                mjd_mid=t,
                mjd_weighted=avg,
                printed_year=yy,
                year_cal=year,
                offset_cal_d=(year - yy) * YEAR,
                width_d=y - x,
                offset_utc_d=t - nominal,
                programs="|".join(sorted(set(r["prog_id"] for r in frames))),
                products="|".join(r["dp_id"] for r in frames),
                **{k: v for k, v in image.items() if k not in ["year", "instrument"]}
            )
        )
    for key in ("mid", "first", "last", "weighted"):
        for r, t in zip(rows, coordinates([r["mjd_" + key] for r in rows])):
            r[key + "_year"] = t
            if key == "mid":
                r["offset_d"] = YEAR * (t - r["printed_year"])
    assert max(abs(r["offset_d"]) for r in rows) < 0.6
    save("results/indi_naco_log.csv", rows)
    print(
        "NACO timing",
        len(eso),
        len(rows),
        sum(r["n_archive"] for r in rows),
        sum(r["n_short"] for r in rows),
        max(abs(r["offset_cal_d"]) for r in rows),
        sum(abs(r["offset_d"]) > 0.5 * DATE_BIN for r in rows),
        flush=True,
    )
    return rows


def standard():
    return pd.read_csv(
        "results/india_transits.csv",
        dtype={"transit": str, "transit_id": str, "source_id": str},
        float_precision="round_trip",
    )


def timings(rows, choice="mid"):
    g, n = data(pd.read_csv("results/indi_epochs.csv"))
    k = n.instrument == "NACO"
    np.testing.assert_allclose(n.loc[k, "year"].values, [float(r["printed_year"]) for r in rows])
    if choice != "printed":
        n.loc[k, "year"] = [float(r[choice + "_year"]) for r in rows]
        n.loc[k, "width_d"] = [float(r["width_d"]) for r in rows] if choice == "mid" else 0.0
    return g, n


def model(rows, choice="mid"):
    return Triple(standard(), *timings(rows, choice), float(ACAT["parallax"]) * geometry())


def evaluate(rows):
    m = model(rows)
    f = m.fit()
    peak = []
    boot = []
    probes = []
    for lo, hi, sampling in [(10, 180, 6), (1, 300, 5)]:
        span = np.ptp(m.year) * YEAR
        freq = np.linspace(
            1.0 / hi, 1.0 / lo, 1 + int(np.ceil(sampling * span * (1.0 / lo - 1.0 / hi)))
        )
        previous = [
            r for r in read("results/india_scan.csv") if int(r["lo"]) == lo and r["noise"] == "wild"
        ]
        assert len(previous) == 2 and len(freq) == int(previous[0]["nfreq"])
        s = Scan(m, f, periods=1.0 / freq)
        best = []
        for i, h in enumerate(HOSTS):
            k = s.scores[i].argmax()
            old = next(r for r in previous if r["host"] == h)
            past = float(old["period_d"])
            p = s.period[k]
            nonlinear = refit(m, f, h, p)
            best.append(
                dict(
                    lo=lo,
                    hi=hi,
                    host=h,
                    grid_day=p,
                    gain=s.scores[i, k],
                    previous_day=past,
                    previous_gain=old["score"],
                    at_previous=gain_at(m, f, past, h),
                    **nonlinear
                )
            )
            probes.extend([(h, p, "archive", lo), (h, past, "printed", lo)])
        rng = np.random.default_rng(127728 + lo)
        for noise in ["wild", "gaussian"]:
            q, sim = s.calibrate(rng, 4095, noise)
            for row in best:
                h = row["host"]
                peak.append(
                    dict(
                        **row,
                        noise=noise,
                        p=q[h]["both_hosts_fap"],
                        nfreq=len(freq),
                        n=len(sim),
                        above=(sim.gain >= row["gain"]).sum(),
                        threshold=q["threshold_99"]
                    )
                )
                print(
                    lo,
                    noise,
                    h,
                    round(row["grid_day"], 6),
                    round(row["gain"], 3),
                    round(peak[-1]["p"], 5),
                    flush=True,
                )
            for j, r in enumerate(sim.itertuples()):
                boot.append(
                    dict(
                        lo=lo,
                        noise=noise,
                        draw=j + 1,
                        Ba=r.Ba,
                        Bb=r.Bb,
                        gain=r.gain,
                        host=r.host,
                        day=r.period_d,
                    )
                )
        del s
        save("results/indi_timing_scan.csv", peak)
        save("results/indi_timing_null.csv", boot)
    checks = []
    for choice in ("printed", "mid", "first", "last", "weighted"):
        alt = model(rows, choice)
        fit = alt.fit()
        for h, p, k, lo in probes:
            checks.append(
                dict(
                    clock=choice,
                    period_from=k,
                    lo=lo,
                    host=h,
                    grid_day=p,
                    gain=gain_at(alt, fit, p, h),
                    **fit.summary()
                )
            )
    save("results/indi_timing_checks.csv", checks)


if __name__ == "__main__":
    evaluate(log())
