"""Assess publicly reduced NIRSPEC spectra. Keep the published RVs separate.

The automatic Keck products are individual extracted spectra. Their
wavelength solutions are estimates. The velocity check requires telluric
registration in each detector order on each of two dates.
"""
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

from atmosphere import Sky, fit_tau, pixels
from inventory import FOCUS, read, save
from queries import catalog

iers.conf.auto_download = False
iers.conf.auto_max_age = None
SRC = {"1510": FOCUS[1], "g196": "824017070904063488"}


def times(name):
    rows = read("raw/kspec_" + name + ".csv")
    loc = EarthLocation.from_geodetic(-155.478 * u.deg, 19.826 * u.deg, 4145 * u.m)
    cat = catalog()[SRC[name]]
    pos = SkyCoord(float(cat["ra"]) * u.deg, float(cat["dec"]) * u.deg)
    times = Time(
        [float(r["mjd"]) + float(r["elaptime"]) / 172800 for r in rows],
        format="mjd",
        scale="utc",
        location=loc,
    )
    berv = pos.radial_velocity_correction(obstime=times).to_value("km/s")
    bjd = (times.tdb + times.light_travel_time(pos)).jd
    return {
        r["koaid"]: dict(
            source_id=SRC[name],
            koaid=r["koaid"],
            object=r["object"],
            seconds=float(r["elaptime"]),
            bjd_tdb=b,
            bary_kms=v,
            band="J" if name == "g196" else "K",
        )
        for r, b, v in zip(rows, bjd, berv)
    }


def prepare(p):
    d = np.loadtxt(p, skiprows=2).T
    assert len(d) == 12 and d.shape[1] == 1024
    w = d[1] * 0.1
    y = d[2]
    err = np.abs(y / np.where(d[5] == 0, 0.0001, d[5]))
    mask = (d[5] < 0.1) | (d[6] < 0.1)
    pre = pixels(y, err, mask, smooth=30.0, edge=25)
    if pre is None or np.any(np.diff(w) <= 0.0):
        return
    a, e, o, s = pre
    return w, a, e, o, s


def register(name, results):
    sky = Sky("j" if name == "g196" else "k")
    info = times(name)
    cache = Path("scratch/kcal")
    cache.mkdir(exist_ok=True, parents=True)
    for p in sorted(Path("raw").glob("kr_" + name + "_*.gz")):
        _, _, date, m, frame = p.stem.split("_")
        m = int(m)
        key = "NS." + date + "." + frame + ".fits"
        rec = dict(path=str(p), **info[key], date=date, order=m, status="masked or no signal")
        results.append(rec)
        out = cache / (p.stem + ".npz")
        if not out.exists():
            pre = prepare(p)
            if pre is None:
                continue
            w, a, e, o, s = pre
            z = fit_tau(w, a, e, o, sky, width=5.8, air=0.88, inflate=0.05, degree=1)
            if z is None:
                continue
            b, se, wa, T, dv, jit = z
            # Alternative starting from a wavelength grid in air. The preferred
            # vacuum input is used uniformly. Retain the RMS comparison only.
            za = fit_tau(w * 1.000273, a, e, o, sky, width=5.8, air=0.88, inflate=0.05, degree=1)
            np.savez(
                out,
                params=b,
                se=se,
                snr=s,
                rms=jit,
                air=za[-1] if za else np.nan,
                w=wa,
                T=T,
                flux=a,
                err=e,
                ok=o,
                deriv=dv,
            )
        with np.load(out) as data:
            b, se = data["params"], data["se"]
            width = b[5]
            # Not a formal RV precision, just how well constrained the atmospheric
            # wavelength zero point appears conditional on this forward model.
            strong = (
                se[0] < 1.5
                and abs(b[0]) < 22
                and abs(b[1]) < 17
                and width > 3.3
                and width < 9.7
                and data["snr"] > 3
            )
            rec.update(
                status="registered" if strong else "weak / unstable",
                snr=float(data["snr"]),
                offset=b[0],
                slope=b[1],
                zero_se=se[0],
                slope_se=se[1],
                optical=b[3],
                water=b[4],
                width=width,
                clean_pixels=int(np.count_nonzero(data["ok"] & (data["T"] > 0.83))),
                residual_rms=float(data["rms"]),
                air_rms=float(data["air"]),
            )
        if len(results) % 40 == 0:
            print(len(results), flush=True)


def main():
    rows = []
    for name in SRC:
        register(name, rows)
    save("results/nirspec_orders.csv", rows)
    report = []
    for name, sid in SRC.items():
        dates = sorted({r["date"] for r in rows if r["source_id"] == sid})
        for d in dates:
            night = [r for r in rows if r["source_id"] == sid and r["date"] == d]
            u = {r["koaid"]: r for r in night}
            q = [r for r in night if r["status"] == "registered"]
            med = lambda k: np.median([r[k] for r in q]) if q else ""
            report.append(
                dict(
                    source_id=sid,
                    date=d,
                    exposures=len(u),
                    int_s=sum(r["seconds"] for r in u.values()),
                    bjd_tdb=np.mean([r["bjd_tdb"] for r in u.values()]),
                    bary_kms=np.mean([r["bary_kms"] for r in u.values()]),
                    order_files=len(night),
                    registered=len(q),
                    usable_orders="|".join(map(str, sorted({r["order"] for r in q}))),
                    med_snr=med("snr"),
                    med_offset=med("offset"),
                    med_offset_se=med("zero_se"),
                    med_width=med("width"),
                    vac_beats_air=sum(r["residual_rms"] < r["air_rms"] for r in q),
                )
            )
    save("results/nirspec_nights.csv", report)


if __name__ == "__main__":
    main()
