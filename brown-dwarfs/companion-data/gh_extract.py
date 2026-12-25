"""HIRES observations labelled G 196-3 in 1998 and 1999. Keep A and B separate."""
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time

from hires_reduce import OBS, YC, X, arcpeaks, extract_order, seed, solution, traces, waves
from inventory import read, save

RED = {
    50957: ("11600", ["11763", "11859"], ["19817", "20055", "20909"]),
    50958: ("19573", ["19652"], ["22381"]),
    51338: ("10648", ["10799"], ["20654", "21137"]),
}
Y99 = np.array([47, 105, 166, 228, 294, 362, 434, 507, 586, 667, 752, 841, 936])


def frame(n, k):
    p = Path(f"raw/gh_{n}_{k}.fits")
    image, h = fits.getdata(p, header=True)
    assert image.shape == (1024, 1151) and h["BINNING"] == "2,2" and h["DECKNAME"] == "D1"
    z = image.astype(float)
    z -= np.median(z[:, 1060:1140], axis=1, keepdims=True)
    return z[:, X], h


def lamps(n):
    key, keys, _ = RED[n]
    flat = np.mean([frame(n, k)[0] for k in keys], axis=0)
    tr, flat = traces(flat, YC + 1 if n != 51338 else Y99)
    arc = arcpeaks(tr, frame(n, key)[0])
    return tr, flat, arc


def check():
    for n in RED:
        tr, flat, arc = lamps(n)
        print(n, len(arc), seed(arc, len(tr))[:3], flush=True)


def main():
    meta = []
    lamps_all = []
    orders = []
    output = {}
    cal = []
    for n in RED:
        tr, flat, arc = lamps(n)
        _, base, w0, slope = seed(arc, len(tr))[0]
        assert (base == 55 if n != 51338 else base == 51) and slope > 0
        print(n, base, w0, slope, flush=True)
        zero, m = (356520.0, 4.96) if base == 55 else (358461.0, 4.73)
        co = solution(arc, base=base, zero=zero, slope=m, min_lines=55)
        wv = waves(co, X[None, :], np.arange(len(tr))[:, None], base)
        lamps_all.extend(dict(night=n, **r) for r in arc)
        rr = [r for r in arc if r["selected"]]
        cal.append(
            dict(
                night=n,
                order0=base,
                n=len(arc),
                kept=len(rr),
                seed_center=w0,
                seed_slope=slope,
                rms=np.std([r["velocity_residual"] for r in rr]),
                delete_rms=np.std([r["out_of_order"] for r in rr]),
            )
        )
        for tag in RED[n][2]:
            a = next(r for r in read(f"raw/ghnight_{n}.csv") if r["koaid"][12:17] == tag)
            im, h = frame(n, tag)
            key = f"gh_{n}_{tag}"
            host = a["object"].split()[-1]
            pos = SkyCoord(float(a["ra"]) * u.deg, float(a["dec"]) * u.deg)
            t = Time(
                float(a["mjd"]) + float(a["elaptime"]) / 172800.0,
                format="mjd",
                scale="utc",
                location=OBS,
            )
            bc = pos.radial_velocity_correction(obstime=t).to_value("km/s")
            meta.append(
                dict(
                    key=key,
                    host=host,
                    night=n,
                    koaid=a["koaid"],
                    object=a["object"],
                    integration=a["elaptime"],
                    bjd_tdb=(t.tdb + t.light_travel_time(pos)).jd,
                    bc_kms=bc,
                    airmass=h["AIRMASS"],
                    ra=a["ra"],
                    dec=a["dec"],
                    base_order=base,
                )
            )
            d = []
            for j, y in enumerate(tr):
                z, q = extract_order(y, flat, im)
                d.append(np.vstack([wv[j], q]))
                orders.append(
                    dict(key=key, night=n, j=j, order=base - j, lo=wv[j].min(), hi=wv[j].max(), **z)
                )
            output[key] = np.stack(d)
            print(key, host, np.round([x["snr"] for x in orders[-len(tr) :]], 1), flush=True)
    for key, rows in [("arc", lamps_all), ("orders", orders), ("stars", meta), ("dispersion", cal)]:
        save("results/gh_" + key + ".csv", rows)
    np.savez_compressed("scratch/gh_spectra.npz", **output)


if __name__ == "__main__":
    main()
