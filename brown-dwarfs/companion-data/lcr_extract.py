"""Separate Luhman 16 A (brighter in K) and B in the pre-upgrade CRIRES slit.

The fit uses the known order of the components on the sky, tested on raw
frames against the brighter K-band source and the resolved orbit. The
observed separation is measured before constraining the extraction.
"""
import json
from functools import lru_cache
from itertools import groupby
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

from early import dark_rows, open_raw, shape, solve
from gcr_extract import robust
from inventory import save, sha
from luhman import load
from orbits import JD, YR, xy
from spectra import PARANAL


@lru_cache(maxsize=1)
def binary():
    return load()[0]


def separation(mjd):
    p = binary()
    s = p[9:13].reshape(2, 2) @ np.stack(
        xy(np.atleast_1d(mjd) + 2400000.5 - JD, p[0] * YR, p[1], -p[2] / p[0])
    )
    return np.linalg.norm(s[:, 0]), np.degrees(np.arctan2(*s[:, 0])) % 360.0


def shift(a, z):
    x = np.arange(len(a))
    return np.interp(x + z, x, a)


def locate(im, sep):
    a = np.nanmedian(im[:, 65:-65], axis=1)
    smooth = gaussian_filter1d(np.nan_to_num(a - np.nanmedian(a)), 1.8)
    cc = smooth + 0.80 * shift(smooth, -sep)
    return np.argmax(cc[63:-55]) + 63


def trace(a, sep):
    y = np.arange(len(a)) - 49.0
    x = np.arange(a.shape[1])
    m = (y > -(sep + 18)) & (y < 18)
    z = y[m]
    data = np.nanmedian(a[:, 48:-48], axis=1)[m]
    scale = np.nanmax(gaussian_filter1d(data, 1.2)).clip(0.1)
    data /= scale

    def res(p):
        t, d, w, amp, b, base, parity, slope = p
        return (
            amp * shape((z - t) / w)
            + b * shape((z - t + d) / w)
            + base
            + parity * (-1.0) ** z
            + slope * z / 30.0
            - data
        )

    lo = [-6.0, sep - 3.0, 1.3, 0.2, 0.08, -0.3, -0.2, -0.35]
    hi = [6.0, sep + 3.0, 15.0, 2.7, 2.7, 0.3, 0.2, 0.35]
    fit = least_squares(
        res,
        [0.0, sep, 6.0, 1.0, 0.75, 0.0, 0.0, 0.0],
        bounds=(lo, hi),
        loss="soft_l1",
        f_scale=0.05,
    )
    t, d, w, amp, b = fit.x[:5]
    # Track a tilted slit by fitting the two profiles in eight chunks.
    # Fit each chunk's amplitude analytically and interpolate the trace.
    trial = np.linspace(t - 3.0, t + 3.0, 61)
    profiles = amp * shape((z[None, :] - trial[:, None]) / w) + b * shape(
        (z[None, :] - trial[:, None] + d) / w
    )
    profiles -= profiles.mean(1, keepdims=True)
    profiles /= np.linalg.norm(profiles, axis=1, keepdims=True)
    obs = np.stack([np.nanmedian(k, axis=1)[m] for k in np.split(a[:, 32:-32], 8, axis=1)])
    corr = obs @ profiles.T
    sol = trial[np.argmax(corr, axis=1)]
    knots = 91.5 + 120 * np.arange(8)
    coef = np.polyfit(knots, sol, 1)
    path = np.polyval(coef, x)
    return path, d, w, b / amp, robust(fit.fun), np.std(sol - np.polyval(coef, knots))


def extract(im, sep):
    k = locate(im, sep)
    a = dark_rows(im, k)
    c, d, w, ratio, loss, scatter = trace(a, sep)
    dist = np.clip(d, sep - 0.9, sep + 0.9)
    v = np.clip(w, 1.6, 14.0)
    z = solve(a, c, dist, v, 3.0)
    alt = solve(a, c, sep, v, 60.0)
    ok = z[:2, 36:-36] / np.maximum(0.001, z[2:4, 36:-36])
    details = dict(
        center=k + np.mean(c),
        slope=c[-1] - c[0],
        sep_px=d,
        used_px=dist,
        width=w,
        flux_ratio=ratio,
        loss=loss,
        trace_scatter=scatter,
        cc=np.median(z[-1]),
        snr_a=np.nanmedian(ok[0]),
        snr_b=np.nanmedian(ok[1]),
    )
    return details, np.vstack((z, alt)), np.nanmedian(a[:, 56:-56], axis=1)


def onepair(p, q):
    a, x, w = open_raw(p)
    b, y, v = open_raw(q)
    assert np.max(abs(w - v)) < 0.05 and a["ESO SEQ NODPOS"] != b["ESO SEQ NODPOS"]
    rows = []
    spec = []
    pf = []
    for file, d, h, grid in [(p, x - y, a, w), (q, y - x, b, v)]:
        key = file.stem
        night = int(key.split("_")[1])
        dt = h["MJD-OBS"] + h["EXPTIME"] * 0.5 / 86400
        rho, pa = separation(dt)
        angle = h["ESO INS1 DROT POSANG"]
        offset = (angle - pa + 180.0) % 360.0 - 180.0
        sep = abs(np.cos(np.radians(offset))) * rho / 86.0
        digest = sha(file)
        prog = h.get("ESO OBS PROG ID")
        for m, im in enumerate(d):
            # Increasing detector y goes from B towards A in the frames
            # with the slit nearly at the PA of B relative to A.
            if abs(offset) > 90:
                im = im[::-1]
            stats, data, profile = extract(im, sep)
            rows.append(
                dict(
                    frame=key,
                    dp_id=json.loads(Path("queries/" + key + ".json").read_text())["dp_id"],
                    night=night,
                    prog=prog,
                    pair_id=p.stem,
                    mjd=dt,
                    nod=h["ESO SEQ NODPOS"],
                    chip=m + 1,
                    date=h["DATE-OBS"],
                    exptime=h["EXPTIME"],
                    ra=h["RA"],
                    dec=h["DEC"],
                    airmass=0.5 * (h["ESO TEL AIRM START"] + h["ESO TEL AIRM END"]),
                    slit_pa=angle,
                    slit_width=h["ESO INS SLIT1 WID"],
                    sky_pa=pa,
                    sky_sep=rho,
                    expected_px=sep,
                    setting=h["ESO INS WLEN CWLEN"],
                    start_nm=grid[m, 0],
                    end_nm=grid[m, -1],
                    sha256=digest,
                    **stats
                )
            )
            spec.append(np.vstack([grid[m], data]))
            pf.append(profile)
    return rows, np.stack(spec), np.stack(pf)


def pairing_info(p):
    # Avoid decompressing each raw frame on every validation pass.
    dest = Path("scratch/lcr_cache") / (p.stem + ".json")
    if not dest.exists():
        a = open_raw(p)[0]
        meta = {k: a[k] for k in ["ESO SEQ NODPOS", "MJD-OBS"]}
        dest.write_text(json.dumps(meta, default=float))
    return json.loads(dest.read_text())


def pairs():
    paths = sorted(Path("scratch").glob("lcr_*.fits"))
    for group, files in groupby(paths, key=lambda p: p.stem.rsplit("_", 1)[0]):
        bunch = list(files)
        # Each consecutive pair must be in opposite nods, within one
        # observing block. Check the time gap before accepting a subtraction.
        i = 0
        while i + 1 < len(bunch):
            p, q = bunch[i : i + 2]
            a = pairing_info(p)
            b = pairing_info(q)
            if (
                a["ESO SEQ NODPOS"] != b["ESO SEQ NODPOS"]
                and (b["MJD-OBS"] - a["MJD-OBS"]) * 86400 < 420
            ):
                yield p, q
                i += 2
            else:
                print("unpaired", p.name, flush=True)
                i += 1
        if i < len(bunch):
            print("unpaired", bunch[-1].name, flush=True)


def main(partial=False):
    folder = Path("scratch/lcr_cache")
    folder.mkdir(exist_ok=True)
    rows = []
    spec = []
    pf = []
    provenance = []
    for p, q in pairs():
        provenance.extend([p.stem, q.stem])
        dest = folder / (p.stem + "_" + q.stem + ".npz")
        if not dest.exists():
            r, b, g = onepair(p, q)
            np.savez(dest, info=json.dumps(r, default=float), spec=b, profile=g)
        with np.load(dest) as a:
            r = json.loads(str(a["info"]))
            rows += r
            spec.append(a["spec"])
            pf.append(a["profile"])
        median = lambda k: np.round(np.median([u[k] for u in r]), 2)
        print(
            p.stem,
            *(
                median(k)
                for k in "slit_pa sky_pa expected_px sep_px flux_ratio width loss snr_a snr_b".split()
            ),
            flush=True
        )
    t = Time([r["mjd"] for r in rows], format="mjd", scale="utc", location=PARANAL)
    pos = SkyCoord(162.33 * u.deg, -53.318 * u.deg)
    bjd = (t.tdb + t.light_travel_time(pos)).jd
    velocity = pos.radial_velocity_correction(obstime=t).to_value("km/s")
    for i, r in enumerate(rows):
        r["bary_kms"] = velocity[i]
        r["bjd_tdb"] = bjd[i]
    root = Path("scratch" if partial else "input")
    save(root / "lcr.csv", rows)
    save(
        root / "lcr_files.csv",
        [
            dict(
                key=p.stem,
                sha256=sha(p),
                status="paired" if p.stem in provenance else "unpaired",
                **pairing_info(p)
            )
            for p in sorted(Path("scratch").glob("lcr_*.fits"))
        ],
    )
    cube = np.concatenate(spec)
    # All flux values and errors stored at single precision. Recreate
    # nominal wavelengths from endpoints in metadata at double precision.
    np.savez_compressed(
        root / "lcr_spectra.npz",
        spec=cube[:, 1:].astype("f4"),
        profiles=np.concatenate(pf).astype("f4"),
    )


if __name__ == "__main__":
    import sys

    main("--partial" in sys.argv)
