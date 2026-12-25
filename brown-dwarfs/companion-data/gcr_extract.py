"""Quick-look extraction of GJ 1048 B before the CRIRES upgrade."""
import io
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d, median_filter

from inventory import read, save, sha

iers.conf.auto_download = False
iers.conf.auto_max_age = None


@lru_cache(maxsize=4)
def load(p):
    a = p.read_bytes()
    if not a.startswith(b"SIMPLE"):
        a = subprocess.run(["gzip", "-dc"], input=a, stdout=subprocess.PIPE, check=True).stdout
    with fits.open(io.BytesIO(a)) as file:
        h = file[0].header
        chips = np.stack([r.data for r in file[1:5]])
        crpix = [r.header["CRPIX2"] for r in file[1:5]]
        start = [r.header["ESO INS WLEN STRT"] for r in file[1:5]]
        step = [r.header["CD1_1"] for r in file[1:5]]
    return (
        h,
        chips,
        np.array(crpix) - 1,
        np.array(start)[:, None] + np.arange(1024) * np.array(step)[:, None],
    )


def robust(a, axis=None):
    return 1.4826 * np.nanmedian(abs(a - np.nanmedian(a, axis=axis, keepdims=True)), axis=axis)


def trace(diff, center):
    # The nod throw is 10 arcsec. Near each expected nod use the robust
    # wavelength-collapsed spatial profile to identify the source. Allow jitter.
    dy = np.arange(len(diff)) - center
    window = np.abs(dy) < 24
    flux = np.nanmedian(diff[:, 40:-40], axis=1)
    baseline = median_filter(flux, 61)
    x = gaussian_filter1d(flux - baseline, 2.3)
    peak = np.argmax(np.where(window, x, -np.inf))
    amp = x[peak]
    snr = amp / max(0.01, robust(x[(np.abs(dy) > 22) & (np.abs(dy) < 50)]))
    segs = []
    widths = []
    for piece in np.array_split(diff[:, 32:-32], 8, axis=1):
        p = np.nanmedian(piece, axis=1)
        test = abs(np.arange(len(diff)) - peak) < 15
        bg = np.nanmedian(p[(abs(np.arange(len(diff)) - peak) < 27) & ~test])
        wt = np.where(test, np.maximum(p - bg, 0.0), 0.0)
        mid = np.sum(wt * np.arange(len(diff))) / max(0.01, wt.sum())
        wd = np.sqrt(np.sum(wt * (np.arange(len(diff)) - mid) ** 2) / max(0.01, wt.sum()))
        segs.append(mid)
        widths.append(wd)
    centerline = np.array(segs)
    u = np.linspace(-1.0, 1.0, 8)
    use = abs(centerline - np.median(centerline)) < 3
    if np.sum(use) > 4:
        fit = np.polyfit(u[use], centerline[use], 1)
        slope = np.clip(fit[0], -5.0, 5.0)
        loc = np.clip(fit[1], peak - 3, peak + 3)
    else:
        slope = 0.0
        loc = peak
    y = loc + slope * (np.arange(diff.shape[1]) - 511.5) / 420.0
    sigma = np.clip(np.median(widths), 2.0, 7.0)
    return y, sigma, snr, amp


def collapse(img, center):
    d = img.astype(float)
    out = np.arange(len(d))[:, None]
    low = np.abs(out - center)
    d = d - np.nanmedian(d[(low[:, 0] < 57) & (low[:, 0] > 32)], axis=0)
    y, s, sn, amp = trace(d, center)
    dy = out - y[None, :]
    side = (abs(dy) > max(3.7 * s, 19)) & (abs(dy) < 43)
    d = d - np.nanmedian(np.where(side, d, np.nan), axis=0)
    # Local MAD sky noise. Wavelengths with prominent sky residuals
    # consequently have less weight, as do isolated detector defects.
    err = robust(np.where(side, d, np.nan), axis=0)
    err = np.maximum(err, np.median(err) * 0.6)
    profile = np.exp(-0.5 * (dy / s) ** 2)
    mask = (abs(dy) < s * 3.5) & np.isfinite(d)
    profile = profile / (profile.sum(0) + 1.0e-15)
    flux = np.zeros(d.shape[1])
    for i in range(3):
        r = np.where(mask, d - profile * flux, 0.0)
        scale = err[None, :]
        weight = mask / (1.0 + (r / (4.5 * scale)) ** 2)
        eff = np.sum(weight * profile ** 2, axis=0)
        flux = np.sum(np.where(mask, d, 0.0) * weight * profile, axis=0) / np.maximum(eff, 1.0e-9)
    noise = err / np.sqrt(np.maximum(eff, 1.0e-9))
    return flux, noise, float(np.mean(y)), float(y[-1] - y[0]), s, amp, sn


def inventory():
    docs = read("raw/es_056_science.csv")
    return sorted([r for r in docs if r["instrument"] == "CRIRES"], key=lambda x: x["mjd_obs"])


def file(r):
    return Path("scratch") / ("gcr_" + r["dp_id"][6:25].replace("-", "").replace(":", "") + ".fits")


def extract(pair):
    f, g = [file(d) for d in pair]
    a, x, u, w = load(f)
    b, y, v, z = load(g)
    assert a["ESO SEQ NODPOS"] != b["ESO SEQ NODPOS"]
    assert np.max(abs(w - z)) < 0.03
    info = []
    products = []
    for r, p, h, d, start, waves in [(pair[0], f, a, x - y, u, w), (pair[1], g, b, y - x, v, z)]:
        nod = h["ESO SEQ NODPOS"]
        throw = float(h["ESO SEQ NODTHROW"])
        tar = h["ESO INS WLEN CWLEN"]
        air = (h["ESO TEL AIRM START"] + h["ESO TEL AIRM END"]) / 2
        for j, im in enumerate(d):
            c = start[j] + (-1 if nod == "A" else 1) * throw / 0.086 / 2
            flux, noise, loc, slope, width, amp, sn = collapse(im, c)
            snpix = np.median(flux[32:-32] / noise[32:-32])
            info.append(
                dict(
                    dp_id=r["dp_id"],
                    path=str(p),
                    other=str(g if p == f else f),
                    name=r["object"],
                    ob=r["ob_name"],
                    date=h["DATE-OBS"][:10],
                    mjd=h["MJD-OBS"] + 0.5 * float(r["exposure"]) / 86400,
                    airmass=air,
                    setting=tar,
                    chip=j + 1,
                    nod=nod,
                    y=loc,
                    delta_y=loc - c,
                    slope=slope,
                    sigma=width,
                    peak_adu=amp,
                    profile_snr=sn,
                    pixel_snr=snpix,
                    lo_nm=waves[j, 0],
                    hi_nm=waves[j, -1],
                    sha256=sha(p),
                )
            )
            products.append(np.stack([waves[j], flux, noise]))
    return info, np.stack(products)


def main():
    import json

    folder = Path("scratch/gcr_out")
    folder.mkdir(exist_ok=True)
    data = inventory()
    info = []
    chips = []
    for i in range(0, len(data), 2):
        pair = data[i : i + 2]
        if not all(file(r).exists() for r in pair):
            continue
        key = folder / ("nod_%03d.npz" % i)
        if not key.exists():
            rows, frames = extract(pair)
            np.savez(key, rows=json.dumps(rows, default=float), frames=frames)
        with np.load(key) as tmp:
            rows = json.loads(str(tmp["rows"]))
            frames = tmp["frames"]
        info.extend(rows)
        chips.append(frames)
        print(
            i,
            rows[0]["date"],
            rows[0]["setting"],
            [round(r["pixel_snr"], 2) for r in rows],
            flush=True,
        )
    if len(info) < 192:
        print("partial, waiting for remaining pairs")
        return
    loc = EarthLocation.from_geodetic(-70.404 * u.deg, -24.627 * u.deg, 2635 * u.m)
    pos = SkyCoord(39.0001 * u.deg, -23.5222 * u.deg)
    t = Time([r["mjd"] for r in info], format="mjd", scale="utc", location=loc)
    b = t.tdb + t.light_travel_time(pos)
    v = pos.radial_velocity_correction(obstime=t).to_value("km/s")
    for r, jd, bv in zip(info, b.jd, v):
        r.update(bjd_tdb=jd, bary_kms=bv)
    save("input/gcr_chips.csv", info)
    np.savez_compressed("input/gcr_spectra.npz", a=np.concatenate(chips))


if __name__ == "__main__":
    main()
