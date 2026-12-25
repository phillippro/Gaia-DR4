"""Resolve the two spatial traces of epsilon Indi B in 2006 CRIRES J-band frames."""
import io
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

from gcr_extract import robust
from inventory import read, save, sha


@lru_cache(maxsize=3)
def open_raw(p):
    raw = p.read_bytes()
    if not raw.startswith(b"SIMPLE"):
        raw = subprocess.run(["gzip", "-dc"], input=raw, stdout=subprocess.PIPE, check=True).stdout
    with fits.open(io.BytesIO(raw)) as hd:
        header = hd[0].header
        data = np.stack([h.data for h in hd[1:5]])
    wave = np.stack(
        [
            np.linspace(
                header["ESO INS WLEN STRT" + str(i)], header["ESO INS WLEN END" + str(i)], 1024
            )
            for i in range(1, 5)
        ]
    )
    return header, data, wave


def allframes():
    return sorted(Path("scratch").glob("ecr*fits"))


def preview():
    h, x, w = open_raw(allframes()[0])
    g, y, z = open_raw(allframes()[1])
    print(
        [
            (k, v)
            for k, v in h.items()
            if any(
                s in k
                for s in [
                    "SLIT",
                    "POL",
                    "SEEI",
                    "TEL AMBI FWHM",
                    "FOCS",
                    "INS GRAT",
                    "FCWN",
                    "SHUT",
                ]
            )
        ][:32]
    )
    print(h["ESO SEQ NODPOS"], g["ESO SEQ NODPOS"])
    for j, d in enumerate(x - y):
        a = np.nanmedian(d[:, 60:-60], axis=1)
        a -= median_filter(a, 45)
        for k in (1, -1):
            peak = np.argmax(k * a[35:-35]) + 35
            print(j + 1, k, peak, np.round(a[peak - 19 : peak + 20], 1))


from scipy.optimize import least_squares


def shape(t, beta=3.0):
    return (1.0 + (2.0 ** (1.0 / beta) - 1.0) * (t * 2.0) ** 2) ** (-beta)


def dark_rows(im, init):
    k = int(round(init))
    a = im[k - 49 : k + 40].copy().astype(float)
    lo = np.arange(len(a)) - 49
    for parity in (0, 1):
        m = np.where((lo % 2) == parity)[0]
        ii = m[(lo[m] < -31) | (lo[m] > 21)]
        a[m] -= np.nanmedian(a[ii], axis=0)
    return a


def profile(p, y, beta):
    z, dist, width = p[:3]
    t1 = shape((y - z) / width, beta)
    t2 = shape((y - z + dist) / width, beta)
    return t1, t2


def find(prof, init=None, beta=3.0):
    y = np.arange(len(prof)) - 49.0
    sel = (y > -37) & (y < 26)
    p = prof[sel]
    v = y[sel]
    cen = np.argmax(gaussian(p)) - len(p) + 26.0
    if init is None:
        cen = np.clip(cen, -11.0, 11.0)
        init = [cen, 10.5, 7.5]
        delta = 15.0
    else:
        delta = 5.0
    amp = max(0.3, np.nanmax(gaussian(p)))
    z0 = np.array([*init, 1.0, 0.60, 0.0, 0.0, 0.0])
    l = np.array([init[0] - delta, 7.0, 2.0, 0.2, 0.08, -0.55, -0.55, -0.7])
    h = np.array([init[0] + delta, 14.0, 17.0, 2.2, 2.0, 0.55, 0.55, 0.7])

    def fun(q):
        a, b = profile(q, v, beta)
        return p / amp - (q[3] * a + q[4] * b + q[5] + q[6] * ((-1.0) ** v) + q[7] * v / 40.0)

    res = least_squares(
        fun, np.clip(z0, l + 0.001, h - 0.001), loss="soft_l1", f_scale=0.05, bounds=(l, h)
    )
    q = res.x
    return q[:3], q[4] / q[3], robust(res.fun), amp * q[3]


def gaussian(p):
    from scipy.ndimage import gaussian_filter1d

    return gaussian_filter1d(np.nan_to_num(p), 1.6)


def solve(a, path, sep, width, beta):
    # Fit the two spatial profiles to every column simultaneously. Sky was
    # estimated separately on odd and even readout rows off both traces.
    y = np.arange(len(a))[:, None] - 49.0
    v, w = profile((path, sep, width), y, beta)
    v /= np.sum(v, axis=0)
    w /= np.sum(w, axis=0)
    bad = np.zeros_like(a, dtype=bool)
    bad[0:2] = bad[-2:] = True
    bg = np.abs(y + 5) > 26
    noise = robust(a[bg[:, 0]], axis=0)
    typical = np.nanmedian(noise)
    noise = np.maximum(noise, typical * 0.58)
    mask = (np.isfinite(a) & (abs(y - path + sep * 0.5) < sep * 0.5 + width * 2.2)) & ~bad
    yobs = np.where(mask, a, 0.0)
    wt = mask.astype(float)
    for it in range(4):
        va = np.sum(wt * v * v, axis=0)
        vb = np.sum(wt * w * w, axis=0)
        cc = np.sum(wt * w * v, axis=0)
        ua = np.sum(wt * yobs * v, axis=0)
        ub = np.sum(wt * yobs * w, axis=0)
        det = np.maximum(va * vb - cc * cc, 1.0e-12)
        A = (vb * ua - cc * ub) / det
        B = (va * ub - cc * ua) / det
        r = (yobs - v * A - w * B) / noise
        wt = mask / (1.0 + (r / 4.5) ** 2)
    scale = np.maximum(
        1.0, np.sqrt(np.sum(wt * r * r, axis=0) / np.maximum(1.0, np.sum(wt, axis=0) - 2.0))
    )
    err = noise * scale
    return np.stack(
        [
            A,
            B,
            err * np.sqrt(vb / det),
            err * np.sqrt(va / det),
            -cc / np.sqrt(np.maximum(va * vb, 1.0e-12)),
        ]
    )


def measure_one(im, init):
    k = int(round(init))
    a = dark_rows(im, k)
    profile0 = np.nanmedian(a[:, 40:-40], axis=1)
    p, ratio, err, amp = find(profile0)
    split = np.array_split(a[:, 32:-32], 6, axis=1)
    series = [find(np.nanmedian(v, axis=1), p) for v in split]
    loc = np.array([r[0][0] for r in series])
    z = np.arange(6) * 160.0 + 111.5
    take = abs(loc - p[0]) < 3.0
    poly = np.polyfit(z[take], loc[take], 1) if take.sum() >= 3 else [0.0, p[0]]
    path = np.polyval(poly, np.arange(1024))
    prior = np.clip(p[1], 9.6, 11.4)
    width = np.clip(p[2], 2.3, 13.0)
    main = solve(a, path, prior, width, 3.0)
    pg, _, _, _ = find(profile0, p, beta=100.0)
    alternative = solve(
        a, path + np.clip(pg[0] - p[0], -1.0, 1.0), 10.5, np.clip(pg[2], 2.3, 13.0), 100.0
    )
    s = main[:2, 32:-32] / np.maximum(main[2:4, 32:-32], 0.001)
    return (
        dict(
            y=k + p[0],
            slope=path[-1] - path[0],
            sep=p[1],
            adopted_sep=prior,
            width=p[2],
            ratio=ratio,
            amp=amp,
            scatter=err,
            snr_a=np.nanmedian(s[0]),
            snr_b=np.nanmedian(s[1]),
            correlation=np.median(main[-1]),
            alternative_sep=pg[1],
            alternative_width=pg[2],
        ),
        np.concatenate([main, alternative]),
        profile0,
    )


def process(a, b):
    docs = []
    x0, X, W = open_raw(a)
    x1, Y, Z = open_raw(b)
    assert x0["ESO SEQ NODPOS"] != x1["ESO SEQ NODPOS"]
    assert np.max(abs(W - Z)) < 0.05
    spectra = []
    profiles = []
    for p, d, h, grid in [(a, X - Y, x0, W), (b, Y - X, x1, Z)]:
        nod = h["ESO SEQ NODPOS"]
        base = np.array([148.0, 149.0, 138.0, 133.0]) + (0.0 if nod == "A" else 121.0)
        for chip, y0 in enumerate(base):
            row, spec, profile0 = measure_one(d[chip], y0)
            docs.append(
                dict(
                    frame=p.stem,
                    chip=chip + 1,
                    date=h["DATE-OBS"],
                    mjd=h["MJD-OBS"] + h["EXPTIME"] * 0.5 / 86400,
                    nod=nod,
                    pix_origin=y0,
                    airmass=(h["ESO TEL AIRM START"] + h["ESO TEL AIRM END"]) / 2,
                    slit_angle=h["ESO INS DROT POSANG"],
                    slit_width=h["ESO INS SLIT WIDTH"],
                    lambda_nm=h["ESO INS WLEN CWLEN"],
                    start_nm=grid[chip, 0],
                    end_nm=grid[chip, -1],
                    fwhm=h.get("ESO TEL AMBI FWHM START"),
                    sha256=sha(p),
                    **row,
                )
            )
            profiles.append(profile0)
            spectra.append(np.vstack([grid[chip], spec]))
    return docs, np.stack(spectra), np.stack(profiles)


def main():
    import json

    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from astropy.time import Time

    from spectra import PARANAL

    originals = sorted(
        [r for r in read("raw/es_009_science.csv") if r["instrument"] == "CRIRES"],
        key=lambda x: x["mjd_obs"],
    )
    bykey = {r["dp_id"][6:25].replace("-", "").replace(":", ""): r for r in originals}
    todo = [Path("scratch/ecr_" + k + ".fits") for k in bykey]
    folder = Path("scratch/early")
    folder.mkdir(parents=True, exist_ok=True)
    rows = []
    blocks = []
    profiles = []
    for i in range(0, len(todo), 2):
        a, b = todo[i : i + 2]
        if not a.exists() or not b.exists():
            continue
        out = folder / f"pair{i:02d}.npz"
        if not out.exists():
            data, blocks0, pf = process(a, b)
            np.savez(out, data=json.dumps(data, default=float), spec=blocks0, pf=pf)
        with np.load(out) as f:
            info = json.loads(str(f["data"]))
            rows.extend(info)
            blocks.append(f["spec"])
            profiles.append(f["pf"])
            for x in info:
                x["dp_id"] = bykey[x["frame"][4:]]["dp_id"]
            print(
                i,
                info[0]["lambda_nm"],
                [(round(d["sep"], 1), round(d["snr_a"], 1), round(d["snr_b"], 1)) for d in info],
                flush=True,
            )
    if not rows:
        return
    t = Time([r["mjd"] for r in rows], format="mjd", scale="utc", location=PARANAL)
    pos = SkyCoord(331.06 * u.deg, -56.786 * u.deg)
    jd = (t.tdb + t.light_travel_time(pos)).jd
    bv = pos.radial_velocity_correction(obstime=t).to_value("km/s")
    for k, r in enumerate(rows):
        r["bary_kms"] = bv[k]
        r["bjd_tdb"] = jd[k]
    dest = "input" if len(rows) == len(todo) * 4 else "scratch"
    save(dest + "/indi_crires.csv", rows)
    np.savez_compressed(
        dest + "/indi_spectra.npz", spec=np.concatenate(blocks), profiles=np.concatenate(profiles)
    )


if __name__ == "__main__":
    main()
