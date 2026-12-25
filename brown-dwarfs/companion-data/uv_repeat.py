"""UVES repeat spectroscopy for late-type companions in the southern sample.

Retain order/atmospheric diagnostics and alternative templates. A single
aperture on a close binary remains a blend even with a strong peak.
"""

import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import gaussian_filter1d
from scipy.signal import fftconvolve

from inventory import read, save
from queries import catalog
from reduce_uv import ZERO, peak
from spectra import CLEAN, DV, LAG, TEMPLATE, per_piece, pieces, readuv, uniform

KOEB = "4992141475709008128"
KOEA = "4992138830007506048"
SIDS = {
    "koe": (KOEB, KOEA),
    "den": ("6616442994033876480", "6616442994033876352"),
    "sips": ("6450595924277607040", "6450595924275742848"),
}
# Keep pixels well away from the O2 A and B bands for stellar velocities.
AIR = [(6862, 6940), (7593, 7695), (8180, 8320), (9270, 9440)]
BINS = pieces(CLEAN)
G = np.array([i[2] for i in BINS])
PARTS = BINS + pieces(AIR)
TG = np.array([i[2] for i in pieces(AIR)])


def filtered(spec):
    # As in spectra.bandpass, using FFT for the low-frequency continuum.
    w, y, e = uniform(spec, DV)
    ok = np.isfinite(y + e) & (e > 0.0)
    g = np.exp(-0.5 * (np.arange(-400, 401) / 90.0) ** 2)
    g /= g.sum()
    sm = lambda x: fftconvolve(x, g, mode="same")
    cov = sm(ok.astype(float))
    avg = sm(np.where(ok, y, 0)) / cov.clip(0.03)
    noise = sm(np.where(ok, e, 0)) / cov.clip(0.03)
    ok &= (cov > 0.91) & (e < 2.5 * noise)
    diff = np.where(ok, (y - avg) / np.maximum(np.abs(avg) * 0.22, noise).clip(1.0e-16), 0.0)

    def make(sigma):
        z = gaussian_filter1d(np.clip(diff, -5.0, 5.0), sigma)
        z[~ok] = 0.0
        return w, z, ok

    return {s: make(s) for s in (2.0, 4.0, 7.0)}


def offset(a, r):
    t = Time(a["bjd_tdb"], format="jd", scale="tdb").jyear - float(r["ref_epoch"])
    d = np.cos(np.deg2rad(float(r["dec"])))
    return np.hypot(
        3600 * d * (a["ra"] - float(r["ra"])) - t * 0.001 * float(r["pmra"]),
        3600 * (a["dec"] - float(r["dec"])) - t * 0.001 * float(r["pmdec"]),
    )


def getdata(files):
    data = {}
    meta = {}
    cat = catalog()
    for i, p in enumerate([Path("raw", "template_" + name + ".fits") for name in TEMPLATE] + files):
        k = TEMPLATE[i] if i < len(TEMPLATE) else p.stem
        row, trio = readuv(k, p)
        h = fits.getheader(p)
        if i >= len(TEMPLATE):
            kind = p.stem.split("_")[1]
            query = json.loads(Path("queries", p.stem + ".json").read_text())
            row.update(
                dp_id=query["url"].split("/")[-1],
                program=h.get("ESO OBS PROG ID"),
                ra=h["RA"],
                dec=h["DEC"],
                setup=h["ORIGFILE"].split("_RED")[-1].split(".")[0]
                if "ORIGFILE" in h
                else h["SPEC_RES"],
                obs=Time(row["mjd_mid"], format="mjd", scale="utc").isot[:10],
                slit_pa=h.get("ESO ADA POSANG"),
                mode=h.get("ESO INS DROT MODE"),
            )
            row.update(
                offset_first=offset(row, cat[SIDS[kind][0]]),
                offset_second=offset(row, cat[SIDS[kind][1]]),
            )
            if kind == "koe":
                star = "LEHPM" in row["target"].upper()
                assert (
                    min(row["offset_first"], row["offset_second"]) < 6
                    and (row["offset_first"] > row["offset_second"]) == star
                )
                row["object"] = "Koe A" if star else "Koe B"
            else:
                row["object"] = kind + " blend"
        meta[k] = row
        data[k] = filtered(trio)
        print(k, row["target"], row["snr_8100"], row["snr_8500"], flush=True)
    return data, meta


def air(c):
    # Use only topocentric telluric shifts. Inspect the individual bands.
    out = []
    for i in range(4):
        blocks = c[TG == i]
        q = blocks.sum(axis=0)
        x = peak(LAG, q, abs(LAG) <= 10)
        if (
            not np.isfinite(x)
            or abs(x) > 7
            or q.max() <= 0
            or q[abs(LAG) < 10].max() < 0.8 * q.max()
        ):
            x = np.nan
        out.append(x)
    return np.array(out)


def fit_cc(vel, c, boot=0):
    s = c.sum(axis=0)
    if not np.any(s > 0):
        return {}
    v0 = peak(vel, s)
    away = np.abs(vel - v0) > 50.0
    k = int(np.argmax(s))
    zero = np.median(s[away])
    contrast = (s[k] - zero) / np.std(s[away])
    # Fit the centre of the peak with a local quadratic. An over-broad
    # velocity window can absorb molecular pseudo-continuum structure.
    m = abs(vel - v0) < 5.1
    if m.sum() < 9:
        return {}
    x = vel[m] - v0
    W = np.linalg.pinv(np.column_stack([np.ones(len(x)), x, x * x]))
    a, b, d = W @ s[m]
    v = v0 + np.clip(-0.5 * b / min(d, -1.0e-10), -2.5, 2.5)
    R = dict(
        v=v,
        raw_max=v0,
        contrast=contrast,
        side=(np.max(s[away]) - zero) / (s[k] - zero),
        curvature_width=np.sqrt(max(a - zero, 0.0) / max(-d, 1.0e-8)),
        nseg=np.sum(np.std(c, axis=1) > 0.0),
    )
    if boot:
        rng = np.random.default_rng(201264)
        ii = np.where(np.std(c, axis=1) > 0.0)[0]
        p = rng.multinomial(len(ii), np.ones(len(ii)) / len(ii), size=boot)
        res = p @ c[ii]
        j = res.argmax(1)
        connected = abs(vel[j] - v0) < 20.0
        j = j.clip(1, len(vel) - 2)
        u, y, z = res[np.arange(boot)[:, None], j[:, None] + [-1, 0, 1]].T
        v = vel[j] + 0.5 * (u - z) / (u + z - 2 * y - 1.0e-14)
        R.update(
            connected=np.mean(connected),
            spread=np.ptp(np.quantile(v[connected], [0.16, 0.84])) / 2
            if connected.any()
            else np.nan,
        )
    return R


def compare(a, b, meta, data, transfer, include=0):
    rows = []
    ma, mb = meta[a], meta[b]
    for sm in (2.0, 4.0, 7.0):
        w, y, ok = data[a][sm]
        _, ref, mask = data[b][sm]
        C = per_piece(y, ref, ok, mask, w, PARTS)
        c = C[: len(G)]
        sky = air(C[len(G) :])
        good = sky[np.isfinite(sky)]
        atm = np.median(good) if len(good) else 0.0
        s = np.std(good) if len(good) > 1 else np.nan
        dv = ma["bc_kms"] - mb["bc_kms"]
        vel = LAG + dv - atm + transfer
        for sel, use in [
            ("all", G >= 0),
            ("blue", G <= 2),
            ("red", G >= 3),
            ("last", G == 4),
            ("without last", G < 4),
            ("middle", G == 3),
        ]:
            q = fit_cc(vel, c[use], 1024 if sm == 4.0 and sel == "all" else 0)
            if not q:
                continue
            rows.append(
                dict(
                    key=a,
                    ref=b,
                    object=ma["object"],
                    date=ma["obs"],
                    method="template" if b in TEMPLATE else "pair",
                    smooth=sm,
                    subset=sel,
                    air_count=len(good),
                    air=atm,
                    air_spread=s,
                    air_B=sky[0],
                    air_A=sky[1],
                    air_water=sky[2],
                    air_long=sky[3],
                    bary=dv,
                    transfer=transfer,
                    **q
                )
            )
    return rows


def reduce(partial=False):
    prefix = "scratch/" if partial else "results/"
    files = sorted(Path("raw").glob("multiuv_*.fits"))
    if not partial:
        assert len(files) == len(list(Path("queries").glob("multiuv_*.json")))
    data, meta = getdata(files)
    save(prefix + "uv_multi_products.csv", [m for k, m in meta.items() if k not in TEMPLATE])
    shifts = {
        r["template"]: float(r["calib_shift"])
        for r in read("results/uves_night.csv")
        if r["variant"] == "default"
    }
    out = []
    for p in files:
        for t in TEMPLATE:
            out.extend(compare(p.stem, t, meta, data, ZERO[t] + shifts[t]))
        for q in files:
            if (
                meta[p.stem]["object"] == meta[q.stem]["object"]
                and meta[p.stem]["bjd_tdb"] > meta[q.stem]["bjd_tdb"]
            ):
                out.extend(compare(p.stem, q.stem, meta, data, 0.0))
        rows = [
            a
            for a in out
            if a["key"] == p.stem
            and a["smooth"] == 4
            and a["subset"] == "all"
            and a["method"] == "template"
        ]
        print(
            p.stem,
            [
                (
                    r["ref"],
                    *[
                        round(r[k], 2)
                        for k in ("v", "contrast", "spread", "connected", "air", "air_spread")
                    ],
                )
                for r in rows
            ],
            flush=True,
        )
    save(prefix + "uv_multi.csv", out)


if __name__ == "__main__":
    reduce("--partial" in sys.argv)
