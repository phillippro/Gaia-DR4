"""Check actual CRIRES traces and slit placement of SCR J1845, ESO periods 79, 89 and 91."""
import argparse
import io
import subprocess
from itertools import groupby
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

from inventory import read, save, sha
from scr_analysis import geometry
from scr_input import spec_options
from scr_orbit import JD, TREF, YR
from spectra import PARANAL

iers.conf.auto_download = False
iers.conf.auto_max_age = None


def load(path):
    z = path.read_bytes()
    if not z.startswith(b"SIMPLE"):
        z = subprocess.run(["gzip", "-dc"], input=z, stdout=subprocess.PIPE, check=True).stdout
    with fits.open(io.BytesIO(z)) as f:
        h = f[0].header.copy()
        data = np.stack([a.data.astype("f4") for a in f[1:5]])
        waves = []
        for j, a in enumerate(f[1:5], 1):
            lo = float(h[f"ESO INS WLEN STRT{j}"])
            hi = float(h[f"ESO INS WLEN END{j}"])
            w1 = float(a.header.get("ESO INS WLEN STRT", lo))
            w2 = float(a.header.get("ESO INS WLEN END", hi))
            waves.append(np.linspace(w1, w2, data.shape[-1]))
        scale = float(f[1].header.get("CD2_2", 0.086))
        return h, data, np.stack(waves), scale


def meta(path, item):
    h, im, w, pix = load(path)
    g = lambda s: h["ESO " + s]
    time = Time(
        float(h["MJD-OBS"]) + float(item["exposure"]) / 172800.0,
        format="mjd",
        scale="utc",
        location=PARANAL,
    )
    pos = SkyCoord(h["RA"] * u.deg, h["DEC"] * u.deg)
    bjd = (time.tdb + time.light_travel_time(pos)).jd
    dt = (time.tcb + time.light_travel_time(pos)).jd - JD
    rv = pos.radial_velocity_correction(obstime=time).to_value("km/s")
    mode = g("INS1 DROT MODE")
    pa = float(g("INS1 DROT POSANG"))
    a0, a1 = [float(g("TEL PARANG " + s)) for s in ("START", "END")]
    info = dict(
        key=path.stem,
        dp_id=item["dp_id"],
        target=item["target"],
        program=item["prog_id"],
        obs=item["ob_id"],
        date=time.isot[:10],
        mjd=time.mjd,
        bjd=bjd,
        dt=dt,
        bary=rv,
        exptime=item["exposure"],
        nod=g("SEQ NODPOS"),
        throw=g("SEQ NODTHROW"),
        offy=g("SEQ CUMOFFSETY"),
        band=item["filter_path"],
        setting=g("INS WLEN CWLEN"),
        mode=mode,
        pa=pa,
        start=a0,
        end=a1,
        width=g("INS SLIT1 WID"),
        scale=pix,
        ra=h["RA"],
        dec=h["DEC"],
        nrows=im.shape[1],
        ncols=im.shape[2],
        sha256=sha(path),
    )
    return info, im, w


def mad(x, axis=None):
    return 1.4826 * np.nanmedian(abs(x - np.nanmedian(x, axis=axis, keepdims=True)), axis=axis)


def profiles(im):
    a = im[:, :, 35:-35]
    return np.array([np.nanmedian(q, axis=-1) for q in np.array_split(a, 4, axis=-1)])


def extract():
    meta_rows = []
    profiles_raw = {}
    for ob, rows in groupby(
        list(spec_options()), key=lambda a: (a["ob_id"], a["dp_id"].split("T")[0])
    ):
        data = list(rows)
        for first, second in zip(data[::2], data[1::2]):
            a, x, w = meta(Path("scratch", first["key"] + ".fits"), first)
            b, y, v = meta(Path("scratch", second["key"] + ".fits"), second)
            assert a["nod"] != b["nod"] and np.allclose(w, v)
            assert a["setting"] == b["setting"]
            name = a["key"]
            a.update(pair=name, sign=1)
            b.update(pair=name, sign=-1)
            meta_rows.extend([a, b])
            diff = x - y
            p = profiles(diff)
            profiles_raw[name] = p
            center = np.nanmedian(p, axis=(0, 1))
            z = gaussian_filter1d(np.nan_to_num(center - np.nanmedian(center)), 0.9)
            j, k = z.argmax(), z.argmin()
            peaks, _ = find_peaks(abs(z), distance=4)
            peaks = sorted(peaks, key=lambda i: -abs(z[i]))[:6]
            print(
                name,
                a["target"],
                a["setting"],
                x.shape,
                a["nod"] + b["nod"],
                a["mode"],
                a["pa"],
                round(a["start"]),
                round(a["end"]),
                j,
                k,
                round(z[j], 2),
                round(z[k], 2),
                [(l, round(z[l] / max(abs(z[j]), 1.0e-5), 3)) for l in peaks],
                flush=True,
            )
            np.savez_compressed("scratch/" + name + "_nod.npz", diff=diff, w=w)
    assert len(meta_rows) == len(list(spec_options()))
    save("input/scr_spectra.csv", meta_rows)
    np.savez_compressed("input/scr_profiles.npz", **profiles_raw)


def kinematics():
    from orbits import projected

    rows = read("results/scr_binary.csv")
    variants = [
        "joint",
        "all unblended",
        "NACO north minus",
        "NACO north plus",
        "no ERIS",
        "q=0.53 and B drift",
    ]
    out = []
    for a in read("input/scr_spectra.csv"):
        for model in rows:
            if model["variant"] not in variants:
                continue
            z = {k: float(model[k]) for k in ("period_yr", "tp", "plx", "ecc", "A", "F", "B", "G")}
            t = np.array([float(a["dt"])])
            vec = geometry(z, t)[0]
            km, K = projected(
                [z[x] for x in "AFBG"],
                t,
                z["period_yr"] * YR,
                z["ecc"],
                (TREF - z["tp"]) / z["period_yr"],
                z["plx"],
            )
            ang = (
                float(a["pa"])
                if a["mode"] == "SKY"
                else 0.5 * (float(a["start"]) + float(a["end"]))
            )
            s, c = np.sin(np.deg2rad(ang)), np.cos(np.deg2rad(ang))
            along = s * vec[0] + c * vec[1]
            cross = c * vec[0] - s * vec[1]
            width = float(a["width"]) * 1000.0
            out.append(
                dict(
                    key=a["key"],
                    date=a["date"],
                    variant=model["variant"],
                    band=a["band"],
                    true_pa=np.rad2deg(np.arctan2(*vec)) % 360.0,
                    rho=np.linalg.norm(vec),
                    slit_pa=ang,
                    slit_width=width,
                    along=along,
                    cross=cross,
                    dy=-along / 1000.0 / float(a["scale"]),
                    B_if_A_centered=abs(cross) <= width / 2.0,
                    both_possible=abs(cross) <= width,
                    relative_rv_one_node=km[0],
                    relative_K=K,
                )
            )
    return out


def center(y, radius=3):
    h = y - np.nanmedian(y)
    i = np.nanargmax(h)
    x = np.arange(len(y)) - i
    use = abs(x) <= radius
    w = np.maximum(0.0, h[use])
    if np.sum(w) == 0:
        return None
    return i + (x[use] @ w) / np.sum(w)


def contrast(row, dy):
    z = np.nan_to_num(row.copy().astype(float))
    # Quarter-chip profiles distinguish a second trace from detector offsets.
    if not np.ptp(z) > 0 or abs(dy) < 6.0:
        return None
    c = center(z)
    x = np.arange(len(z)) - c
    near = abs(x) < 3.0
    if min(c, len(z) - c) < 19:
        return None
    h = np.max(z[near]) - np.median(z[(abs(x) > 20) & (abs(x) < 35)])
    if h <= 0:
        return None
    # Test both sides separately. A local quadratic removes smooth leakage.
    step = np.arange(-6, 7)
    s = min(4.5, max(1.0, np.sum(z[near] - np.median(z)) / (h * 2.5)))
    basis = np.exp(-0.5 * (step / s) ** 2)
    mat = np.column_stack([np.ones(len(step)), step, step ** 2, basis])
    poly = np.linalg.pinv(mat)[-1]

    def amp(d):
        return poly @ np.interp(c + d + step, np.arange(len(z)), z) / h

    test = amp(dy)
    mirror = amp(-dy)
    ctrl = np.array([amp(i) for i in range(-30, 31) if abs(i) > 18])
    scan = np.arange(-2.0, 2.01, 0.25)
    vals = np.array([amp(dy + w) for w in scan])
    return dict(
        center=c,
        peak=h,
        ratio=test,
        mirror=mirror,
        difference=test - mirror,
        local_scatter=mad(ctrl),
        near_shift=scan[vals.argmax()],
        maximum=vals.max(),
    )


def screen():
    geometry_data = kinematics()
    meta = read("input/scr_spectra.csv")
    profile = []
    summary = []
    with np.load("input/scr_profiles.npz") as f:
        for r in meta:
            key = r["key"]
            g = next(k for k in geometry_data if k["key"] == key and k["variant"] == "joint")
            data = f[r["pair"]] * float(r["sign"])
            split = []
            for i, ch in enumerate(data.transpose(1, 0, 2)):
                for j, part in enumerate(ch):
                    z = contrast(part, g["dy"])
                    if z is None:
                        continue
                    split.append(dict(key=key, chip=i + 1, quarter=j + 1, **z))
            profile.extend(split)
            if not split:
                continue
            ratio = np.array([k["difference"] for k in split])
            delta = np.array([k["near_shift"] for k in split])
            info = dict(
                **g,
                setting=r["setting"],
                nod=r["nod"],
                parts=len(split),
                ratio=np.median([z["ratio"] for z in split]),
                mirror=np.median([z["mirror"] for z in split]),
                difference=np.median(ratio),
                scatter=mad(ratio),
                positive=int((ratio > 0.0).sum()),
                centered=int((abs(delta) <= 1.5).sum()),
                shift=np.median(delta),
                dispersion=mad(delta),
            )
            print(
                key,
                round(g["cross"]),
                round(g["dy"], 2),
                len(split),
                info["positive"],
                info["centered"],
                *[round(info[k], 4) for k in ("ratio", "mirror", "difference", "scatter", "shift")],
            )
            summary.append(info)
    save("results/scr_slits.csv", geometry_data)
    save("results/scr_trace_parts.csv", profile)
    save("results/scr_traces.csv", summary)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--extract", action="store_true")
    if ap.parse_args().extract:
        extract()
    else:
        screen()
