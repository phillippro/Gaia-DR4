"""What does a short CRIRES+ sequence actually measure on the L4 companion?

Fit four signed profiles across the slit, in both nods, preserving detector
and order. Use the two nod differences from a pair together. Determine
whether the first pair on each night can test the selected Gaia solutions.
"""
import json
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from scipy.optimize import least_squares

from atmosphere import C, Sky, fit_tau, pixels
from inventory import read, save, sha
from lcr_rv import coadd, peak
from orbits import JD, projected
from slitcheck import SETTINGS, moffat, pair
from spectra import PARANAL

NIGHTS = [59885, 59887, 59888]
SID = "4963614887043331072"
SEP = 3.907823143


def geometry(block, rough):
    # Model order curvature using the bright beam in each of 16 bins.
    near = block[:, rough - 45 : rough + 47]
    e = np.nanmedian(near, axis=0)
    k = np.argmax(e[:72]) + rough - 45
    z = np.arange(len(e)) + rough - 45
    # The bright A and B nods are separated by about 36 pixels.
    ybins = np.arange(16)
    y = z[np.argmax(near * (abs(z - k) < 15), axis=1)]
    valid = np.ones(len(y), bool)
    for i in range(4):
        c = np.polyfit(ybins[valid], y[valid], 2)
        r = y - np.polyval(c, ybins)
        valid = abs(r) < max(1.5, 3.0 * np.median(abs(r)))
        if valid.sum() < 10:
            return
    centers = np.polyval(c, ybins)
    rng = np.arange(-100.0, 67.0)
    p = np.stack(
        [np.interp(rng + m, np.arange(len(line)), line) for m, line in zip(centers, block)]
    )
    prof = np.median(p, axis=0)
    h = np.max(prof) - np.median(prof)
    if h < 5:
        return
    prof = prof / h
    # Two positions on the slit, each with the same (free) nod displacement.
    def model(b):
        yc, d, sep, w1, w2, a, bb, f, g, off, s = b
        return (
            a * moffat(rng - yc, w1)
            - bb * moffat(rng - yc - d, w2)
            + f * moffat(rng - yc + sep, w1)
            - g * moffat(rng - yc - d + sep, w2)
            + off
            + s * rng / 80.0
        )

    x = least_squares(
        lambda b: model(b) - prof,
        [0.0, 36.0, 70.0, 10.0, 10.0, 1.0, 1.0, 0.04, 0.04, 0.0, 0.0],
        bounds=(
            [-5.0, 30.0, 60.0, 3.0, 3.0, 0.2, 0.2, -0.1, -0.1, -1.0, -1.0],
            [5.0, 42.0, 81.0, 24.0, 24.0, 2.0, 2.0, 0.25, 0.25, 1.0, 1.0],
        ),
        loss="soft_l1",
        f_scale=0.008,
    )
    yc, d, sep, w1, w2, a, bb, f, g, off, s = x.x
    rms = np.median(abs(x.fun)) * 1.4826
    trace = np.polyval(c, (np.arange(2048) + 0.5) / 128.0 - 0.5) + yc
    stats = dict(
        throw_px=d,
        separation_px=sep,
        sep_arcsec=2.0 * sep / d,
        width1=w1,
        width2=w2,
        ratio1=f / a,
        ratio2=g / bb,
        rms=rms,
        amp1=a * h,
        amp2=bb * h,
        trace_rms=np.std(r[valid]),
        trace_y=np.median(trace),
    )
    return stats, trace, np.stack([rng, prof, model(x.x)])


def optimal(image, pars, trace):
    # Fit the four signed beams and local background independently per column.
    xx = np.arange(2048)
    ix = np.rint(trace).astype(int) + np.arange(-96, 64)[:, None]
    assert ix.min() >= 0 and ix.max() < 2048
    x = (ix - trace).T
    d, sep, w1, w2 = [pars[k] for k in ["throw_px", "separation_px", "width1", "width2"]]
    a = np.stack(
        [
            moffat(x, w1),
            -moffat(x - d, w2),
            moffat(x + sep, w1),
            -moffat(x - d + sep, w2),
            np.ones_like(x),
            x / 80.0,
        ],
        axis=2,
    )
    y = image[ix, xx].T.astype(float)
    w = np.isfinite(y) & (abs(y) < 1.0e4)
    wt = w.astype(float)
    y = np.where(w, y, 0.0)
    for i in range(3):
        X = a.swapaxes(1, 2) * wt[:, None, :]
        M = X @ a + 1e-7 * np.eye(6)
        inv = np.linalg.inv(M)
        pars = (inv @ (X @ y[:, :, None]))[:, :, 0]
        res = y - (a @ pars[:, :, None])[:, :, 0]
        sig = (1.4826 * np.nanmedian(np.abs(res), axis=1)).clip(1.5)
        wt = w / (1.0 + (res / (sig[:, None] * 4.0)) ** 4)
    # Combined nod amplitude, with the full covariance from the column fit.
    out = []
    for k in [0, 2]:
        v = pars[:, k : k + 2].mean(axis=1)
        e = sig * np.sqrt(np.sum(inv[:, k : k + 2, k : k + 2], axis=(1, 2))) / 2.0
        err = np.maximum(e, 0.3 * np.median(e))
        ok = (np.sum(wt, axis=1) > 130) & (err < 3.0 * np.median(err))
        out.append(np.stack([v, err, ok, pars[:, k], pars[:, k + 1]]))
    return np.stack(out)


def extract(partial=False):
    rows = []
    files = []
    spec = []
    profiles = []
    for mjd in NIGHTS:
        paths = [Path("scratch") / f"jp_{mjd}_{i:02d}.fits" for i in [1, 2]]
        if partial and not paths[1].is_file():
            continue
        files.extend(
            dict(
                key=p.stem,
                dp_id=json.loads(Path("queries", p.stem + ".json").read_text())["dp_id"],
                sha256=sha(p),
            )
            for p in paths
        )
        out = Path("scratch") / f"joint_profile_{mjd}.npz"
        if not out.exists():
            ha, hb, cube = pair(*paths)
            assert ha["ESO INS WLEN ID"] == "K2166" and ha["ESO SEQ NODTHROW"] == 2.0
            t = Time(
                0.5 * (ha["MJD-OBS"] + hb["MJD-OBS"]) + ha["EXPTIME"] / 172800.0,
                format="mjd",
                scale="utc",
                location=PARANAL,
            )
            pos = SkyCoord(ha["RA"] * u.deg, ha["DEC"] * u.deg)
            bjd = (t.tdb + t.light_travel_time(pos)).jd
            b = pos.radial_velocity_correction(obstime=t).to_value("km/s")
            base = dict(
                mjd=mjd,
                date=t.isot[:10],
                bjd_tdb=bjd,
                bary_kms=b,
                pa=ha["ESO INS1 DROT POSANG"],
                setting=ha["ESO INS WLEN ID"],
                width=ha["ESO INS SLIT1 WID"],
                air=ha["ESO TEL AIRM START"],
                exptime=ha["EXPTIME"],
                program=ha["ESO OBS PROG ID"],
            )
            info = []
            arr = []
            pp = []
            for det, im in enumerate(cube, 1):
                grid = np.stack([np.nanmedian(z, axis=1) for z in np.split(im, 16, axis=1)])
                for order, rough in enumerate(SETTINGS["K2148"][0], 2):
                    res = geometry(grid, rough)
                    if res is None:
                        continue
                    pars, trace, prof = res
                    value = optimal(im, pars, trace)
                    info.append(dict(**base, chip=det, order=order, **pars))
                    arr.append(value)
                    pp.append(prof)
                    print(
                        mjd,
                        det,
                        order,
                        *[round(pars[k], 3) for k in ["sep_arcsec", "ratio1", "ratio2", "rms"]],
                        flush=True,
                    )
            np.savez(
                out,
                info=json.dumps(info, default=float),
                cube=np.stack(arr).astype("f4"),
                profiles=np.stack(pp).astype("f4"),
            )
        with np.load(out) as d:
            rows.extend(json.loads(str(d["info"])))
            spec.extend(d["cube"])
            profiles.extend(d["profiles"])
    base = "scratch" if partial else "input"
    save(base + "/j0219_traces.csv", rows)
    save(base + "/j0219_files.csv", files)
    np.savez_compressed(
        base + "/j0219_spectra.npz", spec=np.stack(spec), profiles=np.stack(profiles)
    )


def waves(n):
    m = {}
    with fits.open("raw/j0219_" + str(n) + ".fits") as f:
        h = f[0].header
        assert h["SPECSYS"] == "TOPOCENT" and f[1].header["TUNIT1"] == "nm"
        d = f[1].data[0]
        for det in (1, 2, 3):
            for order in range(2, 8):
                k = (d["ORDER"] == order) & (d["DETEC"] == det)
                a = d["XPOS"][k].argsort()
                assert np.array_equal(d["XPOS"][k][a], np.arange(1, 2049))
                m[det, order] = d["WAVE"][k][a].astype(float)
    return (
        m,
        dict(
            dp_id=json.loads(Path(f"queries/j0219_{n}.json").read_text())["url"].rsplit("/", 1)[1],
            idp_snr=h["SNR"],
            n_exp=sum(k.startswith("PROV") for k in h),
        ),
    )


def main(partial=False):
    base = "scratch" if partial else "input"
    dest = "scratch" if partial else "results"
    rows = read(base + "/j0219_traces.csv")
    spec = np.load(base + "/j0219_spectra.npz")["spec"]
    assert len(rows) == len(spec)
    grid = {n: waves(n) for n in NIGHTS}
    sky = Sky("k")
    results = []
    nights = []
    pairs = []
    stack = defaultdict(list)
    for row, item in zip(rows, spec):
        n = int(row["mjd"])
        c = int(row["chip"])
        o = int(row["order"])
        w = grid[n][0][c, o]
        r1, r2, width = [float(row[k]) for k in ["ratio1", "ratio2", "sep_arcsec"]]
        ok = min(r1, r2) > 0.01 and abs(width - SEP) < 0.4 and min(r1, r2) > 3.0 * float(row["rms"])
        for host, q in zip("AB", item):
            y, e, good, y0, y1 = q.astype(float)
            s = np.median(y[good > 0] / e[good > 0])
            log = dict(
                mjd=n, chip=c, order=o, host=host, signal_noise=s, usable_trace=bool(ok), lock=False
            )
            results.append(log)
            if not ok or w[-1] > sky.a[-1, 0] - 0.4:
                continue
            ob = pixels(y, e, good == 0)
            if ob is None:
                continue
            flux, err, valid, snr = ob
            a = fit_tau(w, flux, err, valid, sky, width=2.45, air=float(row["air"]), inflate=0.045)
            if a is None:
                continue
            b, se, wv, T, dv, rms = a
            passed = snr > 3.0 and rms < 0.28 and abs(b[0]) < 8.0 and se[0] < 0.90
            log.update(
                rms=rms, zero=b[0], slope=b[1], width=b[-1], zerr=se[0], snr=snr, lock=bool(passed)
            )
            if not passed:
                continue
            xx = C * np.log(wv) + C * np.log1p(float(row["bary_kms"]) / C)
            stack[o, c, host].append((n, xx, flux, err, valid, T, dv))
    save(dest + "/j0219_calibration.csv", results)
    for (o, c, h), blocks in sorted(stack.items()):
        vel = np.arange(
            np.floor(min(q[1][0] for q in blocks)), np.ceil(max(q[1][-1] for q in blocks))
        )
        for name, cut, blur in [("base", 0.80, 5.0), ("mask", 0.92, 5.0), ("blur", 0.80, 8.0)]:
            cc = {}
            for n, xx, f, e, valid, T, dv in blocks:
                trans = T.clip(0.3)
                f = f / trans
                e = np.hypot(e / trans, 0.025 + 0.15 * (1.0 - T))
                wt = (
                    valid
                    & (T > cut)
                    & (abs(dv) < 0.085)
                    & (abs(f - 1.0) < np.maximum(0.65, 5.0 * e))
                ) / e ** 2
                sample = lambda a: np.interp(vel, xx, a, left=0.0, right=0.0)
                v = coadd([(sample(wt * f), sample(wt))], blur, 60.0)
                if v is not None:
                    cc[n] = v
            for i, j in combinations(sorted(cc), 2):
                v = peak(cc[i], cc[j], reach=15)
                if v:
                    pairs.append(dict(order=o, chip=c, host=h, start=i, end=j, mode=name, **v))
    save(
        dest + "/j0219_pairs.csv",
        pairs,
        "order chip host start end mode v r pixels curvature".split(),
    )
    for n in sorted(set(int(r["mjd"]) for r in rows)):
        rr = [r for r in rows if int(r["mjd"]) == n]
        stat = dict(
            mjd=n,
            date=rr[0]["date"],
            bjd_tdb=rr[0]["bjd_tdb"],
            pa=rr[0]["pa"],
            n_segments=len(rr),
            **grid[n][1],
        )
        for k in [
            "throw_px",
            "separation_px",
            "sep_arcsec",
            "ratio1",
            "ratio2",
            "rms",
            "trace_rms",
        ]:
            stat[k] = np.median([float(r[k]) for r in rr])
        for h in "AB":
            zz = [r for r in results if r["mjd"] == n and r["host"] == h]
            passed = [r for r in zz if r["lock"]]
            stat["sn_" + h] = np.median([r["signal_noise"] for r in zz])
            stat["good_" + h] = sum(r["usable_trace"] for r in zz)
            stat["locked_" + h] = len(passed)
            stat["precision_" + h] = np.median([r["zerr"] for r in passed]) if passed else ""
        print(stat, flush=True)
        nights.append(stat)
    save(dest + "/j0219_nights.csv", nights)
    if partial:
        return
    assert len(nights) == 3
    t = Time([float(r["bjd_tdb"]) for r in nights], format="jd", scale="tdb").tcb.jd - JD
    out = []
    for r in read("input/joint_shapes.csv"):
        if r["source_id"] != SID:
            continue
        a = np.array([float(r[k]) for k in "AFBG"])
        v, K = projected(a, t, *[float(r[k]) for k in ["grid_day", "ecc", "phase", "parallax_mas"]])
        out.append(
            dict(
                source_id=SID,
                period_d=r["grid_day"],
                window=r["window"],
                a_mas=r["axis_mas"],
                mass_mj=r["dark_mj"],
                K_kms=K,
                baseline_d=np.ptp(t),
                span_ms=np.ptp(v) * 1000.0,
                delta2_ms=1000.0 * (v[1] - v[0]),
                delta3_ms=1000.0 * (v[2] - v[0]),
            )
        )
    save(dest + "/j0219_test.csv", out)


if __name__ == "__main__":
    if "--extract" in sys.argv:
        extract("--partial" in sys.argv)
    main("--partial" in sys.argv)
