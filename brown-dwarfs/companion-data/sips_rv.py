"""Conditional Doppler checks on spatially separated SIPS detector profiles."""
import json
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from astropy.time import Time

from atmosphere import C, Sky, fit_tau, pixels
from gj_joint import gaia_peak
from inventory import read, save
from lcr_rv import coadd, peak
from orbits import JD, projected


def entries(prefix):
    data = {r["key"]: r for r in read("input/cr_pairs.csv") if r["system"] == "sips"}
    wave = np.load("input/cr_pairs.npz")["wave"]
    idp = {
        (d["key"], d["order"], d["chip"]): w for d, w in zip(read("input/cr_segments.csv"), wave)
    }
    root = "scratch/" if prefix == "scratch/" else "input/"
    rows = read(root + "sips_raw.csv")
    cube = np.load(root + "sips_raw.npz")["spec"]
    assert len(rows) == len(cube)
    return data, idp, rows, cube


def calibrate(prefix, quick=False):
    Path("scratch/sips_cache").mkdir(parents=True, exist_ok=True)
    meta, idp, rows, cube = entries(prefix)
    sky = Sky("k")
    logs = []
    data = []
    for i, (r, raw) in enumerate(zip(rows, cube)):
        tag = r["key"]
        d = meta[tag]
        if r["resolved"] not in ("1.0", "1", "True"):
            continue
        w = idp[tag, r["order"], r["chip"]]
        if w[0] < sky.a[0, 0] + 0.3 or w[-1] > sky.a[-1, 0] - 0.3 or np.min(np.diff(w)) <= 0:
            continue
        for j, name in enumerate(["main", "aperture", "narrow"]):
            if j and quick:
                break
            cache = Path("scratch/sips_cache") / (
                "_".join([tag, r["pair"], r["nod"], r["order"], r["chip"], r["profile"], name])
                + ".npz"
            )
            if not cache.exists():
                y, e, g = raw[j].astype(float)
                px = pixels(y, e, g < 0.5)
                if px is None:
                    continue
                f, s, ok, snr = px
                z = fit_tau(w, f, s, ok, sky, width=1.55, air=float(d["airmass"]), inflate=0.045)
                if z is None:
                    continue
                b, se, wv, T, dv, rms = z
                passed = snr > 3 and rms < 0.25 and abs(b[0]) < 5.5 and se[0] < 0.75
                log = dict(
                    **r,
                    mode=name,
                    snr=snr,
                    rms=rms,
                    zero=b[0],
                    slope=b[1],
                    curve=b[2],
                    zerr=se[0],
                    passed=int(passed)
                )
                xx = C * np.log(wv) + C * np.log1p(float(d["bary_kms"]) / C)
                np.savez(
                    cache, log=json.dumps(log, default=float), spec=np.stack([xx, f, s, ok, T, dv])
                )
            with np.load(cache) as file:
                log = json.loads(str(file["log"]))
                logs.append(log)
                if log["passed"]:
                    data.append((log, file["spec"]))
        if i % 24 == 0:
            print("calibration", i, len(data), flush=True)
    save(prefix + "sips_calibration.csv", logs)
    return meta, data


def sample(meta, data):
    vals = []
    for var, tag, blur, cut, nod in [
        ("main", "main", 4.5, 0.80, None),
        ("mask", "main", 4.5, 0.92, None),
        ("smooth", "main", 7.0, 0.8, None),
        ("nod A", "main", 4.5, 0.80, "A"),
        ("nod B", "main", 4.5, 0.80, "B"),
        ("narrow", "narrow", 4.5, 0.8, None),
        ("aperture", "aperture", 4.5, 0.8, None),
    ]:
        selected = defaultdict(list)
        for r, a in data:
            if r["mode"] == tag and (not nod or r["nod"] == nod):
                selected[r["order"], r["chip"]].append((r, a))
        for (order, chip), group in sorted(selected.items()):
            grid = np.arange(
                np.floor(min(a[0, 0] for r, a in group)),
                np.ceil(max(a[0, -1] for r, a in group)),
                1.0,
            )
            stacks = defaultdict(list)
            for row, (xx, y, e, valid, T, dv) in group:
                trans = T.clip(0.3)
                flux = y / trans
                err = np.hypot(e / trans, 0.02 + 0.15 * (1.0 - T))
                good = (
                    (valid > 0)
                    & (T > cut)
                    & (abs(dv) < 0.08)
                    & (abs(flux - 1.0) < np.maximum(0.65, 5.0 * err))
                )
                if good.sum() < 250:
                    continue
                wt = good / err ** 2
                interp = lambda u: np.interp(grid, xx, u, left=0.0, right=0.0)
                stacks[row["key"], row["profile"]].append((interp(flux * wt), interp(wt)))
            spectra = {k: coadd(u, blur, 60.0) for k, u in stacks.items()}
            for (t, a), (u, b) in combinations(sorted(spectra), 2):
                if t != u and a != b:
                    continue
                if spectra[t, a] is None or spectra[u, b] is None:
                    continue
                val = peak(spectra[t, a], spectra[u, b], reach=13)
                if val:
                    vals.append(
                        dict(
                            variant=var,
                            order=order,
                            chip=chip,
                            which="fainter minus brighter" if a != b else a,
                            start=t,
                            end=u,
                            date1=meta[t]["date"],
                            date2=meta[u]["date"],
                            **val
                        )
                    )
    return vals


def aggregate(meta, out, prefix):
    info = []
    for tag in meta:
        z = [
            r
            for r in out
            if r["variant"] == "main"
            and r["which"] == "fainter minus brighter"
            and r["start"] == tag
        ]
        info.append(
            dict(
                product=tag,
                geometric=meta[tag]["mode"] == "SKY",
                date=meta[tag]["date"],
                useful=sum(r["r"] > 0.4 for r in z),
                n=len(z),
            )
        )
    save(prefix + "sips_coverage.csv", info)
    groups = defaultdict(list)
    for v in out:
        if v["r"] > 0.40:
            groups[v["start"], v["end"], v["variant"], v["which"]].append(v)
    summary = []
    for (t, u, var, key), group in groups.items():
        vv = np.array([g["v"] for g in group])
        orders = sorted(set(g["order"] for g in group))
        by = np.array([np.median([g["v"] for g in group if g["order"] == k]) for k in orders])
        se = np.std(by, ddof=1) / np.sqrt(len(by)) if len(by) > 1 else None
        summary.append(
            dict(
                variant=var,
                which=key,
                start=t,
                end=u,
                bjd1=meta[t]["bjd_tdb"],
                bjd2=meta[u]["bjd_tdb"],
                n=len(group),
                norder=len(by),
                order_se=se,
                median=np.median(vv),
                order_mean=np.mean(by),
                scatter=np.std(vv),
                mad=1.4826 * np.median(abs(vv - np.median(vv))),
                r=np.median([r["r"] for r in group]),
            )
        )
    save(prefix + "sips_summary.csv", summary)
    checks = []
    for z in summary:
        if z["variant"] != "main" or z["n"] < 5 or z["norder"] < 3:
            continue
        if z["start"] == z["end"]:
            continue
        rel = [
            x
            for x in summary
            if x["start"] == z["start"]
            and x["end"] == z["end"]
            and x["which"] == z["which"]
            and x["n"] >= 4
        ]
        for w in [z["which"]]:
            src = meta[z["start"]]["source1" if w == "primary" else "source2"]
            orbit = gaia_peak(src)
            p, e, ph, plx = [float(orbit[k]) for k in ["grid_day", "ecc", "phase", "parallax_mas"]]
            c = np.array([float(orbit[k]) for k in "AFBG"])
            tt = (
                Time(
                    np.array([float(z["bjd1"]), float(z["bjd2"])]), format="jd", scale="tdb"
                ).tcb.jd
                - JD
            )
            syn, K = projected(c, tt, p, e, ph, plx)
            v = z["median"]
            vmin = min(r["median"] for r in rel)
            vmax = max(r["median"] for r in rel)
            err = max(0.5, float(z["order_se"]), 0.5 * (vmax - vmin))
            for floor in [0.5, 1.0, 2.0]:
                scale = max(floor, err)
                cost = ((abs(v) - abs(np.diff(syn)[0])) ** 2 - v * v) / scale ** 2
                checks.append(
                    dict(
                        **z,
                        source_id=src,
                        variants=len(rel),
                        vmin=vmin,
                        vmax=vmax,
                        noise_floor=floor,
                        se_adopted=scale,
                        period=p,
                        K=K,
                        predicted_abs_change=abs(np.diff(syn)[0]),
                        best_cost=cost
                    )
                )
    save(prefix + "sips_test.csv", checks)
    for z in summary:
        if z["variant"] == "main":
            print(
                z["start"],
                z["end"],
                z["which"],
                z["n"],
                z["norder"],
                *[round(z[k], 3) for k in ["median", "scatter", "r"]]
            )


def main():
    import sys

    dest = "scratch/" if "--partial" in sys.argv else "results/"
    meta, data = calibrate(dest, "--quick" in sys.argv)
    out = sample(meta, data)
    save(dest + "sips_orders.csv", out)
    aggregate(meta, out, dest)


if __name__ == "__main__":
    main()
