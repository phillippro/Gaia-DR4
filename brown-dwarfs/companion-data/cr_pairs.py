"""CRIRES+ extractions near two close pairs. Source attribution is unresolved.

The pipeline IDP has one extracted spectrum per date/setting. A change in
that spectrum cannot automatically be assigned to the fainter component.
Compare only like settings, using independent wavelength control per chip.
"""
import json
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time

from atmosphere import C, Sky, fit_tau, pixels
from inventory import read, save, sha
from lcr_rv import coadd, peak
from queries import catalog
from spectra import PARANAL


def setup(s):
    return s.split("_")[1]


def extract():
    cat = catalog()
    out = []
    idx = []
    data = []
    for name, sid1, sid2 in [
        ("sips", "6450595924277607040", "6450595924275742848"),
        ("delorme", "4914632365579875200", "4914632365579874432"),
    ]:
        paths = sorted(Path("scratch").glob(name + "_*.fits"))
        d1, d2 = cat[sid1], cat[sid2]
        sep = (float(d2["ra"]) - float(d1["ra"])) * np.cos(np.radians(float(d1["dec"]))) * 3600.0
        north = (float(d2["dec"]) - float(d1["dec"])) * 3600.0
        angle = np.rad2deg(np.arctan2(sep, north)) % 360.0
        for path in paths:
            with fits.open(path) as f:
                h = f[0].header
                assert h["SPECSYS"] == "TOPOCENT" and f[1].header["TUNIT1"] == "nm"
                d = f[1].data[0]
                for order in np.unique(d["ORDER"]):
                    for det in [1, 2, 3]:
                        ix = (d["ORDER"] == order) & (d["DETEC"] == det)
                        if not ix.any():
                            continue
                        a = np.array(
                            [d[k][ix] for k in ["WAVE", "FLUX", "ERR", "QUAL", "XPOS"]], float
                        )
                        a = a[:, np.argsort(a[-1])]
                        assert 1000 <= a.shape[1] <= 2048
                        idx.append(
                            dict(key=path.stem, order=int(order), chip=det, count=a.shape[1])
                        )
                        data.append(np.pad(a[:4], ((0, 0), (0, 2048 - a.shape[1]))))
                pos = SkyCoord(h["RA"] * u.deg, h["DEC"] * u.deg)
                t = Time(
                    0.5 * (h["MJD-OBS"] + h["MJD-END"]), format="mjd", scale="utc", location=PARANAL
                )
                b = pos.radial_velocity_correction(obstime=t).to_value("km/s")
                bjd = (t.tdb + t.light_travel_time(pos)).jd
                m = h.get("ESO INS1 DROT MODE")
                pa = h.get("ESO INS1 DROT POSANG")
                q = json.loads(Path("queries/" + path.stem + ".json").read_text())
                out.append(
                    dict(
                        key=path.stem,
                        system=name,
                        setup=setup(path.stem),
                        date=t.isot[:10],
                        bjd_tdb=bjd,
                        source1=sid1,
                        source2=sid2,
                        target=h["OBJECT"],
                        ob=h.get("ESO OBS NAME"),
                        program=h.get("ESO OBS PROG ID"),
                        airmass=0.5 * (h["ESO TEL AIRM START"] + h["ESO TEL AIRM END"]),
                        bary_kms=b,
                        RA=h["RA"],
                        DEC=h["DEC"],
                        mode=m,
                        pa_keyword=pa,
                        parallactic=h.get("ESO TEL PARANG START"),
                        gaia_pa=angle,
                        slit_offset_if_sky=abs(
                            np.hypot(sep, north) * np.sin(np.radians(pa - angle))
                        )
                        if m == "SKY"
                        else "",
                        idp=h["ESO PRO CATG"],
                        width=h.get("ESO INS SLIT1 WID"),
                        dp_id=q["dp_id"],
                        first_raw=h.get("PROV1"),
                        nraw=sum(k.startswith("PROV") for k in h),
                        sha256=sha(path),
                    )
                )
    save("input/cr_pairs.csv", out)
    save("input/cr_segments.csv", idx)
    a = np.array(data)
    np.savez_compressed(
        "input/cr_pairs.npz",
        wave=a[:, 0],
        flux=a[:, 1].astype("f4"),
        err=a[:, 2].astype("f4"),
        mask=a[:, 3].astype("i2"),
    )


def calibrated():
    meta = {r["key"]: r for r in read("input/cr_pairs.csv")}
    orders = read("input/cr_segments.csv")
    a = np.load("input/cr_pairs.npz")
    data = np.stack([a[k] for k in ["wave", "flux", "err", "mask"]], axis=1)
    assert len(data) == len(orders)
    skies = {band: Sky(band) for band in "jky"}
    rows = []
    obs = defaultdict(dict)
    seen = set()
    for r, (w, y, e, m) in zip(orders, data):
        key = r["key"]
        if key not in seen:
            print(key, flush=True)
            seen.add(key)
        row = meta[key]
        w, y, e, m = [v[: int(r["count"])] for v in [w, y, e, m]]
        raw = pixels(y, e, m)
        if raw is None:
            continue
        f, s, ok, sn = raw
        sky = skies[row["setup"][0].lower()]
        if w[0] < sky.a[0, 0] + 0.25 or w[-1] > sky.a[-1, 0] - 0.25 or not np.all(np.diff(w) > 0.0):
            continue
        width = 1.55 if row["system"] == "sips" else 3.0
        q = fit_tau(w, f, s, ok, sky, width=width, air=float(row["airmass"]), inflate=0.045)
        if q is None:
            continue
        params, se, wave, T, dv, rms = q
        keep = se[0] < 0.6 and abs(params[0]) < 6.0 and rms < 0.18 and sn > 4.0
        rows.append(
            dict(
                **r,
                start_nm=w[0],
                end_nm=w[-1],
                snr=sn,
                se=se[0],
                zero=params[0],
                slope=params[1],
                sig=params[5],
                rms=rms,
                passed=bool(keep)
            )
        )
        if not keep:
            continue
        v = C * np.log(wave) + C * np.log1p(float(row["bary_kms"]) / C)
        obs[(row["system"], row["setup"], r["order"], r["chip"])][key] = (v, f, s, ok, T, dv)
    save("results/cr_pair_calibration.csv", rows)
    return meta, obs


def differences(meta, obs):
    out = []
    for (system_name, setting, order, chip), d in obs.items():
        if len(d) < 2:
            continue
        grid = np.arange(min(t[0][0] for t in d.values()), max(t[0][-1] for t in d.values()), 1.0)
        for variant, blur, cut in [
            ("main", 4.5, 0.80),
            ("strict", 4.5, 0.92),
            ("smooth", 7.0, 0.80),
        ]:
            b = {}
            for key, (x, y, s, ok, T, dv) in d.items():
                f = y / np.maximum(T, 0.3)
                e = np.hypot(s / np.maximum(T, 0.3), 0.02 + 0.15 * (1.0 - T))
                use = ok & (T > cut) & (abs(dv) < 0.08) & (abs(f - 1) < np.maximum(5.0 * e, 0.65))
                if use.sum() < 250:
                    continue
                w = use / e ** 2
                op = lambda a: np.interp(grid, x, a, left=0.0, right=0.0)
                z = coadd([(op(f * w), op(w))], blur, 60.0)
                if z is not None:
                    b[key] = z
            for k, l in combinations(sorted(b, key=lambda h: float(meta[h]["bjd_tdb"])), 2):
                q = peak(b[k], b[l], reach=16)
                if not q:
                    continue
                out.append(
                    dict(
                        system=system_name,
                        setup=setting,
                        variant=variant,
                        order=order,
                        chip=chip,
                        first=k,
                        last=l,
                        bjd1=meta[k]["bjd_tdb"],
                        bjd2=meta[l]["bjd_tdb"],
                        **q
                    )
                )
    save("results/cr_pair_edges.csv", out)
    return out


def series(meta, edges):
    sets = defaultdict(list)
    for r in meta.values():
        sets[r["system"], r["setup"]].append(r)
    out = []
    pairs = []
    for (name, setup0), group in sets.items():
        group.sort(key=lambda g: float(g["bjd_tdb"]))
        keys = [r["key"] for r in group]
        for var in ["main", "strict", "smooth"]:
            bypair = defaultdict(list)
            for r in edges:
                if r["variant"] == var and r["first"] in keys and r["r"] > 0.45:
                    bypair[r["first"], r["last"]].append(r)

            def solve(skip=None):
                x = []
                y = []
                for (k, l), rr in bypair.items():
                    vv = np.array([t["v"] for t in rr if t["order"] != skip])
                    if len(vv) < 2:
                        continue
                    q = np.zeros(len(group))
                    q[keys.index(k)] = -1.0
                    q[keys.index(l)] = 1.0
                    x.append(q)
                    y.append(np.median(vv))
                    if skip is None:
                        pairs.append(
                            dict(
                                system=name,
                                setup=setup0,
                                variant=var,
                                first=k,
                                last=l,
                                n_segments=len(vv),
                                median_delta=np.median(vv),
                                mad=1.4826 * np.median(abs(vv - np.median(vv))),
                            )
                        )
                if not x:
                    return None
                x = np.array(x)
                if np.linalg.matrix_rank(x) < len(group) - 1:
                    return None
                v = np.linalg.lstsq(x, y, rcond=None)[0]
                return v, np.std(x @ v - y)

            ans = solve()
            if ans is None:
                continue
            v, scatter = ans
            cuts = [solve(o) for o in sorted({r["order"] for rr in bypair.values() for r in rr})]
            jack = (
                np.stack([s[0] for s in cuts if s is not None])
                if any(s is not None for s in cuts)
                else []
            )
            for i, r in enumerate(group):
                out.append(
                    dict(
                        system=name,
                        setup=setup0,
                        variant=var,
                        product=keys[i],
                        date=r["date"],
                        bjd_tdb=r["bjd_tdb"],
                        relative_kms=v[i],
                        scatter_edges=scatter,
                        order_se=np.sqrt(len(jack) - 1) * np.std(jack[:, i])
                        if len(jack) > 1
                        else "",
                        n_products=len(group),
                        assigned_component="unresolved",
                    )
                )
    save("results/cr_pairs.csv", pairs)
    save("results/cr_series.csv", out)


if __name__ == "__main__":
    import sys

    if "--extract" in sys.argv:
        extract()
    table, observed = calibrated()
    series(table, differences(table, observed))
