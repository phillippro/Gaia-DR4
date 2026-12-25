"""NACO plate solution for each date using HD 208372 and HD 208371.

Use the earlier (DR3) and later (DR4) linear Gaia motions separately. This
pair spans 8.9 arcsec. The plate estimates include first-order differential
refraction and annual aberration. No target orbit enters this calibration.
"""
import argparse
import json
from pathlib import Path

import erfa
import numpy as np
from astropy.coordinates import get_body_barycentric_posvel
from astropy.time import Time

from indi_colour import RAD
from indi_detector import CACHE
from inventory import read, save

HD1 = "6558185714035352064"
HD2 = "6558185714034895616"


def catalogues():
    out = {}
    for k, n in [("dr3", 0), ("dr4", 4)]:
        data = {r["source_id"]: r for r in read("raw/ibcal_gaia%d.csv" % n)}
        out[k] = [data[HD1], data[HD2]]
    return out


def unit(ra, de):
    return np.stack([np.cos(ra) * np.cos(de), np.sin(ra) * np.cos(de), np.sin(de)], axis=-1)


def field(catalog, year, pos):
    """Tangent-plane difference in mas. First order in space motion and annual parallax."""
    star = []
    for r in catalog:
        a, d = np.deg2rad([float(r["ra"]), float(r["dec"])])
        n = unit(a, d)
        east = np.array([-np.sin(a), np.cos(a), 0.0])
        north = np.cross(n, east)
        dt = year - float(r["ref_epoch"])
        mu = east * float(r["pmra"]) + north * float(r["pmdec"])
        v = n + (dt[:, None] * mu - pos * float(r["parallax"])) / RAD
        star.append(v / np.linalg.norm(v, axis=1)[:, None])
    a, b = star
    e = np.column_stack([-a[:, 1], a[:, 0], np.zeros(len(a))])
    e /= np.linalg.norm(e, axis=1)[:, None]
    n = np.cross(a, e)
    return RAD * np.column_stack([np.sum((b - a) * q, axis=1) for q in (e, n)])


def angle(x):
    a = np.array(x)
    return np.rad2deg(np.arctan2(a[..., 0], a[..., 1])) % 360.0


def rotation(r):
    a = np.deg2rad(r)
    return np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])


def asnumber(q, k, low, high, default):
    try:
        t = float(q[k])
    except (KeyError, TypeError, ValueError):
        return default
    if low < t < high:
        return t
    return default


def coefficients():
    data = [
        r
        for r in read("results/indi_refraction.csv")
        if r["aperture_pix"] == "2.2" and r["pwv_mm"] == "2.0" and r["transparent_tail"] == "False"
    ]
    data.sort(key=lambda r: float(r["airmass"]))
    return np.array(
        [[float(r[k]) for k in ["airmass", "diff_a_mas", "diff_b_mas"]] for r in data]
    ).T


def terms(r, velocity, col):
    # To first order, aberration gives apparent scale factor (1-v.n/c).
    cal = str(r["standard"]) == "True"
    a, d = np.deg2rad((329.305, -51.0712) if cal else (331.06, -56.79))
    beta = velocity @ unit(a, d)
    mid = (
        float(r["start_pa"])
        + ((float(r["end_pa"]) - float(r["start_pa"]) + 180.0) % 360.0 - 180.0) * 0.5
    )
    direction = np.array([np.sin(np.deg2rad(mid)), np.cos(np.deg2rad(mid))])
    p = asnumber(r, "pressure", 650, 780, 743.0)
    t = asnumber(r, "temperature", -5.0, 30.0, 10.0)
    altitude = asnumber(r, "alt", 12.0, 90.0, float("nan"))
    if not np.isfinite(altitude):
        raise ValueError((r["key"], r["alt"]))
    z = np.deg2rad(90.0 - altitude)
    air = 1.0 / np.cos(z)
    q = np.tan(z)
    ra, rb = erfa.refco(p, t, 0.2, 1.25)
    trans = ra + rb * q * q
    vertical = (ra + 3.0 * rb * q * q) * air ** 2
    v = (np.eye(2) * (1.0 + trans) + np.outer(direction, direction) * (vertical - trans)) / (
        1.0 - beta
    )
    delta = 0.0
    if not cal and r["band"] == "J":
        x, da, db = col
        delta = (np.interp(air, x, da) + np.interp(air, x, db) * q * q) * q
        delta *= p / 743.0 * 283.15 / (273.15 + t)
    return v, delta * direction


def time_arrays(rows):
    mjd = np.array([float(x["mjd"]) + float(x["seconds"]) / 172800.0 for x in rows])
    t = Time(mjd, format="mjd", scale="utc")
    pos, vel = get_body_barycentric_posvel("earth", t)
    return mjd, t.tcb.jyear, pos.xyz.to_value("au").T, vel.xyz.to_value("km/s").T / 299792.458


def detector(r, s, method=""):
    cd = np.array([float(r[k]) for k in ("ee", "en", "ne", "nn")]).reshape(2, 2)
    return cd @ np.array([float(s[method + k]) for k in ("dx", "dy")]) / float(r["pix"])


def robust(x):
    return np.median(x), 1.4826 * np.median(abs(x - np.median(x)))


def standard_images(rows, profiles):
    cat = catalogues()
    mjd, year, pos, vel = time_arrays(rows)
    vectors = {k: field(r, year, pos) for k, r in cat.items()}
    out = []
    for j, r in enumerate(rows):
        s = profiles[r["key"]]
        q = dict(
            key=r["key"],
            date=r["date"],
            product=r["product"],
            mjd=mjd[j],
            use=False,
            gaia3_e=vectors["dr3"][j, 0],
            gaia3_n=vectors["dr3"][j, 1],
            gaia4_e=vectors["dr4"][j, 0],
            gaia4_n=vectors["dr4"][j, 1],
            delta_catalogue=np.linalg.norm(vectors["dr4"][j] - vectors["dr3"][j]),
        )
        if s.get("header_sep"):
            w, _ = terms(r, vel[j], None)
            # Calibration stars share an effective wavelength in this approximation.
            for key in ("dr3", "dr4", "gaussian"):
                model = vectors["dr3" if key == "gaussian" else key][j]
                obs = np.linalg.solve(w, model)
                ins = detector(r, s, "gauss_" if key == "gaussian" else "")
                q["scale_" + key] = np.linalg.norm(obs) / np.linalg.norm(ins)
                q["north_" + key] = (angle(obs) - angle(ins) + 180.0) % 360.0 - 180.0
            q["use"] = (
                str(s["included"]) == "True"
                and abs(q["scale_dr3"] - 13.26) < 0.23
                and abs(q["north_dr3"]) < 2.0
            )
        out.append(q)
    return out


def solutions(data):
    out = []
    for day in sorted(set(r["date"] for r in data)):
        date = [r for r in data if r["date"] == day]
        raw = [r for r in date if r["use"]]
        accepted = []
        if raw:
            sc, mad = robust(np.array([r["scale_dr3"] for r in raw]))
            pa, md = robust(np.array([r["north_dr3"] for r in raw]))
            accepted = [
                r
                for r in raw
                if abs(r["scale_dr3"] - sc) < max(4.0 * mad, 0.017)
                and abs(r["north_dr3"] - pa) < max(4.0 * md, 0.08)
            ]
        q = dict(
            date=day,
            n_raw=len(date),
            n_pass=len(raw),
            n=len(accepted),
            usable=False,
            keys="|".join(r["key"] for r in accepted),
            products="|".join(r["product"] for r in accepted),
        )
        for r in date:
            r["retained"] = r in accepted
        if accepted:
            q["mjd"] = np.mean([r["mjd"] for r in accepted])
            for k in (
                "scale_dr3",
                "north_dr3",
                "scale_dr4",
                "north_dr4",
                "scale_gaussian",
                "north_gaussian",
            ):
                a = np.array([r[k] for r in accepted])
                q[k], q["mad_" + k] = robust(a)
            u = np.sqrt(len(accepted))
            q["sigma_scale"] = max(
                0.004,
                1.253 * q["mad_scale_dr3"] / u,
                abs(q["scale_dr4"] - q["scale_dr3"]),
                abs(q["scale_gaussian"] - q["scale_dr3"]),
            )
            q["sigma_north"] = max(
                0.02,
                1.253 * q["mad_north_dr3"] / u,
                abs(q["north_dr4"] - q["north_dr3"]),
                abs(q["north_gaussian"] - q["north_dr3"]),
            )
            q["usable"] = (
                len(accepted) >= 2 and q["sigma_scale"] < 0.035 and q["sigma_north"] < 0.20
            )
        out.append(q)
    return out


def pilot_data(cal):
    meta = []
    psf = []
    reg = []
    for p in sorted(CACHE.glob(("ibstd_" if cal else "ib_") + "*.fitsum")):
        path = p.with_suffix(".regsum")
        if not cal and not path.exists():
            continue
        meta += json.loads(p.with_suffix(".json").read_text())["entries"]
        psf += json.loads(p.read_text())["fit"]
        if not cal:
            reg += json.loads(path.read_text())["rows"]
    return meta, {r["key"]: r for r in psf}, {r["key"]: r for r in reg}


def run(pilot):
    if pilot:
        rows, psf, _ = pilot_data(True)
    else:
        rows = read("input/indi_calibrator.csv")
        psf = {r["key"]: r for r in read("results/indi_psf.csv")}
    folder = Path("scratch" if pilot else "results")
    if not rows:
        return
    images = standard_images(rows, psf)
    fit = solutions(images)
    save(folder / "indi_plate_frames.csv", images)
    save(folder / "indi_plates.csv", fit)
    print(len(rows), len(fit), sum(r["usable"] for r in fit), flush=True)
    for r in fit:
        print(
            r["date"],
            r["n"],
            round(r.get("scale_dr3", 0.0), 6),
            round(r.get("north_dr3", 0.0), 4),
            r["usable"],
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    run(p.parse_args().pilot)
