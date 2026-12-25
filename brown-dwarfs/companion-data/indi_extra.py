"""Summarize dated NACO measurements outside the published Ba/Bb selection.

Determine image quality using profiles and dither agreement without comparing
the measurement to a predicted companion orbit. Published dates serve as checks.
"""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from indi_plate import angle, coefficients, detector, pilot_data, rotation, terms, time_arrays
from indi_timing import coordinates
from inventory import read, save


def direction(q):
    return np.array([np.sin(np.deg2rad(q)), np.cos(np.deg2rad(q))])


def acceptable(q, k):
    return str(q.get(k)) == "True"


def location(r, psf, reg, plate, v, d):
    # Positions from the direct registration and the parametric fit are related
    # estimates of the same pair. Never give them separate weights.
    if not (reg.get("dx") and psf.get("dx")):
        return {}
    a = detector(r, reg)
    b = detector(r, psf)
    g = detector(r, psf, "gauss_")
    z = float(plate["scale_dr3"])
    theta = float(plate["north_dr3"])

    def sol(vector, s=z, t=theta, color=1.0):
        return v @ (s * rotation(t) @ vector) - d * color

    standard = sol(a)
    moffat = sol(b)
    gaussian = sol(g)
    dr4 = sol(a, float(plate["scale_dr4"]), float(plate["north_dr4"]))
    raw = sol(a, 13.26, 0.0)
    result = {}
    for key, y in [
        ("", standard),
        ("core_", moffat),
        ("gauss_", gaussian),
        ("dr4_", dr4),
        ("flat_", raw),
        ("no_colour_", standard + d),
    ]:
        result[key + "east"] = y[0]
        result[key + "north"] = y[1]
    result.update(
        rho=np.linalg.norm(standard),
        pa=angle(standard),
        scatter_mas=max(
            0.6,
            z
            * max(
                float(reg["formal"]),
                float(reg["reverse_diff"]) * 0.5,
                0.4 * float(reg["profile_diff"]),
            ),
        ),
        sky_x=psf["center_x"],
        sky_y=psf["center_y"],
    )
    return result


def rows(meta, profiles, reg, plates):
    mid, _, _, vel = time_arrays(meta)
    grid = coefficients()
    entries = []
    fallback = dict(scale_dr3=13.26, north_dr3=0.0, scale_dr4=13.26, north_dr4=0.0)
    for i, r in enumerate(meta):
        k = r["key"]
        p = profiles[k]
        g = reg[k]
        plate = plates.get(r["date"], {})
        valid = acceptable(plate, "usable")
        v, d = terms(r, vel[i], grid)
        q = dict(
            date=r["date"],
            key=k,
            band=r["band"],
            product=r["product"],
            published=acceptable(r, "control"),
            mjd=mid[i],
            seconds=r["seconds"],
            program=r["program"],
            calibrated=valid,
            dcr_e=d[0],
            dcr_n=d[1],
            peak_sn=p.get("sn"),
            profile_ok=acceptable(p, "included"),
            shift_ok=acceptable(g, "accepted"),
            shift_reason=g["reason"],
            offset_x=r["offset_x"],
            offset_y=r["offset_y"],
        )
        q.update(location(r, p, g, plate if valid else fallback, v, d))
        # Precision comes from consistency at different detector offsets. The
        # direct and reverse registrations must both pass the predeclared cuts.
        q["usable"] = bool(q["shift_ok"] and "rho" in q and r["band"] == "J")
        entries.append(q)
    return entries


def vectors(rows, tag=""):
    return np.array([[r[tag + "east"], r[tag + "north"]] for r in rows])


def length(z):
    return np.linalg.norm(z, axis=-1)


def select(data):
    for r in data:
        r["keep"] = False
    chosen = [r for r in data if r["usable"]]
    if not chosen:
        return []
    z = vectors(chosen)
    sep = length(z - np.median(z, axis=0))
    bound = max(6.0, 3.5 * np.median(sep))
    for r, s in zip(chosen, sep):
        r["keep"] = bool(s <= bound)
    return [r for r in chosen if r["keep"]]


def dither_count(rows):
    kept = []
    for r in rows:
        a = np.array([float(r["offset_x"]), float(r["offset_y"])])
        if all(length(a - b) > 18.0 for b in kept):
            kept.append(a)
    return len(kept)


def summarize(data, plates, log):
    start = data[0]
    name = start["date"]
    plate = plates.get(name, {})
    calibrated = start["calibrated"]
    use = select(data)
    ctrl = start["published"]
    n = len(use)
    offsets = dither_count(use)
    q = dict(
        date=name,
        band=start["band"],
        program=start["program"],
        n_raw=len(data),
        n_shift=sum(r["shift_ok"] for r in data),
        n_keep=n,
        n_dither=offsets,
        control=ctrl,
        calibrated=calibrated,
        quality=False,
        adopt=False,
        reason="",
        files="|".join(r["product"] for r in use),
        standards=plate.get("products", "") if calibrated else "",
    )
    bad = []
    if n < 3:
        bad.append("fewer than 3 pairs")
    if offsets < 2:
        bad.append("few dithers")
    if start["band"] != "J":
        bad.append("check filter")
    if n:
        t = np.array([r["mjd"] for r in use])
        exposure = np.array([float(r["seconds"]) for r in use]) / 86400.0
        t1 = np.min(t - 0.5 * exposure)
        t2 = np.max(t + 0.5 * exposure)
        # Keep a single epoch. All image estimates use the same exposures.
        z = vectors(use)
        center = np.median(z, axis=0)
        rho = length(center)
        pa = angle(center)
        spread = np.median(length(z - center))
        widths = 1.4826 * np.median(abs(z - center), axis=0)
        split = (
            length(np.median(z[: n // 2], axis=0) - np.median(z[n // 2 :], axis=0))
            if n > 1
            else 0.0
        )
        core_shift = length(np.median(vectors(use, "core_"), axis=0) - center)
        gauss_shift = length(np.median(vectors(use, "gauss_"), axis=0) - center)
        drift = length(np.median(vectors(use, "dr4_"), axis=0) - center)
        error = np.median([r["scatter_mas"] for r in use])
        # 1.5 mas floor allows detector distortion, colour uncertainty and
        # differential PSF errors. No reduction of systematic terms with n.
        centroid = max(
            1.5,
            1.253 * max(max(widths), error) / np.sqrt(n),
            0.5 * split,
            core_shift,
            0.5 * gauss_shift,
        )
        if spread > 4.0:
            bad.append("frame scatter")
        if split > 8.0:
            bad.append("split difference")
        if core_shift > 3.0 or gauss_shift > 5.0:
            bad.append("profile disagreement")
        if centroid > 5.0:
            bad.append("centroid error")
        if t2 - t1 > 0.125:
            bad.append("time span")
        # Diagnostic positions without an external plate have much larger errors.
        scale = float(plate["scale_dr3"]) if calibrated else 13.26
        north = float(plate["north_dr3"]) if calibrated else 0.0
        sf = float(plate["sigma_scale"]) / scale if calibrated else 0.003
        angle_error = float(plate["sigma_north"]) if calibrated else 0.35
        sr = np.hypot(centroid, rho * sf)
        st = np.hypot(centroid, rho * np.deg2rad(angle_error))
        s, c = center / rho
        q.update(
            mjd=np.mean(t),
            width_d=t2 - t1,
            east=center[0],
            north=center[1],
            sep=rho,
            pa=pa,
            centroid=centroid,
            sigma_r=sr,
            sigma_t=st,
            sigma_pa=np.rad2deg(st / rho),
            se=np.hypot(sr * s, st * c),
            sn=np.hypot(sr * c, st * s),
            cov=(sr ** 2 - st ** 2) * s * c,
            scale=scale,
            north_zero=north,
            scatter=spread,
            split=split,
            core_shift=core_shift,
            gaussian_shift=gauss_shift,
            dr4_shift=drift,
            average_error=error,
        )
        for tag in ["core_", "gauss_", "dr4_", "flat_", "no_colour_"]:
            dx, dy = np.median(vectors(use, tag), axis=0)
            q[tag + "east"] = dx
            q[tag + "north"] = dy
        if ctrl:
            z = log[name]
            u = direction(float(z["pa_deg"]))
            obs = float(z["sep_mas"]) * u
            diff = center - obs
            q.update(
                check_east=diff[0],
                check_north=diff[1],
                check_distance=length(diff),
                check_radial=diff @ u,
                check_transverse=diff @ np.array([u[1], -u[0]]),
                check_without_colour=length(np.median(vectors(use, "no_colour_"), axis=0) - obs),
            )
    q["quality"] = not bad
    q["adopt"] = q["quality"] and calibrated and not ctrl
    if ctrl:
        bad.append("published control")
    if not calibrated:
        bad.append("no same-day J plate")
    q["reason"] = " | ".join(bad)
    return q


def run(pilot=False):
    folder = Path("scratch" if pilot else "results")
    log = {r["date"]: r for r in read("results/indi_naco_log.csv")}
    if pilot:
        meta, profiles, reg = pilot_data(False)
    else:
        meta = read("input/indi_detector.csv")
        profiles = {r["key"]: r for r in read("results/indi_psf.csv")}
        reg = {r["key"]: r for r in read("results/indi_registration.csv")}
    path = folder / "indi_plates.csv"
    assert pilot or path.is_file()
    plates = {r["date"]: r for r in read(path)} if path.exists() else {}
    frames = rows(meta, profiles, reg, plates)
    days = defaultdict(list)
    for r in frames:
        days[r["date"], r["band"]].append(r)
    epochs = [summarize(f, plates, log) for f in days.values()]
    z = coordinates([r["mjd"] for r in epochs if r["n_keep"]])
    for a, t in zip([r for r in epochs if r["n_keep"]], z):
        a["year"] = t
    save(folder / "indi_exposures.csv", frames)
    save(folder / "indi_extra.csv", epochs)
    for r in epochs:
        print(
            r["date"],
            r["n_raw"],
            r["n_keep"],
            r["calibrated"],
            r["quality"],
            *[round(r.get(k, 0.0), 2) for k in ["sep", "pa", "centroid", "check_distance"]],
            r["reason"]
        )
    print("Extra nights", sum(r["adopt"] for r in epochs), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    run(p.parse_args().pilot)
