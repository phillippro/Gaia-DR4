"""Reduce resolved FORS2 image groups to one colour-insensitive coordinate per night.

Only the projection orthogonal to the zenith is used in the orbit fit. The
two reported apparent coordinates diagnose colour shifts and PSF choices.
"""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from indi_timing import coordinates
from inventory import read, save


def offsets(z):
    groups = []
    for row in z:
        pt = np.array([float(row[k]) for k in ("x", "y")])
        if all(np.linalg.norm(pt - x) > 25.0 for x in groups):
            groups.append(pt)
    return len(groups)


def coeff(v):
    return np.array([np.sin(v), np.cos(v)])


def summary(name, images, frames, log):
    valid = [r for r in images if r["use"] == "True"]
    for r in images:
        r["keep"] = False

    def vectors(rows, tag=""):
        return np.array([[float(r[tag + "east"]), float(r[tag + "north"])] for r in rows])

    if valid:
        z = vectors(valid)
        d = np.linalg.norm(z - np.median(z, axis=0), axis=1)
        for s, r in zip(d, valid):
            r["keep"] = s <= max(17.0, 3.5 * np.median(d))
    chosen = [r for r in valid if r["keep"]]
    n = len(chosen)
    meta = [frames[r["key"]] for r in chosen]
    m = offsets(meta)
    out = dict(
        date=name,
        n_raw=len(images),
        n_quality=len(valid),
        n_keep=n,
        dithers=m,
        published_naco=name in log,
        products="|".join(r["product"] for r in chosen),
        accepted=False,
        reason="",
    )
    bad = []
    if n < 4:
        bad.append("fewer than four consistent fits")
    if m < 3:
        bad.append("few dithers")
    if n:
        mjd = np.array([float(r["mjd"]) for r in chosen])
        sec = np.array([float(r["sec"]) for r in meta])
        width = np.ptp(np.r_[mjd - sec / 172800.0, mjd + sec / 172800.0])
        eta = np.unwrap(np.deg2rad([float(r["zenith_pa"]) for r in chosen]))
        zero = np.mean(eta)
        z = coeff(zero)
        u = coeff(zero + np.pi / 2)
        vec = vectors(chosen)
        centre = np.median(vec, axis=0)
        d = vec - centre
        scatter = np.median(np.linalg.norm(d, axis=1))
        mad = 1.4826 * np.median(abs(d), axis=0)
        split = (
            np.linalg.norm(np.median(vec[: n // 2], axis=0) - np.median(vec[n // 2 :], axis=0))
            if n >= 2
            else 0.0
        )
        fixed = np.median(vectors(chosen, "fixed_"), axis=0)
        wing = np.median(vectors(chosen, "wing_"), axis=0)
        ratio_shift = np.linalg.norm(fixed - centre)
        wing_shift = np.linalg.norm(wing - centre)
        stat = np.median([float(r["formal"]) for r in chosen])
        plate = max(float(r["plate_se"]) for r in chosen)
        # A 30 mas trial displacement toward the zenith leaks at most this
        # amount into the perpendicular if evaluated at a different time.
        leakage = 30.0 * np.max(abs(np.sin(eta - zero)))
        centroid = max(
            3.0, 1.253 * max(mad.max(), stat) / np.sqrt(n), ratio_shift, wing_shift, split / 2.0
        )
        sigma = np.sqrt(centroid ** 2 + plate ** 2 + leakage ** 2)
        if scatter > 12.0:
            bad.append("per-exposure dispersion")
        if split > 20.0:
            bad.append("half-sample offset")
        if max(ratio_shift, wing_shift) > 8.0:
            bad.append("profile dependence")
        if sigma > 11.0:
            bad.append("poor precision")
        if width > 0.09:
            bad.append("time span")
        out.update(
            mjd=mjd.mean(),
            width_d=width,
            altitude=np.mean([float(r["altitude"]) for r in meta]),
            zenith_pa=np.rad2deg(zero),
            axis_pa=np.rad2deg(zero + np.pi / 2.0) % 360.0,
            u=u[0],
            v=u[1],
            east=centre[0],
            north=centre[1],
            sep=np.linalg.norm(centre),
            pa=np.rad2deg(np.arctan2(*centre)) % 360.0,
            projected=centre @ u,
            zenith=centre @ z,
            uncertainty=sigma,
            fixed_proj=fixed @ u,
            wing_proj=wing @ u,
            scatter=scatter,
            split=split,
            formal=stat,
            ratio_shift=ratio_shift,
            wing_shift=wing_shift,
            plate_error=plate,
            leakage=leakage,
            centroid=centroid,
            median_ratio=np.median([float(r["contrast"]) for r in chosen]),
        )
    out["reason"] = " | ".join(bad)
    out["accepted"] = not bad
    return out


def run(pilot):
    dest = Path("scratch" if pilot else "results")
    meta = Path("scratch" if pilot else "input")
    frames = {r["key"]: r for r in read(meta / "fors_frames.csv")}
    log = {r["date"] for r in read("input/indi_log.csv")}
    days = defaultdict(list)
    data = read(dest / "fors_pair.csv")
    for r in data:
        days[r["date"]].append(r)
    out = [summary(k, vals, frames, log) for k, vals in days.items()]
    use = [r for r in out if r["n_keep"]]
    for x, t in zip(use, coordinates([r["mjd"] for r in use])):
        x["year"] = t
    for r in out:
        print(
            r["date"],
            r["n_keep"],
            r["accepted"],
            np.round(
                [r.get(k, -1.0) for k in ["sep", "axis_pa", "projected", "uncertainty", "split"]], 2
            ),
            r["reason"],
        )
    save(
        dest / "fors_acceptance.csv",
        [dict(key=r["key"], date=r["date"], quality=r["use"], retained=r["keep"]) for r in data],
    )
    save(dest / "fors_epochs.csv", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    run(p.parse_args().pilot)
