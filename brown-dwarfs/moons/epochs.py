"""Gaia DR4 along-scan transits, times in barycentric TCB days from J2010.0."""
import csv

import numpy as np
import pandas as pd

NANOSECONDS = 86_400_000_000_000
YEAR = 365.25
EPOCH = YEAR * 7.5


def flags(x):
    if x not in ("true", "false"):
        raise ValueError(f"Unknown flag {x}")
    return x == "true"


def af(x, boolean=False):
    """Require the published SM + AF1..9 order and discard the sky mapper."""
    if not (x.startswith("(") and x.endswith(")")):
        raise ValueError(f"Unexpected array format {x[:20]}")
    tokens = x[1:-1].split(",")
    if len(tokens) != 10:
        raise ValueError(f"Expected 10 CCD positions, got {len(tokens)}")
    if boolean:
        return np.array([flags(t.strip()) for t in tokens[1:]])
    return np.array(tokens[1:], dtype=float)


def aggregate(r):
    """At most one measurement per transit. Keep multipeak for a separate cut."""
    used = af(r["used_by_agis_al"], True)
    if flags(r["blended"]) or used.sum() < 4:
        return None
    t = af(r["obs_time_tcb"])
    pa = np.deg2rad(af(r["scan_pos_angle"]))
    al = af(r["centroid_pos_al"])
    err = af(r["centroid_pos_error_al"])
    chrom = af(r["colour_factor_al"])
    pf = float(r["parallax_factor_al"])
    corr = float(r["obs_time_bary_corr"])
    if not np.isfinite([pf, corr]).all() or abs(corr) > 600e9 or abs(pf) > 1.1:
        raise ValueError("Invalid parallax factor or time correction")
    ok = used & np.isfinite([t, pa, al, err, chrom]).all(0) & (err > 0) & (t > 0)
    if ok.sum() < 4:
        return None
    if np.ptp(t[ok]) > 55e9:
        raise ValueError("Inconsistent times within transit")
    # Coherent shifts remain. Only reject discrepant CCDs within a visit.
    distance = np.abs(al - np.median(al[ok]))
    keep = ok & (distance <= 5 * np.hypot(err, np.median(err[ok])))
    if keep.sum() < 4:
        return None
    w = err[keep] ** -2
    formal = 1 / np.sqrt(w.sum())
    w /= w.sum()

    def avg(arr):
        return w @ arr[keep]

    return dict(
        day=(avg(t) + corr) / NANOSECONDS,
        y=avg(al),
        u=avg(np.sin(pa)),
        v=avg(np.cos(pa)),
        pf=pf,
        colour=avg(chrom),
        formal=formal,
        sigma=np.hypot(formal, 0.2),
        n=int(keep.sum()),
        rejected=int(ok.sum() - keep.sum()),
        multi=flags(r["multipeak"]),
        transit_id=r["transit_id"],
        source_id=r["source_id"],
        ra0=float(r["ra0"]),
        dec0=float(r["dec0"]),
    )


def read_file(path):
    visits, seen, counts, points, masks = [], set(), {}, {}, {}
    with path.open(newline="") as f:
        for r in csv.DictReader(f, strict=True):
            sid, tid = r["source_id"], r["transit_id"]
            if not sid.isdigit() or not tid.isdigit() or (sid, tid) in seen:
                raise ValueError("Check duplicated transit or invalid source")
            seen.add((sid, tid))
            point = (r["ra0"], r["dec0"], r["solution_id"])
            if points.setdefault(sid, point) != point:
                raise ValueError(f"Multiple reference frames for {sid}")
            counts[sid] = counts.get(sid, 0) + 1
            masks[sid] = masks.get(sid, 0) + int(flags(r["blended"]))
            visit = aggregate(r)
            if visit:
                visits.append(visit)
    table = pd.DataFrame(visits)
    if len(table):
        table = table.sort_values(["source_id", "day"]).reset_index(drop=True)
    return table, counts, masks


def blocks(times, gap=7.0):
    if not len(times) or (np.diff(times) < 0).any():
        raise ValueError("Need sorted time series")
    return np.cumsum(np.r_[0, np.diff(times) > gap])


def design(data, order=2, harmonics=False, colour=True):
    """Columns for position, motion, optional curvature, parallax and colour."""
    t, u, v, pf, cf = data[["day", "u", "v", "pf", "colour"]].to_numpy().T
    x = (t - EPOCH) / YEAR
    cols = [u, v, x * u, x * v, pf]
    for power in range(2, order + 1):
        cols.extend([u * x ** power, v * x ** power])
    if colour:
        cols.append(cf)
    if harmonics:
        theta = np.arctan2(u, v)
        cols.extend([np.sin(3 * theta), np.cos(3 * theta)])
    return np.column_stack(cols)


def select(data, order):
    """Use unblended, single-peak transits by default. Flag any fallback."""

    def usable(d):
        return (
            len(d) >= max(20, 2 * order + 14)
            and np.ptp(d.day.to_numpy()) >= 900
            and blocks(d.day.to_numpy())[-1] + 1 >= 12
        )

    if data.empty:
        return data, "no visits"
    clean = data[~data.multi]
    if usable(clean):
        return clean.copy().reset_index(drop=True), "single"
    if usable(data):
        return data.copy().reset_index(drop=True), "mixed"
    return data.copy().reset_index(drop=True), "sparse"
