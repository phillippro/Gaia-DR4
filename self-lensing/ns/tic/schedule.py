"""Visibility probabilities from a common set of Gaia AL+RV posterior draws.
The archive posterior has no TESS weights unless the column wt is explicitly used.
"""

import argparse
from itertools import combinations
from datetime import timezone, timedelta
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy import units as u
from astropy.coordinates import SkyCoord, AltAz, EarthLocation, get_sun, get_body
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None
SITE = EarthLocation.from_geodetic(93.8961 * u.deg, 38.6068 * u.deg, 4200 * u.m)
TARGET = SkyCoord(333.679991 * u.deg, 40.083388 * u.deg)
CST = timezone(timedelta(hours=8))
START, END = Time(["2027-01-01", "2029-01-01"], scale="utc").jd - 8 / 24


def utc(x):
    t = Time(x + 2457000, format="jd", scale="tdb", location=SITE)
    q = t
    for _ in range(3):
        q = t - q.light_travel_time(TARGET)
    return q.utc.jd


def btjd(x):
    t = Time(x, format="jd", scale="utc", location=SITE)
    return (t.tdb + t.light_travel_time(TARGET)).jd - 2457000


def stamp(jd, zone=CST):
    return (
        Time(jd, format="jd", scale="utc")
        .to_datetime(timezone=zone)
        .strftime("%Y-%m-%d %H:%M:%S")
    )


def altitude_margin(x):
    t = Time(x, format="jd", scale="utc", location=SITE)
    frame = AltAz(obstime=t, location=SITE, pressure=0 * u.hPa)
    target = TARGET.transform_to(frame).alt.deg
    sun = get_sun(t).transform_to(frame).alt.deg
    return np.minimum(target - 30, -15 - sun)


def windows(center):
    # No retained interval can be shorter than an hour under the baseline rule.
    grid = center[:, None] + np.arange(-216, 217) / 144  # +/-36 h, 10 min
    mask = altitude_margin(grid.ravel()).reshape(grid.shape) >= 0
    left, right, owners = [], [], []
    for k, (x, ok) in enumerate(zip(grid, mask)):
        idx = np.flatnonzero(ok)
        if not len(idx):
            continue
        for part in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1):
            if part[0] == 0 or part[-1] == len(x) - 1:
                continue
            left.extend([x[part[0] - 1], x[part[-1] + 1]])
            right.extend([x[part[0]], x[part[-1]]])
            owners.append(k)
    bad, good = np.array(left), np.array(right)
    for _ in range(12):  # boundary to 0.15 seconds, round toward visible side
        mid = (bad + good) / 2
        inside = altitude_margin(mid) >= 0
        bad, good = np.where(inside, bad, mid), np.where(inside, mid, good)
    limits = np.clip(good.reshape(-1, 2), START, END)
    limits[:, 0] += 1 / 86400
    limits[:, 1] -= 1 / 86400
    return np.array(owners), limits


def weighted(x, w):
    j = np.argsort(x)
    a = w[j]
    return np.interp([0.16, 0.5, 0.84], (a.cumsum() - a / 2) / a.sum(), x[j])


def triplets(nights, identities, cross, weights, out):
    # Keep correlations: the same orbital realization determines all three nights.
    js = nights.index[nights.start_CST >= "2027-05-01"].to_numpy()
    seen = np.asarray(identities)[js].T
    unique, inv = np.unique(seen, axis=0, return_inverse=True)
    inv = inv.ravel()
    wt = np.vstack([np.bincount(inv) / len(cross), np.bincount(inv, weights=weights)]).T
    pc = np.array([cross.mean(), weights @ cross])
    combo = np.array(list(combinations(range(len(js)), 3)))
    pieces = []
    for part in np.array_split(combo, 50):
        count = unique[:, part].sum(axis=-1)
        pieces.append(np.column_stack([(count >= 1).T @ wt, (count >= 2).T @ wt]))
    probs = np.vstack(pieces)
    scores = np.column_stack(
        [probs, np.min(probs[:, :2] / pc, axis=1), np.min(probs[:, 2:] / pc, axis=1)]
    )
    keys = [
        "p_ge1",
        "p_ge1_TESS",
        "p_ge2",
        "p_ge2_TESS",
        "worst_ge1_if_cross",
        "worst_ge2_if_cross",
    ]
    rows = []
    for i, key in enumerate(keys):
        best = np.argmax(scores[:, i])
        ids = js[combo[best]]
        rows.append(
            dict(
                maximize=key,
                cycles=" ".join(map(str, nights.cycle[ids])),
                starts_CST=" | ".join(nights.start_CST[ids]),
                **dict(zip(keys, scores[best]))
            )
        )
    table = pd.DataFrame(rows)
    table.to_csv(out / "triplets.csv", index=False, float_format="%.9g")
    print(table.to_string(index=False))


def schedule(d, out):
    p, tc, b, tau, w = d[["P", "tc", "b", "tau", "wt"]].to_numpy().T
    w = w / w.sum()
    assert np.all(w >= 0)
    cross = b < 1
    half = tau * np.sqrt(np.maximum(0, 1 - b * b))
    cycles = np.arange(
        int(np.floor((START - 2457000 - np.median(tc)) / np.median(p))),
        int(np.ceil((END - 2457000 - np.median(tc)) / np.median(p))) + 1,
    )
    times = tc[None, :] + cycles[:, None] * p
    mids = utc(np.median(times, axis=1))
    ok = (mids >= START) & (mids < END)
    cycles, times, mids = cycles[ok], times[ok], mids[ok]
    assert (
        np.max(abs(times - np.median(times, axis=1)[:, None]) + half + 0.5 / 24) < 0.95
    )
    q = utc(np.array([weighted(t[cross], w[cross]) for t in times]).ravel()).reshape(
        -1, 3
    )
    owner, limits = windows(mids)
    # Convert site UTC edges to BJD for comparisons, avoiding approximate offsets.
    edges = btjd((limits + np.array([0.5, -0.5]) / 24).ravel()).reshape(-1, 2)
    assert (
        np.max(
            np.abs(utc(edges.ravel()) - (limits + np.array([0.5, -0.5]) / 24).ravel())
        )
        < 1e-7
    )
    accepted = np.zeros((len(cycles), len(d)), bool)
    rows, identities = [], []
    for k, (beg, end), (left, right) in zip(owner, limits, edges):
        fit = cross & (times[k] - half >= left) & (times[k] + half <= right)
        if not fit.any():
            continue
        assert not (accepted[k] & fit).any()
        accepted[k] |= fit
        identities.append(fit)
        rows.append(
            dict(
                cycle=cycles[k],
                start_CST=stamp(beg),
                end_CST=stamp(end),
                start_UTC=stamp(beg, timezone.utc),
                end_UTC=stamp(end, timezone.utc),
                hours=24 * (end - beg),
                p_full=fit.mean(),
                p_full_TESS=fit @ w,
                q16_CST=stamp(q[k, 0]),
                median_CST=stamp(q[k, 1]),
                q84_CST=stamp(q[k, 2]),
            )
        )
    nights = pd.DataFrame(rows)
    tm = (
        Time(nights.start_UTC.to_list(), scale="utc", location=SITE)
        + nights.hours.values / 2 * u.hour
    )
    moon = get_body("moon", tm, location=SITE)
    horizon = AltAz(obstime=tm, location=SITE, pressure=0 * u.hPa)
    nights["moon_sep_deg"] = moon.separation(TARGET.transform_to(moon.frame)).deg
    nights["moon_alt_deg"] = moon.transform_to(horizon).alt.deg
    nights["target_alt_deg"] = TARGET.transform_to(horizon).alt.deg
    nights.to_csv(out / "nights.csv", index=False, float_format="%.9g")
    events = pd.DataFrame(
        dict(
            cycle=cycles,
            median_ALRV_CST=[stamp(x) for x in mids],
            median_ALRV_UTC=[stamp(x, timezone.utc) for x in mids],
            p_full=accepted.mean(1),
            p_full_TESS=accepted @ w,
        )
    )
    events.to_csv(out / "cycles.csv", index=False, float_format="%.10g")
    triplets(nights, identities, cross, w, out)
    stats = []
    for mode, order in [("gaia", "p_full"), ("tess", "p_full_TESS")]:
        for group in [nights, nights[nights.start_CST >= "2027-05-01"]]:
            ranked = group.sort_values(order, ascending=False)
            for n in [1, 3, 5, 10, len(ranked)]:
                count = np.sum([identities[j] for j in ranked.index[:n]], axis=0)
                stats.append(
                    dict(
                        rank_by=mode,
                        first_possible=group.start_CST.min()[:10],
                        n=n,
                        cycles=" ".join(map(str, ranked.cycle[:n])),
                        p_ge1=(count >= 1).mean(),
                        p_ge2=(count >= 2).mean(),
                        p_ge1_TESS=(count >= 1) @ w,
                        p_ge2_TESS=(count >= 2) @ w,
                    )
                )
    pd.DataFrame(stats).to_csv(out / "campaign.csv", index=False, float_format="%.9g")
    print(nights.nlargest(6, "p_full_TESS").to_string(index=False))
    print(pd.DataFrame(stats).head(10).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("draws", type=Path)
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    schedule(pd.read_csv(args.draws), args.out)
