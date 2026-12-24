"""Test specific period alternatives with three-visit RV contrasts.

This is a design calculation. It uses equal simulated class frequencies and
the primary RV-only template banks. There is no measured detection or odds.
"""
import argparse
from datetime import date
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.special import ndtr

import binary as b
import rv_design as rv
from speckle import read_fits


def means(jd, vel, idx, sigma=rv.SIGMA):
    c, s = rv.curvature(jd, vel, idx)
    return c / (sigma * s)


def density(z, step=0.20):
    # Convolve a linearly interpolated histogram with the unit Gaussian.
    # A 500 m/s Keplerian has peak-to-peak variation at most 1000 m/s.
    extent = int(np.ceil(100 / step))
    x = z / step + extent
    lower = np.floor(x).astype(int)
    if lower.min() < 6 / step or lower.max() > 2 * extent - 6 / step:
        raise ValueError("Expand density grid")
    hist = np.empty((z.shape[1], 2 * extent + 1))
    for k, index in enumerate(lower.T):
        frac = x[:, k] - index
        hist[k] = np.bincount(index, weights=1 - frac, minlength=hist.shape[1]) + np.bincount(
            index + 1, weights=frac, minlength=hist.shape[1]
        )
    smooth = gaussian_filter1d(hist / len(z), 1 / step, mode="constant", axis=1, truncate=6)
    return smooth


def training_accuracy(jd, fixed, alt, ix):
    """Best correct fraction for equally frequent simulated classes."""
    scores = []
    for start in range(0, len(ix), 48):
        idx = ix[start : start + 48]
        p = density(means(jd, fixed, idx))
        q = density(means(jd, alt, idx))
        scores.extend(0.5 + 0.25 * np.sum(abs(p - q), axis=1))
    return np.array(scores)


def classify(jd, v1, v2, ix, step=0.05):
    """Train on the first scramble and integrate held-out Gaussian errors exactly."""
    p = density(means(jd, v1[0], ix), step)[0]
    q = density(means(jd, v1[1], ix), step)[0]
    region = p > q
    changes = np.flatnonzero(np.diff(region))
    bounds = np.r_[-np.inf, (changes + 0.5 - len(p) // 2) * step, np.inf]
    which = region[np.r_[0, changes + 1]]

    def p_fixed(velocity):
        z = means(jd, velocity, ix)
        mass = np.diff(ndtr(bounds[None, :] - z), axis=1)
        return np.mean(mass[:, which].sum(axis=1))

    return p_fixed(v2[0]), 1 - p_fixed(v2[1])


def run(work, out):
    dates = read_fits(out / "visibility.tsv")
    jd = np.array([float(r["jd_utc"]) for r in dates])
    labels = [r["date_utc"] for r in dates]
    best = next(
        r
        for r in read_fits(out / "schedule.tsv")
        if r["horizon"] == "to_Apr2029" and r["criterion"] == "free"
    )
    anchors = {labels.index(best[k]) for k in ("first", "middle", "last")}
    with np.load(work / "draws.npz") as draws:
        vel = {k: rv.forecast_rv(draws[k], jd) for k in ("fixed15", "fixed42", "free15", "free42")}
        long = {k: vel[k][draws[k][:, 0] >= 1300.0] for k in ("free15", "free42")}
        near = {k: vel[k][np.abs(draws[k][:, 0] - 963.0) <= 38] for k in ("free15", "free42")}
    rows = []
    for label, end in [("2027", date(2028, 1, 1)), ("to_Apr2029", date(2029, 5, 1))]:
        tri = rv.triplets(jd, end)
        for ref, typ, first, alt, tag in [
            ("P963", "P500_1600", vel, vel, "fixed"),
            ("P963", "P1300_1600", vel, long, "fixed"),
            ("P925_1001", "P1300_1600", near, long, "free"),
        ]:
            train = first[tag + "15"], alt["free15"]
            check = first[tag + "42"], alt["free42"]
            acc = training_accuracy(jd, *train, tri)
            choices = {"best_triple": int(acc.argmax())}
            if label == "to_Apr2029":
                choices["curvature_dates"] = next(k for k, x in enumerate(tri) if set(x) == anchors)
                valid = [
                    k
                    for k, x in enumerate(tri)
                    if len(set(x) & anchors) == 2
                    and np.diff(jd[sorted(set(x) | anchors)]).min() >= 21
                ]
                choices["add_one"] = max(valid, key=acc.__getitem__)
            for goal, k in choices.items():
                ix = tri[k : k + 1]
                i, j, l = ix[0]
                f, a = classify(jd, train, check, ix)
                extra = labels[(set(ix[0]) - anchors).pop()] if goal == "add_one" else ""
                rows.append(
                    dict(
                        horizon=label,
                        reference=ref,
                        alternative=typ,
                        goal=goal,
                        first=labels[i],
                        middle=labels[j],
                        last=labels[l],
                        add_utc=extra,
                        n_reference_draws_42=len(check[0]),
                        n_alt_draws_42=len(check[1]),
                        train=acc[k],
                        reference_correct=f,
                        alt_correct=a,
                        balanced=(f + a) / 2,
                        free42_curvature=rv.power(jd, vel["free42"], ix)[0],
                    )
                )
    b.write_table(out / "period_tests.tsv", rows)
    for r in rows:
        print(
            r["horizon"],
            r["reference"],
            r["alternative"],
            r["goal"],
            r["first"],
            r["middle"],
            r["last"],
            round(r["balanced"], 3),
            flush=True,
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--work", type=Path, default=Path("work/rv"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(args.work, args.out)
