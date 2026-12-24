"""Compare reductions of the same 103 spectra, then test temporal transfer."""
import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

import binary as b

ALTERNATE = "bkp/HD41004_COR98.dat"


def match(t, other, tolerance=60.0):
    distance = 86400 * np.abs(t[:, None] - other[None, :])
    index = np.argmin(distance, axis=1)
    if np.any(np.sum(distance <= tolerance, axis=1) != 1) or len(np.unique(index)) != len(index):
        raise ValueError("Expected unique one-to-one matches within the time tolerance")
    return index, distance.min(axis=1)


def rms(x):
    return np.sqrt(np.mean(x * x))


def predict_by_night(X, y, nights):
    """Leave out all exposures with the same integer JD together."""
    pred = np.empty_like(y, dtype=float)
    for night in np.unique(nights):
        train = nights != night
        coef = np.linalg.lstsq(X[train], y[train], rcond=None)[0]
        pred[~train] = X[~train] @ coef
    return pred


def subtract_groups(y, group):
    _, idx, count = np.unique(group, return_inverse=True, return_counts=True)
    return y - (np.bincount(idx, weights=y) / count)[idx]


def within_night(v_a, v_b, night, seed=973):
    """Cluster bootstrap on nights that contribute a velocity contrast."""
    x = subtract_groups(v_b, night)
    y = subtract_groups(v_a, night)
    _, n, count = np.unique(night, return_inverse=True, return_counts=True)
    xx = np.bincount(n, weights=x * x)[count > 1]
    xy = np.bincount(n, weights=x * y)[count > 1]
    rng = np.random.default_rng(seed)
    draw = rng.integers(0, len(xx), (10000, len(xx)))
    slopes = xy[draw].sum(axis=1) / xx[draw].sum(axis=1)
    return dict(
        repeated_nights=len(xx),
        n_contrasts=len(v_a) - len(count),
        slope_mps_per_kms=xy.sum() / xx.sum(),
        bootstrap_025_975=np.quantile(slopes, [0.025, 0.975]).tolist(),
    )


def secondary(t, v, period=None):
    """Fit only measured B velocities. Profile a constant offset."""

    def expand(x):
        return x if period is None else np.r_[period, x]

    def residual(x):
        r = v - b.inner(t, expand(x), b.REF_B)[2]
        return r - r.mean()

    initial = b.initial(30.0, 0.0, 963.0, 0.0)[13:]
    start = initial if period is None else initial[1:]
    fit = least_squares(residual, start, x_scale="jac")
    x = expand(fit.x)
    if not (fit.success and 1.327 <= x[0] <= 1.330 and 0 <= x[1] < 0.45 and x[4] > 0):
        raise ValueError("Check short-period B ephemeris")
    return x


def transfer(t, y, template, n_early):
    night = np.floor(t)
    if night[n_early] == night[n_early - 1]:
        raise ValueError("Train/test split within night")
    Y = subtract_groups(y, night)
    X = subtract_groups(template, night)
    coef = X[:n_early] @ Y[:n_early] / (X[:n_early] @ X[:n_early])
    # For a pair, sqrt(2 sum(centered^2)) is the absolute RV difference.
    later = night[n_early:]
    ids = np.flatnonzero(np.diff(later) == 0) + n_early
    if len(later) - len(np.unique(later)) != len(ids) or np.any(np.diff(ids) == 1):
        raise ValueError("Expected one or two later exposures per night")
    dy = y[ids + 1] - y[ids]
    dx = template[ids + 1] - template[ids]
    # Alternative check using every later point, comparing to local straight lines.
    late = t[n_early:]
    seasons = np.cumsum(np.r_[0, np.diff(late) > 40])
    H = np.column_stack(
        [
            np.c_[np.ones(len(late)), (late - b.REF_A) / b.YEAR] * (seasons == g)[:, None]
            for g in np.unique(seasons)
        ]
    )

    def detrend(v):
        return v - H @ np.linalg.lstsq(H, v, rcond=None)[0]

    a = detrend(y[n_early:])
    z = detrend(template[n_early:])
    return dict(
        early_coef_mps_per_kms=coef,
        later_nights=len(np.unique(later)),
        later_pairs=len(dy),
        later_pair_rms_mps=rms(dy),
        later_pair_corrected_rms_mps=rms(dy - coef * dx),
        later_seasons=len(np.unique(seasons)),
        later_rows=len(late),
        later_detrended_rms_mps=rms(a),
        later_corrected_detrended_rms_mps=rms(a - coef * z),
        later_detrended_coef_mps_per_kms=z @ a / (z @ z),
    )


def run(data, out):
    (t, va), (tb, vb), _ = b.load(data)
    if len(tb) != 103 or not np.array_equal(t[: len(tb)], tb) or len(t) != 149:
        raise ValueError("This check assumes the 103 paired exposures come first")
    raw = np.genfromtxt(data / ALTERNATE, names=True)
    i, delta = match(tb, raw["BJD"])
    other = raw["RV"][i]
    bis = raw["bis_span"][i]
    diff = other - va[: len(tb)]
    night = np.floor(tb)
    v = vb / 1000
    z = (v - 42) / 6
    X = np.vander(z, N=4, increasing=True)
    designs = [
        ("offset", X[:, :1]),
        ("B_linear", X[:, :2]),
        ("B_cubic", X),
        ("bisector", np.c_[X[:, 0], bis]),
    ]
    scores = {label: rms(diff - predict_by_night(cols, diff, night)) for label, cols in designs}
    transfer_checks = {}
    for tag, p in [("fit_B_only", None), ("published_period", 1.328300)]:
        x = secondary(tb, vb, p)
        short = b.inner(t, x, b.REF_B)[2] / 1000
        transfer_checks[tag] = dict(P_d=x[0], e=x[1], K_mps=x[4], **transfer(t, va, short, len(tb)))
    out.mkdir(parents=True, exist_ok=True)
    b.save_json(
        out / "paired_rvs.json",
        dict(
            input_sha256=b.provenance(
                [data / name for name in (b.FILES[0], b.FILES[1], ALTERNATE)]
            ),
            pairs=len(tb),
            alternate_count=len(raw),
            max_seconds=delta.max(),
            unmatched=int(len(raw) - len(i)),
            nights=len(np.unique(night)),
            alternate_minus_published_mps=diff.mean(),
            centered_rms_mps=np.std(diff),
            r_with_B=np.corrcoef(v, diff)[0, 1],
            r_with_bisector=np.corrcoef(bis, diff)[0, 1],
            held_out_night_rms_mps=scores,
            within_night_vs_measured_B={
                name: within_night(y, v, night)
                for name, y in [
                    ("alternate", other),
                    ("published", va[: len(tb)]),
                    ("difference", diff),
                ]
            },
            transfer=transfer_checks,
        ),
    )
    print("Paired RV checks", len(tb), "exposures in", len(np.unique(night)), "nights")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(args.data, args.out)
