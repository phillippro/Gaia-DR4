"""Replay the supervised RV and astrometry selection from exported diagnostics.

These functions consume the per-source and simulation columns described in
METHODS.md. They do not fit orbits or estimate a survey false discovery rate.
"""
import math


def flag(value):
    if value not in ("True", "False"):
        raise ValueError(f"Expected a measured boolean, received {value!r}")
    return value == "True"


def number(value):
    x = float(value)
    if not math.isfinite(x):
        raise ValueError(f"Non-finite measurement {value!r}")
    return x


def agrees(period, reference):
    """The archive defines agreement relative to the second period."""
    p, ref = number(period), number(reference)
    if min(p, ref) <= 0:
        raise ValueError("Periods must be positive")
    return abs(p / ref - 1.0) < 0.05


def sky_test(row, prefix):
    """Both groupings must pass. The prediction score is a fractional improvement."""
    p, q = (number(row[prefix + key]) for key in ("burst_tail", "month_tail"))
    if not (0 <= p <= 1 and 0 <= q <= 1):
        raise ValueError("Invalid grouped tail probability")
    cv = number(row[prefix + ("cv" if prefix == "curve_" else "cv_reduction")])
    return max(p, q) <= 0.01 and cv > 0


def period_tests(row, rv_alert):
    """Return the stages in period_recovery.csv, including two non-cumulative tests."""
    score = number(row["half_delta_BIC"]) >= 10
    both = score and rv_alert
    # Simulation rows without an RV alert have no fixed-period Gaia diagnostics.
    enough = both and number(row["gaia_cycles_RV"]) >= 1.5
    same = enough and agrees(row["original_P_days"], row["rv_period_days"])
    stable = same and agrees(row["joint_MA1_days"], row["joint_MA0_days"])
    gain = stable and number(row["gaia_dlogL_original_orbit"]) >= 10
    sky = rv_alert and sky_test(row, "") and sky_test(row, "acc_")
    return dict(joint_cut=score, rv_alert=rv_alert, rv_joint=both,
                cycles_and_period=same, stable=stable, stable_gain=gain,
                sky_at_rv=sky, review=gain and sky)


def trend_tests(row):
    """The trend test has no orbital-period, orbital-optimizer or cycle cut."""
    rv = number(row["trend_score"]) >= 10
    sky = sky_test(row, "curve_") and not flag(row["curve_boundary"])
    return dict(rv_trend=rv, sky_pass=sky, dual_trend=rv and sky)


def unlabelled(row):
    """Original catalogue/optimizer selection, frozen before the literature search."""
    return (not flag(row["has_input_label"]) and not flag(row["has_gaia_period"])
            and number(row["half_delta_BIC"]) >= 10
            and flag(row["best_optimizer_success"]) and flag(row["null_optimizer_success"])
            and agrees(row["original_P_days"], row["rv_period_days"])
            and agrees(row["joint_MA1_days"], row["joint_MA0_days"]))


def wilson(k, n):
    """Pooled 95% Wilson interval for the recorded experiment."""
    if not 0 <= k <= n or not n:
        raise ValueError("Invalid number of trials")
    z = 1.95996398454
    p = k / n
    scale = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / scale
    radius = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / scale
    return max(0.0, mid - radius), min(1.0, mid + radius)
