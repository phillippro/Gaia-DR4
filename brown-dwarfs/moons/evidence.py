"""Necessary amplitudes for a satellite to reach the survey score in the measured data.

The bounds hold continuously in frequency. They say nothing about how a
new data set containing an injected companion would behave. The estimates
are lower bounds on a required signal size, not upper limits on objects.
"""
import json

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from catalog import orbit_table, table
from combined import merged
from long_sensitivity import with_known_orbit
from orbit_limit import arbitrary_signal_bound
from search import dark_mass, reflex, score
from survey import model

CEILINGS = (1.0, 7.0, 30.0, 100.0, 300.0, 800.0)
EARTH = 0.003146
NEPTUNE = 0.054


def reward(s, required_score):
    """Required decrease in chi² and the corresponding necessary dot product."""
    f = brentq(lambda x: score(x, s.df0) - required_score, 0.0, 1.0, xtol=1.0e-14)
    return s.chi * f, s.chi * (1.0 - np.sqrt(1.0 - f))


def arbitrary_floor(s, required_gain):
    """Return a certified subthreshold angular size regardless of eccentricity."""
    lo, hi = 0.0, np.max(abs(s.z) * s.sigma / np.hypot(s.data.u, s.data.v))
    for _ in range(27):
        mid = (hi + lo) * 0.5
        if arbitrary_signal_bound(s, mid) < required_gain * (1.0 - 1.0e-9):
            lo = mid
        else:
            hi = mid
    if not 0 < lo < hi or arbitrary_signal_bound(s, lo) >= required_gain:
        raise ArithmeticError("Check box lower bound")
    return lo


def support(s, upper, tol=0.005):
    """Bound max ||C(f)||_* f^(-2/3) for f>=1/upper, f in cycles/day.

    C contains the weighted dot products between the baseline residual and
    the four sky-coordinate sine and cosine columns. Shifting the reference
    time rotates the columns and changes neither singular value. The sum
    of the two singular values is the support for unit operator norm.
    """
    east, north = s.data[["u", "v"]].to_numpy().T
    xy = np.column_stack([east, north]) * (s.z / s.sigma)[:, None]
    w = np.linalg.norm(xy, axis=1)
    W = w.sum()
    t = s.t - s.t[np.searchsorted(np.cumsum(w), W * 0.5)]
    slope = np.pi * np.dot(abs(t), w)
    first = 1.0 / upper

    def dot(freq):
        peak = np.empty(len(freq))
        for start in range(0, len(freq), 1024):
            sl = slice(start, start + 1024)
            angle = (2.0 * np.pi * freq[sl, None]) * t
            a, c = (np.cos(angle) @ xy).T
            b, d = (np.sin(angle) @ xy).T
            peak[sl] = np.maximum(np.hypot(a + d, b - c), np.hypot(a - d, b + c))
        return peak

    # Values at this coarse scan initialise a lower bound. The analytic
    # triangle bound beyond the last edge already lies below that value.
    f = first + np.arange(129) / (8.0 * s.span)
    lower = np.max(dot(f) * f ** (-2.0 / 3.0))
    end = max(first * (1.0 + 1.0e-8), (W / lower) ** 1.5 * (1.0 + 1.0e-10))
    lo, hi = np.array([first]), np.array([end])
    checked = 0
    while len(lo):
        mid = (lo + hi) * 0.5
        val = dot(mid)
        lower = max(lower, np.max(val * mid ** (-2.0 / 3.0)))
        checked += len(lo)
        # For a cell width h, changing f from the centre by <= h/2
        # changes the nuclear norm by <= pi h sum |t_i| w_i.
        top = np.minimum(W, val + slope * (hi - lo)) * lo ** (-2.0 / 3.0)
        keep = top > lower * (1.0 + tol)
        lo, mid, hi = lo[keep], mid[keep], hi[keep]
        if np.any(lo == mid) or np.any(hi == mid):
            raise ArithmeticError("Stalled frequency subdivision")
        lo, hi = np.r_[lo, mid], np.r_[mid, hi]
    return lower * (1.0 + tol), checked, end


def folded_support(s):
    """Bound the centred dot product per unit one-day scale at periods [T/2, T].

    Sort visits by orbital phase. The order changes only at separations
    divided by an integer. For this range all internal boundaries are the
    separations themselves. A closed projected ellipse has perimeter at
    most 2 pi times the true semimajor axis, for every eccentricity.
    """
    t = np.asarray(s.t, dtype=np.longdouble)
    t = t - t[0]
    if t[-1] <= 0 or np.any(np.diff(t) < 0):
        raise ValueError("Check phase order")
    delta = t[:, None] - t
    lo, hi = 0.5 * t[-1], t[-1]
    breaks = np.unique(np.r_[lo, delta[(delta > lo) & (delta < hi)], hi])
    x = s.data[["u", "v"]].to_numpy() * (s.z / s.sigma)[:, None]
    total = np.linalg.norm(x, axis=1).sum()
    rem = np.linalg.norm(x.sum(axis=0))
    peak = 0.0
    for j in range(0, len(breaks) - 1, 384):
        left, right = breaks[j : j + 384], breaks[j + 1 : j + 385]
        left = left[: len(right)]
        mid = 0.5 * (left + right)
        if np.any((mid <= left) | (mid >= right)):
            raise ArithmeticError("Unresolved phase crossing")
        phase = np.where(t >= mid[:, None], t - mid[:, None], t)
        order = phase.argsort(axis=1)
        # The cyclic edge from the last point to the first has zero partial
        # sum. Subtracting one centre from all partial sums has no effect.
        partial = np.cumsum(x[order], axis=1)
        partial[:, -1] = 0.0
        centre = 0.5 * (partial.max(axis=1) + partial.min(axis=1))
        radius = np.minimum(
            np.max(np.linalg.norm(partial, axis=2), axis=1),
            np.max(np.linalg.norm(partial - centre[:, None, :], axis=2), axis=1),
        )
        support = np.minimum(total, rem + 2.0 * np.pi * radius)
        peak = max(peak, np.max(support * right ** (2.0 / 3.0)))
    return float(peak) * (1.0 + 1.0e-10), len(breaks) - 1


def limits(s, threshold, h, par):
    gain, dot = reward(s, threshold)
    minimum = arbitrary_floor(s, gain)
    for upper in (*CEILINGS, s.span):
        bound, checked, end = support(s, upper)
        one_day = max(minimum * upper ** (-2.0 / 3.0), dot / bound)
        row = dict(
            max_period_d=upper,
            full_baseline=upper == s.span,
            threshold=threshold,
            gain_required=gain,
            chi2=s.chi,
            dof=s.df0,
            axis_floor_mas=minimum,
            any_e_floor_mj=dark_mass(upper, minimum, h, par),
            circular_floor_mj=dark_mass(1.0, one_day, h, par),
            support_upper=bound,
            cells=checked,
            tail_from_per_day=end,
            any_e_at_13_mj=dark_mass(upper, minimum, 13.0, par),
            circular_at_13_mj=dark_mass(1.0, one_day, 13.0, par),
        )
        if upper == s.span:
            # Shorter periods keep the box certificate. On the last octave,
            # combine the box bound with the closed-path bound.
            long_top, cells = folded_support(s)
            short_a = minimum * (0.5 * upper) ** (-2.0 / 3.0)
            long_a = max(minimum * upper ** (-2.0 / 3.0), dot / long_top)
            certified = min(short_a, long_a)
            row.update(
                folded_support=long_top,
                folded_intervals=cells,
                folded_floor_mj=dark_mass(1.0, certified, h, par),
                folded_at_13_mj=dark_mass(1.0, certified, 13.0, par),
            )
            for tag, mass in [("earth", EARTH), ("neptune", NEPTUNE)]:
                earlier = arbitrary_signal_bound(s, reflex(0.5 * upper, mass, h, par))
                product = min(s.chi, reflex(1.0, mass, h, par) * long_top)
                late = min(
                    arbitrary_signal_bound(s, reflex(upper, mass, h, par)),
                    product * (2.0 - product / s.chi),
                )
                row[tag + "_folded_score_upper"] = score(max(earlier, late) / s.chi, s.df0)
        for tag, mass in [("earth", EARTH), ("neptune", NEPTUNE), ("tenth", 0.1), ("one", 1.0)]:
            box = arbitrary_signal_bound(s, reflex(upper, mass, h, par))
            cross = min(s.chi, reflex(1.0, mass, h, par) * bound)
            circular = min(box, cross * (2.0 - cross / s.chi))
            row[tag + "_any_e_score_upper"] = score(box / s.chi, s.df0)
            row[tag + "_circular_score_upper"] = score(circular / s.chi, s.df0)
        yield row


def process(root, out, meta, samples, shared, offline):
    thresholds = json.loads((out / "optimal.json").read_text())["optimal_residuals"]
    value = max(thresholds[k + "_all_99"] for k in ("wild", "gaussian"))
    catalog = orbit_table(root)
    expected = table(out, "optimal_residuals").set_index("source_id")
    rows = []
    for _, stars, series, groups in merged(root, meta, samples, shared, offline):
        for t in stars.sort_values("source_id").itertuples():
            sid = t.source_id
            if sid not in series or not np.isfinite(t.mass_for_sim_mj):
                continue
            s = model(with_known_orbit(series[sid], sid, catalog), build=False)
            np.testing.assert_allclose(s.chi, expected.loc[sid, "null_chi2"], rtol=1.0e-7)
            for result in limits(s, value, t.mass_for_sim_mj, t.parallax_mas):
                rows.append(
                    dict(
                        name=t.name,
                        source_id=sid,
                        tier=t.tier,
                        host_mj=t.mass_for_sim_mj,
                        parallax_mas=t.parallax_mas,
                        **result
                    )
                )
            print("Required mass", t.name, rows[-1]["circular_floor_mj"], flush=True)
    pd.DataFrame(rows).to_csv(out / "evidence_bounds.csv", index=False, float_format="%.12g")
