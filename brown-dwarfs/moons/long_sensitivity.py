"""Joint period trials and long-period sensitivity on the 93 individual hosts.

Each time baseline conditions on the catalogue period of any inner binary.
Use the very same null realisation in every time window for a given target.
The injections measure recovery inside the two-cycle search alone.
"""

import json

import numpy as np
import pandas as pd

from catalog import orbit_table, table
from combined import merged
from family import paired
from orbit_limit import basis, best_fit, calibrate, maxima
from physical import wilson
from search import angular, dark_mass, orientations, reflex, score, tail, wave
from survey import NOISE, SEED, draw, model

WINDOWS = ("short", "two cycles", "one cycle")
TRIAL_PERIODS = [365.25, 500.0, 650.0, 800.0]
TRIAL_MASSES = [0.1, 0.3, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0, 13.0]


def with_known_orbit(sample, sid, catalog):
    if sid in catalog.index and catalog.loc[sid].period <= 300.0:
        row = catalog.loc[sid]
        return (
            sample[0],
            3 if "Jerk" in row.solution_type else 2,
            (row.period, row.eccentricity, row.t_periastron),
        )
    return sample


def measured(root, t, sample, group, window, draws):
    h, plx = t.mass_for_sim_mj, t.parallax_mas
    cap = min(0.3 * h, 13.0)
    span = np.ptp(sample[0].day.to_numpy())
    a, b, k = {
        "short": (1.0, 300.0, 5),
        "two cycles": (300.0, min(900.0, span / 2.0), 20),
        "one cycle": (300.0, span, 40),
    }[window]
    s = model(sample, low=a, high=b, oversample=k)
    limit = reflex(s.period, cap, h, plx)
    factors = basis(s)
    best, gain, coeff, _ = best_fit(s, limit, factors)
    value = score(gain / s.chi, s.df0)
    size = angular(coeff)[0]
    p = s.period[best]
    row = dict(
        source_id=t.source_id,
        name=t.name,
        tier=t.tier,
        window=window,
        low=a,
        high=b,
        span_d=span,
        grid_count=len(s.period),
        n=len(s.t),
        n_null=draws,
        host_mj=h,
        cap_mj=cap,
        parallax_mas=plx,
        nuisance_d=sample[2][0] if sample[2] else None,
        order=sample[1],
        grid_day=p,
        score=value,
        gain=gain,
        axis_mas=size,
        free_at_same_mas=s.alpha[best],
        at_cap=size >= limit[best] * (1.0 - 1.0e-7),
        dark_mj=dark_mass(p, size, h, plx),
        edge=best in (0, len(s.period) - 1),
        near_annual=abs(1 / p - 1 / 365.25) < 0.5 / span,
    )
    sims = calibrate(root, s, t.source_id, group, draws, limit, factors)
    return row, sims


def correct(records, matrices):
    """Correct for three overlapping grids using common draws and system signs."""
    result = pd.DataFrame(records)
    n_source = result.source_id.nunique()
    if len(result) != len(WINDOWS) * n_source:
        raise ValueError("Window list incomplete")
    s = result.score.to_numpy().reshape(n_source, len(WINDOWS))
    if result.window.to_list() != list(WINDOWS) * n_source or np.any(
        result.source_id.to_numpy().reshape(n_source, len(WINDOWS))
        != result.source_id.to_numpy()[:: len(WINDOWS), None]
    ):
        raise ValueError("Search order does not match simulation order")
    # The 300-day endpoint is in all three windows. Report a tied maximum
    # only once in WINDOWS order, without changing any null or observed score.
    result["winner"] = (s.argmax(axis=1)[:, None] == np.arange(len(WINDOWS))).ravel()
    summary = dict(n_sources=n_source, n_windows=len(WINDOWS), draws=result.n_null.iloc[0].item())
    for law in NOISE:
        sims = np.stack(matrices[law])
        for name, group in result.groupby("window"):
            p, rank, raw = paired(group.score.to_numpy(), sims[group.index])
            result.loc[group.index, law + "_source"] = p
            result.loc[group.index, law + "_rank_window"] = rank
            result.loc[group.index, law + "_window"] = raw
            summary[law + "_" + name.replace(" ", "_") + "_99"] = float(
                np.quantile(sims[group.index].max(axis=0), 0.99, method="higher")
            )
        per_star = sims.reshape(n_source, len(WINDOWS), -1).max(axis=1)
        maximum = per_star.max(axis=0)
        summary[law + "_union_99"] = float(np.quantile(maximum, 0.99, method="higher"))
        _, ranks, _ = paired(s.max(axis=1), per_star)
        result[law + "_rank_union"] = np.where(
            result.winner, np.repeat(ranks, len(WINDOWS)), np.nan
        )
        result[law + "_union"] = [tail(maximum, x) for x in result.score]
        result[law + "_source_union"] = [
            tail(per_star[i // len(WINDOWS)], x) for i, x in enumerate(result.score)
        ]
    return result, summary


def estimate(s, parts, limits, z):
    """Find fully optimised score and winning period for each noise+orbit draw."""
    q, r, eig, momentum = parts
    trial = (q @ z).reshape(len(s.freq), 4, -1)
    gain, j, _, _ = maxima(trial, r, limits, eig, momentum, 1.0e-9)
    return score(gain / np.sum(z * z, axis=0), s.df0), s.period[j]


def recover(t, sample, group, cutoffs, n):
    """A 300-day to min(900 day, T/2) blind search with isotropic injections."""
    sid = t.source_id
    h, plx = t.mass_for_sim_mj, t.parallax_mas
    cap = min(0.3 * h, 13.0)
    upper = min(900.0, 0.5 * np.ptp(sample[0].day.to_numpy()))
    s = model(sample, low=300.0, high=upper, oversample=20)
    factors = basis(s)
    limits = reflex(s.period, cap, h, plx)
    orient = orientations(np.random.default_rng([SEED, 515, int(sid)]), n)
    noise = {law: s.resid(draw(s, sid, group, law, n, stage=515)) for law in NOISE}
    records = []
    for p in TRIAL_PERIODS:
        if p > upper:
            continue
        unit = s.resid((wave(s.data, p) @ orient) / s.sigma[:, None])
        for mass in TRIAL_MASSES:
            if mass > cap:
                continue
            scale = reflex(p, mass, h, plx)
            for law in NOISE:
                scores, periods = estimate(s, factors, limits, noise[law] + scale * unit)
                ok = scores > cutoffs[law + "_two_cycles_99"]
                close = abs(1 / periods - 1 / p) < 0.5 / s.span
                count = int(sum(ok & close))
                tighter = int(sum(ok & (np.abs(periods / p - 1) < 0.1)))
                lo, hi = wilson(count, n)
                records.append(
                    dict(
                        source_id=sid,
                        name=t.name,
                        tier=t.tier,
                        noise=law,
                        n=n,
                        upper_d=upper,
                        period_d=p,
                        moon_mj=mass,
                        host_mj=h,
                        axis_mas=scale,
                        hits=int(sum(ok)),
                        correct=count,
                        fraction=count / n,
                        lo95=lo,
                        hi95=hi,
                        within_ten_pct=tighter,
                        correct_higher_threshold=int(
                            sum(close & (scores > cutoffs[law + "_union_99"]))
                        ),
                    )
                )
    return records


def process(root, out, meta, samples, shared, offline, n_null, n_inj):
    catalog = orbit_table(root)
    original = table(out, "optimal_residuals").set_index("source_id")
    trials = []
    for _, stars, series, groups in merged(root, meta, samples, shared, offline):
        for t in stars.sort_values("source_id").itertuples():
            sid = t.source_id
            if sid in series and np.isfinite(t.mass_for_sim_mj):
                trials.append((t, with_known_orbit(series[sid], sid, catalog), groups[sid]))
    measurements = []
    matrices = {law: [] for law in NOISE}
    for i, (t, sample, group) in enumerate(trials):
        for window in WINDOWS:
            row, null = measured(root, t, sample, group, window, n_null)
            if window == "short":
                first = original.loc[t.source_id]
                np.testing.assert_allclose(
                    [row["score"], row["grid_day"]], [first.score, first.grid_day], rtol=1.0e-7
                )
                for law in NOISE:
                    np.testing.assert_allclose(
                        tail(null[law], row["score"]), first[law + "_source"]
                    )
            measurements.append(row)
            for law in NOISE:
                matrices[law].append(null[law])
        print("Time windows", i + 1, t.name, flush=True)
    data, cutoffs = correct(measurements, matrices)
    data.to_csv(out / "windows.csv", index=False, float_format="%.10g")
    (out / "windows.json").write_text(json.dumps(cutoffs, indent=2) + "\n")
    population = []
    for i, (t, sample, group) in enumerate(trials):
        population.extend(recover(t, sample, group, cutoffs, n_inj))
        print("Long-period injections", i + 1, t.name, flush=True)
    rows = pd.DataFrame(population)
    rows.to_csv(out / "long_recovery.csv", index=False, float_format="%.10g")
    grouped = rows.groupby(["noise", "period_d", "moon_mj"], as_index=False).agg(
        sources=("source_id", "nunique"),
        trials=("n", "sum"),
        correct=("correct", "sum"),
        median_fraction=("fraction", "median"),
        best_fraction=("fraction", "max"),
        above_half=("fraction", lambda x: int((x >= 0.5).sum())),
        above_90=("fraction", lambda x: int((x >= 0.9).sum())),
        within_ten_pct=("within_ten_pct", "sum"),
        correct_higher_threshold=("correct_higher_threshold", "sum"),
    )
    grouped["fraction"] = grouped.correct / grouped.trials
    grouped.to_csv(out / "long_sensitivity.csv", index=False, float_format="%.10g")
