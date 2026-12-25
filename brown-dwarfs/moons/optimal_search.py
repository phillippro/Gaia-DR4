"""Re-optimise phase, inclination and position angle under the satellite limit.

The default run conditions on the original sky model. A second trial family
fits short Gaia catalogue orbits as additional nuisance terms. That alternative
assumes the published period, eccentricity and periastron are exact.
"""

import json

import numpy as np
import pandas as pd

from catalog import orbit_table
from combined import merged
from family import paired
from orbit_limit import arbitrary_signal_bound, basis, best_fit, calibrate
from robust import fit_band
from search import dark_mass, reflex, score
from survey import NOISE, model


def continuum_bound(s, axis, oversample=32):
    """Bound the improvement for every circular orbit at periods up to one day.

    At each frequency the maximum scalar product of the whitened waveform
    with the null residuals is bounded using the nuclear norm of the 2x2
    cross-product matrix. The integrated absolute derivative covers the
    full frequency cell including points between its centre and both edges.
    """
    top = arbitrary_signal_bound(s, axis)
    if score(top / s.chi, s.df0) <= 4.0:
        return top, 0.0, 0
    # At even shorter periods the absolute displacement tends to zero.
    end = 4.0
    while True:
        high = arbitrary_signal_bound(s, axis * end ** (-2.0 / 3))
        if score(high / s.chi, s.df0) <= 3.0:
            break
        end *= 2
        if end > 128:
            raise ArithmeticError("Check sub-day angular scale")
    u, v = s.data[["u", "v"]].to_numpy().T
    east = s.z * u / s.sigma
    north = s.z * v / s.sigma
    weights = np.hypot(east, north)
    mid = np.searchsorted(np.cumsum(weights), weights.sum() / 2)
    t = s.t - s.t[mid]
    cross = np.column_stack([east, north])
    n = int(np.ceil((end - 1) * s.span * oversample))
    width = (end - 1.0) / n
    derivative = np.pi * width * (abs(t) @ weights)
    largest = 0.0
    for i in range(0, n, 2048):
        lo = 1.0 + np.arange(i, min(n, i + 2048)) * width
        phase = (2 * np.pi * (lo + 0.5 * width))[:, None] * t
        a, c = (np.cos(phase) @ cross).T
        b, d = (np.sin(phase) @ cross).T
        support = np.maximum(np.hypot(a + d, b - c), np.hypot(a - d, b + c))
        bound = axis * lo ** (-2.0 / 3) * (support + derivative)
        largest = max(largest, np.max(bound))
    # Cauchy-Schwarz also bounds the squared norm of the projected signal
    # from below by its squared scalar product divided by the null chi2.
    dot = min(s.chi, largest)
    return min(top, max(high, dot * (2.0 - dot / s.chi))), 1.0 / end, n


def fit(root, t, sample, group, n):
    s = model(sample)
    h, plx = t.mass_for_sim_mj, t.parallax_mas
    ceiling = min(0.30 * h, 13.0)
    limits, j0, radial = fit_band(s, h, plx)
    design = basis(s)
    j, gain, coeff, steps = best_fit(s, limits, design)
    sv = np.linalg.svd(coeff.reshape(2, 2), compute_uv=False)
    size = sv[0]
    full = score(gain / s.chi, s.df0)
    if full + 1.0e-7 < radial or size > limits[j] + 1.0e-8 or gain > np.max(s.gain) + 1.0e-7:
        raise ArithmeticError("Check nested angular fits")
    p = s.period[j]
    axis = reflex(1.0, ceiling, h, plx)
    subday, split, cells = continuum_bound(s, axis)
    info = dict(
        source_id=t.source_id,
        name=t.name,
        tier=t.tier,
        host_mj=h,
        parallax_mas=plx,
        cap_mj=ceiling,
        visits=len(s.t),
        dof=s.df0,
        order=sample[1],
        nuisance_period=sample[2][0] if sample[2] else None,
        grid_size=len(s.period),
        n_null=n,
        radial_day=s.period[j0],
        radial_score=radial,
        grid_day=p,
        free_axis_mas=s.alpha[j],
        limit_mas=limits[j],
        axis_mas=size,
        minor_mas=sv[1],
        at_cap=size >= limits[j] * (1.0 - 1.0e-7),
        dark_mj=dark_mass(p, size, h, plx),
        null_chi2=s.chi,
        gain=gain,
        score=full,
        max_iterations=steps,
        one_day_max_mas=axis,
        subday_cells=cells,
        subday_split_day=split,
        subday_box_score=score(arbitrary_signal_bound(s, axis) / s.chi, s.df0),
        subday_score_upper=score(subday / s.chi, s.df0),
        cos_E=coeff[0],
        sin_E=coeff[1],
        cos_N=coeff[2],
        sin_N=coeff[3],
    )
    return info, calibrate(root, s, t.source_id, group, n, limits, design)


def combine(out, name, fits):
    results = pd.DataFrame([r for r, _ in fits])
    if not results.source_id.is_unique:
        raise ValueError("Duplicate observing series")
    summary = {}
    for law in NOISE:
        nulls = np.stack([trial[law] for _, trial in fits])
        mask = (results.tier == "benchmark").to_numpy()
        for cut, use in [("all", np.ones(len(fits), bool)), ("bench", mask)]:
            arr = nulls[use]
            if len(arr) == 0:
                continue
            p, adj, global_p = paired(results.loc[use, "score"].to_numpy(), arr)
            if cut == "all":
                results[law + "_source"] = p
            results.loc[use, law + "_" + cut] = global_p
            results.loc[use, law + "_rank_" + cut] = adj
            maximum = arr.max(axis=0)
            q = np.quantile(maximum, 0.99, method="higher")
            summary[law + "_" + cut + "_99"] = float(q)
            if cut == "all":
                # For the union with sub-day periods these probabilities
                # cannot decrease. Apply the bound to the unchanged score.
                sub = results.subday_score_upper.to_numpy()
                results[law + "_subday_floor"] = (1 + (maximum[:, None] >= sub).sum(axis=0)) / (
                    len(maximum) + 1
                )
    table = results.sort_values("score", ascending=False)
    table.to_csv(out / (name + ".csv"), index=False, float_format="%.10g")
    summary["sources"] = len(table)
    summary["benchmarks"] = int(sum(mask))
    summary["both_below_1pct"] = int(((table.wild_all < 0.01) & (table.gaussian_all < 0.01)).sum())
    summary["subday_unresolved"] = int(
        ((table.wild_subday_floor < 0.01) & (table.gaussian_subday_floor < 0.01)).sum()
    )
    return summary


def process(root, out, meta, samples, shared, offline, n):
    catalog = orbit_table(root)
    fits = []
    residuals = []
    for _, stars, series, groups in merged(root, meta, samples, shared, offline):
        for t in stars.sort_values("source_id").itertuples():
            sid = t.source_id
            if sid not in series or not np.isfinite(t.mass_for_sim_mj):
                continue
            result = fit(root, t, series[sid], groups[sid], n)
            fits.append(result)
            if sid in catalog.index and catalog.loc[sid].period <= 300:
                o = catalog.loc[sid]
                sample = (
                    series[sid][0],
                    3 if "Jerk" in o.solution_type else 2,
                    (o.period, o.eccentricity, o.t_periastron),
                )
                result = fit(root, t, sample, groups[sid], n)
            residuals.append(result)
            print("Optimised angular limit", len(fits), t.name, flush=True)
    summaries = {
        k: combine(out, k, v) for k, v in [("optimal", fits), ("optimal_residuals", residuals)]
    }
    (out / "optimal.json").write_text(json.dumps(summaries, indent=2) + "\n")
