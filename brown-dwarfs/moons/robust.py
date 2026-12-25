"""Alias, scan-angle, block-width, and time-split checks on plausible scales.

These diagnostics follow inspection of the survey. They do not reset the
discovery threshold or create independent data for the candidates.
"""
import csv

import numpy as np
import pandas as pd

from catalog import table
from download import batches
from epochs import af, blocks, design
from followup import A17, B16, B91, DENIS, EB, WIDE
from long_checks import J05, J19
from physical import capped_null, clipped, coefficients
from search import Scan, null_design, reflex, score, tail, wave
from survey import SEED


def calibration_terms(d, root):
    sid = d.source_id.iloc[0]
    key = next(key for key, ids in batches().items() if sid in ids)
    with (root / (key + ".csv")).open(newline="") as f:
        rows = {q["transit_id"]: q for q in csv.DictReader(f) if q["source_id"] == sid}
    ac, zeta = np.array(
        [[float(rows[t][key]) for t in d.transit_id] for key in ("ac_rate", "zeta")]
    )
    return np.column_stack([np.ones(len(d)), ac, zeta, ac * zeta])


def split_ccds(root, d):
    """Split each published epoch into two disjoint groups of AF CCDs.

    Shared systematics remain. This tests consistency of the two halves,
    it does not double the sample size. Use at least two CCDs per half.
    """
    sid = d.source_id.iloc[0]
    key = next(key for key, ids in batches().items() if sid in ids)
    with (root / (key + ".csv")).open(newline="") as f:
        rows = {q["transit_id"]: q for q in csv.DictReader(f) if q["source_id"] == sid}
    halves = [[], []]
    for tid in d.transit_id:
        row = rows[tid]
        use = af(row["used_by_agis_al"], True)
        values = af(row["centroid_pos_al"])
        error = af(row["centroid_pos_error_al"])
        valid = use & np.isfinite(values) & np.isfinite(error) & (error > 0)
        sel = valid & (
            abs(values - np.median(values[valid])) <= 5 * np.hypot(error, np.median(error[valid]))
        )
        for j, which in enumerate((np.arange(9) < 4, np.arange(9) >= 5)):
            win = sel & which
            if win.sum() < 2:
                halves[j].append(np.nan)
            else:
                halves[j].append(np.average(values[win], weights=error[win] ** -2))
    ok = np.isfinite(halves).all(axis=0)
    # Same time, scan, colour and visit weights as the main analysis.
    return [d.assign(y=h).loc[ok] for h in halves]


def decoupling(d, root, p, p2):
    s = Scan(d, design(d), build=False)
    phase = wave(d, p)
    x = s.resid(phase / s.sigma[:, None])
    pred = x @ np.linalg.lstsq(x, s.z, rcond=None)[0]
    theta = np.arctan2(d.u, d.v)
    candidates = [
        ("competing period", wave(d, p2)),
        ("3 psi", design(d, harmonics=True)[:, -2:]),
        (
            "3 and 5 psi",
            np.column_stack(
                [np.sin(3 * theta), np.cos(3 * theta), np.sin(5 * theta), np.cos(5 * theta)]
            ),
        ),
        ("ac and zeta", calibration_terms(d, root)),
    ]
    results = []
    for name, m in candidates:
        a = s.resid(m / s.sigma[:, None])
        q = np.linalg.qr(a)[0]
        overlap = np.linalg.svd(np.linalg.qr(x)[0].T @ q, compute_uv=False)
        other = Scan(d, np.column_stack([design(d), m]), build=False)
        fit = other.fixed(p)
        results.append(
            dict(
                nuisance=name,
                alternate_period=p2 if name == "competing period" else np.nan,
                maximum_correlation=overlap[0],
                fitted_fraction=np.sum((q.T @ pred) ** 2) / (pred @ pred),
                gain_given=fit["gain"],
                score_given=fit["score"],
                alpha_given=fit["alpha_mas"],
            )
        )
    return results


def fit_band(s, mass, plx):
    limit = reflex(s.period, min(13.0, 0.3 * mass), mass, plx)
    gain = clipped(s.gain, s.alpha, limit)
    j = gain.argmax()
    return limit, j, score(gain[j] / s.chi, s.df0)


def held_out(d, mass, plx, trial, matrix=None):
    """Select a period and amplitudes without looking at each held-out block."""
    t = d.day.to_numpy()
    group = blocks(t)
    matrix = design(d) if matrix is None else matrix
    parts = np.array_split(np.unique(group), 5)
    rows = []
    for j, part in enumerate(parts, 1):
        test = np.isin(group, part)
        train = d.loc[~test]
        if len(train) < 18:
            continue
        s = Scan(train, matrix[~test])
        limit, k, val = fit_band(s, mass, plx)
        p = s.period[k]
        coeff = s.coeff[k] * min(1.0, limit[k] / s.alpha[k])
        predictions = []
        x, y = matrix / d.sigma.to_numpy()[:, None], d.y.to_numpy() / d.sigma.to_numpy()
        w = wave(d, p) / d.sigma.to_numpy()[:, None]
        for amp in [np.zeros_like(coeff), coeff]:
            b = np.linalg.lstsq(x[~test], (y - w @ amp)[~test], rcond=None)[0]
            err = (y - w @ amp - x @ b)[test]
            predictions.append(err @ err)
        rows.append(
            dict(
                fold=j,
                n_train=len(train),
                n_test=test.sum(),
                t_min=t[test].min(),
                t_max=t[test].max(),
                selected_day=p,
                train_score=val,
                close=abs(1 / p - 1 / trial) < 0.5 / s.span,
                null_error=predictions[0],
                wave_error=predictions[1],
                gain=predictions[0] - predictions[1],
            )
        )
    return rows


def robustness(root, out, meta, samples, catalog, draws=4999):
    details = table(out, "followup_details").set_index("source_id")
    long = table(out, "longer")
    rows, aliases, cv, splits, controls = [], [], [], [], []
    for sid in [WIDE, B16, A17, B91, J05, J19, DENIS]:
        t = meta.loc[meta.source_id == sid].iloc[0]
        d = samples[sid][0]
        sample = dict(name=t["name"], source_id=sid)
        if sid in details.index:
            p = details.loc[sid, "day"]
            p2 = details.loc[sid, "fast_day"]
        elif sid == DENIS:
            p = catalog.loc[sid, "period"]
        else:
            p = long.loc[(long.source_id == sid) & (long.test == "open"), "grid_day"].iloc[0]
        orbit = (
            (p, catalog.loc[sid, "eccentricity"], catalog.loc[sid, "t_periastron"])
            if sid == DENIS
            else (p, 0.0, 0.0)
        )
        first, second = split_ccds(root, d)
        for label, v in [
            ("all", d),
            ("AF1-4", first),
            ("AF6-9", second),
            ("AF difference", first.assign(y=first.y - second.y)),
        ]:
            r = Scan(v, design(v), build=False).fixed(*orbit)
            splits.append(dict(**sample, variant=label, n=len(v), **r))
        if sid not in details.index:
            continue
        aliases.extend(dict(**sample, trial=p, **r) for r in decoupling(d, root, p, p2))
        cv.extend(
            dict(**sample, trial=p, **r) for r in held_out(d, t.mass_for_sim_mj, t.parallax_mas, p)
        )
        if sid == WIDE:
            for h in (WIDE, EB):
                v = samples[h][0]
                a = Scan(v, design(v), build=False)
                for day in (20.897782, 20.897782 * 4, p, p2):
                    controls.append(dict(source_id=h, **a.fixed(day)))
        models = [
            ("nominal", design(d), [1.0, 7.0, 21.0]),
            (
                "3 psi and offset",
                np.column_stack([design(d, harmonics=True), np.ones(len(d))]),
                [7.0],
            ),
            ("ac and zeta", np.column_stack([design(d), calibration_terms(d, root)]), [7.0]),
        ]
        if sid == A17:
            o = catalog.loc[sid]
            models.append(
                (
                    "catalog jerk",
                    null_design(d, 3, (o.period, o.eccentricity, o.t_periastron)),
                    [7.0],
                )
            )
        for label, x, gaps in models:
            s = Scan(d, x)
            limit, j, val = fit_band(s, t.mass_for_sim_mj, t.parallax_mas)
            inv = coefficients(s)
            exact = s.fixed(p)
            for gap in gaps:
                idx = blocks(s.t, gap)
                rng = np.random.default_rng([SEED, 31, int(sid), int(gap)])
                noise = s.noise(rng, draws, "wild", group=(idx, idx[-1] + 1))
                null = capped_null(s, inv, limit, noise)
                rows.append(
                    dict(
                        **sample,
                        variant=label,
                        gap=gap,
                        blocks=idx[-1] + 1,
                        trial_d=p,
                        trial_score=exact["score"],
                        trial_alpha_mas=exact["alpha_mas"],
                        selected_day=s.period[j],
                        selected_score=val,
                        n_null=draws,
                        target_capped_fap=tail(null, val)
                    )
                )
        print("Robustness", t["name"], flush=True)
    for file, data in [
        ("resampling", rows),
        ("aliases", aliases),
        ("held_out", cv),
        ("ccd_split", splits),
        ("eb_checks", controls),
    ]:
        pd.DataFrame(data).to_csv(out / (file + ".csv"), index=False, float_format="%.10g")


def instrumental(root, out, meta, samples, shared, draws=9999):
    """Repeat the seven-source test with a common instrument model.

    A small single-target wild tail appeared with these nuisance columns.
    Account for all seven sources and the full search, and test the same
    statistic with the independent noise model. This remains post hoc.
    """
    from survey import NOISE, draw

    results, trial = [], {}
    for t in meta[meta.tier == "benchmark"].sort_values("source_id").itertuples():
        sid = t.source_id
        d = samples[sid][0]
        x = np.column_stack([design(d), calibration_terms(d, root)])
        s = Scan(d, x)
        inv = coefficients(s)
        limit, j, val = fit_band(s, t.mass_for_sim_mj, t.parallax_mas)
        trial[sid] = {}
        row = dict(
            source_id=sid,
            name=t.name,
            n=len(d),
            n_null=draws,
            peak_day=s.period[j],
            score=val,
            alpha_mas=min(s.alpha[j], limit[j]),
            free_alpha_mas=s.alpha[j],
            rms_null=s.rms,
            max_h=s.h.max(),
        )
        for kind in NOISE:
            noise = draw(s, sid, shared[sid], kind, draws, stage=361)
            null = capped_null(s, inv, limit, noise)
            trial[sid][kind] = null
            row[kind + "_fap"] = tail(null, val)
        print("Instrument", t.name, row["peak_day"], row["wild_fap"], flush=True)
        results.append(row)
    for k in NOISE:
        family = np.maximum.reduce([x[k] for x in trial.values()])
        for row in results:
            row[k + "_bench"] = tail(family, row["score"])
            row[k + "_99"] = np.quantile(family, 0.99, method="higher")
    pd.DataFrame(results).to_csv(out / "instrumental.csv", index=False, float_format="%.10g")
