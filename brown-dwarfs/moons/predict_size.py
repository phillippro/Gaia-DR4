"""Predict omitted matched measurements with and without satellite mass limits.

At every fold each model searches anew over all long periods, eccentricities,
phases and sky orientations. These are post-selection stability diagnostics.
"""
import numpy as np
import pandas as pd

import relative
from attribution import J17, L347, SDSS
from eccentric import SHAPES
from epochs import EPOCH, blocks
from orbit_limit import maxima
from pair_followup import correct_fold
from search import angular, orbit_xy, reflex

SELECTED = (SDSS, J17, L347)
MODELS = ["null", "one", "nominal", "envelope", "free"]


def bank(data):
    """The full one-cycle grid, defined by timing alone before holding out rows."""
    t = data.day.to_numpy() - EPOCH
    span = np.ptp(t)
    nf = int(np.ceil(40 * span * (1 / 300.0 - 1 / span))) + 1
    p = 1.0 / np.linspace(1 / span, 1 / 300.0, nf)
    u, v = data[["u", "v"]].to_numpy().T
    tags, designs = [], []
    for e, ph in SHAPES:
        a, b = orbit_xy(EPOCH, 1.0, e, -np.remainder(t[None, :] / p[:, None] + ph, 1.0))
        designs.append(np.stack([u * a, u * b, v * a, v * b], axis=-1))
        tags.extend((d, e, ph) for d in p)
    return np.array(tags), np.concatenate(designs)


def select(x, y, matrix, limits):
    """Whitened training data only. Profile the baseline for every trial."""
    q = np.linalg.qr(x)[0]
    z = y - q @ (q.T @ y)
    projected = matrix - q @ (q.T @ matrix)
    basis, r = np.linalg.qr(projected)
    sv = np.linalg.svd(r, compute_uv=False)
    if np.min(sv[:, -1] / sv[:, 0]) < 1.0e-7:
        raise ValueError("Singular training orbit")
    coordinates = basis.transpose(0, 2, 1) @ z
    gain = np.sum(coordinates ** 2, axis=1)
    free = int(np.argmax(gain))
    top = sv[:, 0] ** 2
    momentum = (sv[:, 0] - sv[:, -1]) / (sv[:, 0] + sv[:, -1])
    # Starting at the unconstrained maximum avoids needless optimisation.
    rank = np.r_[free, np.delete(np.arange(len(gain)), free)]
    cases = dict(null=(0, np.zeros(4), 0.0))
    for name, limit in limits.items():
        values, indices, coeff, _ = maxima(
            coordinates[rank, :, None], r[rank], limit[rank], top[rank], momentum[rank], 1.0e-11
        )
        cases[name] = (int(rank[indices[0]]), coeff[0], values[0])
    cases["free"] = (free, np.linalg.solve(r[free], coordinates[free]), gain[free])
    if np.min(np.diff([cases[name][2] for name in MODELS])) < -1.0e-6:
        raise ValueError("Non-nested prediction fits")
    return cases


def predictions(job):
    (_, _, frames, options, _), _ = job
    info, (s, a, b) = relative.prepare(job)
    sid, ref = info["source_id"], info["companion_id"]
    x = s.x
    if max(2, options[sid][0], options[ref][0]) != 2 or info["host_mj"] != 50:
        raise ValueError("Unexpected long-signal baseline")
    group = blocks(s.t)
    tags, mat = bank(s.data)
    p = tags[:, 0]
    par = info["parallax_mas"]
    limits = dict(
        one=reflex(p, 1.0, 50.0, par),
        nominal=reflex(p, 13.0, 50.0, par),
        envelope=reflex(p, 13.0, 13 / 0.3, par),
    )
    w = mat / s.sigma[None, :, None]
    for method, parts in [
        ("all", [[]]),
        ("groups", [[k] for k in np.unique(group)]),
        ("intervals", np.array_split(np.unique(group), 5)),
    ]:
        for fold, part in enumerate(parts):
            train = ~np.isin(group, part)
            test = ~train if len(part) else train
            d, nref = correct_fold(frames, options, sid, ref, a, b, train)
            if not len(part):
                np.testing.assert_allclose(d.y, s.data.y, atol=1.0e-10)
            y = d.y.to_numpy() / s.sigma
            for order in [2, 1]:
                trend = (x if order == 2 else np.delete(x, [5, 6], axis=1)) / s.sigma[:, None]
                cases = select(trend[train], y[train], w[:, train], limits)
                null = None
                for model in MODELS:
                    k, c, gain = cases[model]
                    orbit = w[k] @ c
                    beta, _, rank, _ = np.linalg.lstsq(trend[train], (y - orbit)[train], rcond=None)
                    if rank != trend.shape[1]:
                        raise ValueError("Training baseline lost rank")
                    residual = y - orbit - trend @ beta
                    cost = np.sum(residual[train] ** 2)
                    if model == "null":
                        null = cost
                    np.testing.assert_allclose(null - cost, gain, rtol=1.0e-7, atol=1.0e-7)
                    day, e, ph = tags[k] if model != "null" else (np.nan,) * 3
                    axis = angular(c)[0]
                    cap = limits[model][k] if model in limits else np.nan
                    yield dict(
                        source_id=sid,
                        companion_id=ref,
                        name=info["name"],
                        order=order,
                        method=method,
                        fold=fold,
                        model=model,
                        n_train=int(train.sum()),
                        n_test=int(test.sum()),
                        n_ref=nref,
                        start_group=int(group[test].min()),
                        end_group=int(group[test].max()),
                        trial_count=len(tags) if model != "null" else 0,
                        grid_day=day,
                        ecc=e,
                        phase=ph,
                        axis_mas=axis,
                        limit_mas=cap,
                        at_cap=bool(axis >= cap * (1.0 - 1.0e-7)),
                        edge=bool(day == p[0] or day == p[-1]),
                        train_chi2=cost,
                        test_chi2=np.sum(residual[test] ** 2),
                        **dict(zip("AFBG", c))
                    )


def process(entries, out):
    rows = []
    for sid in SELECTED:
        rows.extend(predictions(entries[sid]))
    fits = pd.DataFrame(rows)
    summaries = []
    keys = ["source_id", "companion_id", "name", "order", "method"]
    for values, group in fits.groupby(keys, sort=False):
        loss = group.pivot(index="fold", columns="model", values="test_chi2")
        summary = dict(zip(keys, values))
        summary["folds"] = len(loss)
        for name in MODELS:
            summary[name + "_loss"] = loss[name].sum()
        d = loss.envelope - loss.free
        summary.update(
            free_gain=d.sum(),
            free_wins=int((d > 1.0e-7).sum()),
            envelope_wins=int((d < -1.0e-7).sum()),
            envelope_at_cap=int(group[group.model == "envelope"].at_cap.sum()),
            free_at_edge=int(group[group.model == "free"].edge.sum()),
        )
        summaries.append(summary)
    formats = dict(index=False, float_format="%.13g")
    fits.to_csv(out / "size_predictions.csv", **formats)
    pd.DataFrame(summaries).to_csv(out / "size_forecast.csv", **formats)
    print("Long-signal refits", len(fits), "with", len(summaries), "comparisons")
