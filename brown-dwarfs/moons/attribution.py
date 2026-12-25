"""Identify the source of a long relative displacement.

The follow-up selects interesting pairs using the relative peak, then forecasts
each source independently without using that peak's parameters. The forecasts
are diagnostics on the same sample, not a new search for significance.
"""
import numpy as np
import pandas as pd

import relative
import resolved
from eccentric import SHAPES
from epochs import EPOCH, blocks
from search import angular, orbit_xy, score

SDSS = "1566378730380179712"
J17 = "4111704752338441856"
L347 = "6659099681507716736"


def schedule(frames, sid, ref):
    """Form groups on the union of epochs. A reference-only visit can join two groups."""
    a = frames[sid].day.to_numpy()
    t = np.r_[a, frames[ref].day.to_numpy()]
    ix = np.argsort(t, kind="stable")
    labels = np.empty(len(t), int)
    labels[ix] = blocks(t[ix])
    return labels[: len(a)], labels[len(a) :]


def locations(frame, subset):
    indices = pd.Index(frame.transit_id).get_indexer(subset.transit_id)
    if np.any(indices < 0) or len(np.unique(indices)) != len(subset):
        raise ValueError("Unmatched or repeated transit")
    return indices


def search_bank(frame, span):
    """An unconstrained time model. Return the along-scan displacement at every epoch."""
    f0, f1 = 1.0 / (2.0 * span), 1.0 / 300.0
    nf = 1 + int(np.ceil(40.0 * span * (f1 - f0)))
    periods = 1.0 / np.linspace(f0, f1, nf)
    t = frame.day.to_numpy() - EPOCH
    u, v = frame[["u", "v"]].to_numpy().T
    orbit, tags = [], []
    for ecc, phase in SHAPES:
        cycles = np.remainder(t[None, :] / periods[:, None] + phase, 1.0)
        x, y = orbit_xy(EPOCH, 1.0, ecc, -cycles)
        orbit.append(np.stack([x * u, y * u, x * v, y * v], axis=-1))
        tags.extend((p, ecc, phase) for p in periods)
    return np.concatenate(orbit), tags


def solve(x, y):
    b, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    if rank != x.shape[1]:
        raise ValueError("Insufficient training coverage")
    return b


def predict_one(x, y, sigma, bank, keep):
    """Fit every candidate to one training series. Return errors on all visits.

    Rank with projected normal equations, then check the winner against a
    fresh joint least squares fit. Held-out measurements enter the prediction
    errors only. Visits on either side of a test interval can enter the fit.
    """
    model, tags = bank
    w = x[keep] / sigma[keep, None]
    z = y[keep] / sigma[keep]
    b0 = solve(w, z)
    r = z - w @ b0
    q = np.linalg.qr(w)[0]
    u = model[:, keep, :] / sigma[None, keep, None]
    v = u - q @ (q.T @ u)
    h = v.transpose(0, 2, 1)
    g = h @ r
    coeff = np.linalg.solve(h @ v, g[..., None])[..., 0]
    gain = np.sum(coeff * g, axis=1)
    j = np.argmax(gain)
    p, e, ph = tags[j]
    trial = np.column_stack([x, model[j]])
    b = solve(trial[keep] / sigma[keep, None], z)
    r1 = z - (trial[keep] / sigma[keep, None]) @ b
    np.testing.assert_allclose(r @ r - r1 @ r1, gain[j], rtol=2e-7, atol=2e-7)
    np.testing.assert_allclose(b[-4:], coeff[j], rtol=2e-5, atol=1e-5)
    result = dict(
        n_train=int(keep.sum()),
        grid_day=p,
        ecc=e,
        phase=ph,
        edge=p == tags[0][0] or p == tags[-1][0],
        axis_mas=angular(b[-4:])[0],
        n_grid=len(tags),
        chi_null=r @ r,
        chi_fit=r1 @ r1,
        **dict(zip("AFBG", b[-4:])),
    )
    return result, y - x @ b0, y - trial @ b


def summarize_errors(err, sigma):
    a0, a1, b0, b1 = err
    models = dict(null=a0 - b0, target=a1 - b0, reference=a0 - b1, both=a1 - b1)
    return {k: float(np.sum((v / sigma) ** 2)) for k, v in models.items()}


def fixed_diagnostic(scan, peak, motion):
    """Refit four unconstrained coefficients at the original relative frequency."""
    p = peak.grid_day
    wave = resolved.shape(scan.data, (p, peak.ecc, -p * peak.phase))
    z = scan.resid((scan.data.y.to_numpy() - motion) / scan.sigma)
    w = scan.resid(wave / scan.sigma[:, None])
    coef = solve(w, z)
    gain = np.sum((w @ coef) ** 2)
    return dict(
        axis_mas=angular(coef)[0],
        score=float(score(gain / (z @ z), scan.df0)),
        free_gain=gain,
        chi_null=z @ z,
    )


def model(frame, option, order):
    # Keep any catalogued inner orbit even in the linear-drift comparison.
    return resolved.motion(frame, order, option[1])


def crossfit(entry, peak):
    (_, meta, frames, options, _), _ = entry
    info, (scan, a, b) = relative.prepare(entry)
    sid, ref = info["source_id"], info["companion_id"]
    series = [frames[sid], frames[ref]]
    ix = [locations(frame, matched) for frame, matched in zip(series, [a, b])]
    g = schedule(frames, sid, ref)
    labels = g[0][ix[0]]
    np.testing.assert_array_equal(labels, g[1][ix[1]])
    times = np.concatenate([d.day.to_numpy() for d in series])
    banks = [search_bank(d, np.ptp(times)) for d in series]
    base = dict(source_id=sid, companion_id=ref, name=meta["name"])
    result, fits, predictions = [], [], []
    for order in [2, 1]:
        x = [model(frames[k], options[k], order) for k in (sid, ref)]
        for method, parts in [
            ("all", [np.array([], int)]),
            ("groups", [np.array([k]) for k in np.unique(labels)]),
            ("intervals", np.array_split(np.unique(labels), 5)),
        ]:
            common = dict(**base, order=order, method=method)
            err = np.full((4, len(a)), np.nan)
            fold = np.full(len(a), -1, int)
            for i, part in enumerate(parts):
                # For the chronological split, withhold unmatched groups between
                # test epochs as well as the groups containing matched visits.
                test = np.isin(labels, part) if len(part) else np.ones(len(a), bool)
                fold[test] = i
                for j, frame in enumerate(series):
                    keep = (
                        ((g[j] < part.min()) | (g[j] > part.max()))
                        if len(part)
                        else np.ones(len(frame), bool)
                    )
                    data, r0, r1 = predict_one(
                        x[j], frame.y.to_numpy(), frame.sigma.to_numpy(), banks[j], keep
                    )
                    take = ix[j][test]
                    if len(part) and keep[take].any():
                        raise ValueError("Held-out visit in training sample")
                    err[2 * j : 2 * j + 2, test] = np.stack((r0[take], r1[take]))
                    fits.append(
                        dict(
                            **common,
                            component=("target", "reference")[j],
                            fold=i,
                            n_test=len(take),
                            **data,
                        )
                    )
            if not np.isfinite(err).all() or np.any(fold < 0):
                raise ValueError("Incomplete predictions")
            a0, a1, b0, b1 = err
            cols = dict(
                **common,
                transit_id=a.transit_id,
                reference_transit_id=b.transit_id,
                group=labels,
                fold=fold,
                sigma_mas=scan.sigma,
                target_null=a0,
                target_fit=a1,
                reference_null=b0,
                reference_fit=b1,
            )
            predictions.append(pd.DataFrame(cols))
            losses = summarize_errors(err, scan.sigma)
            for source, motion in [
                ("null", np.zeros(len(a))),
                ("target", a0 - a1),
                ("reference", b1 - b0),
                ("both", (a0 - a1) - (b0 - b1)),
            ]:
                checks = fixed_diagnostic(scan, peak, motion)
                result.append(
                    dict(
                        **common,
                        model=source,
                        n=len(a),
                        folds=len(parts),
                        original_day=peak.grid_day,
                        original_ecc=peak.ecc,
                        original_phase=peak.phase,
                        error=losses[source],
                        improvement=1.0 - losses[source] / losses["null"],
                        **checks,
                    )
                )
            print(
                "Attribution",
                sid,
                order,
                method,
                *(round(losses[k], 2) for k in losses),
                *(round(x["score"], 3) for x in result[-4:]),
                flush=True,
            )
    return result, fits, predictions


def selected(pair):
    chosen = set(pair[(pair.score >= 6.0) & (pair.grid_day >= 300)].index)
    return sorted(chosen | {SDSS, J17, L347})


def process(entries, pair, out):
    summaries, rows, tests = [], [], []
    for sid in selected(pair):
        a, b, c = crossfit(entries[sid], pair.loc[sid])
        summaries.extend(a)
        rows.extend(b)
        tests.extend(c)
    for name, data in [
        ("attribution", pd.DataFrame(summaries)),
        ("attribution_fits", pd.DataFrame(rows)),
        ("attribution_visits", pd.concat(tests, ignore_index=True)),
    ]:
        data.to_csv(out / (name + ".csv"), index=False, float_format="%.14g")
