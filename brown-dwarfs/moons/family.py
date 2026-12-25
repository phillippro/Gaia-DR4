"""Paired, exploratory look-elsewhere check across four reduction choices.

Fit the same seven benchmark sources and complete grid in each reduction.
Under the grouped null share signs by system and time block. Under Gaussian
noise share standard normals by source and transit. This accounts only for
the specified four alternatives. Field offsets are conditioned on.
"""
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from calibrated import calibrated_null, corrected
from epochs import design
from followup import WIDE
from physical import benchmarks, capped_null, coefficients
from robust import calibration_terms, fit_band, held_out
from search import Scan, tail
from survey import NOISE, draw

MODELS = ("nominal", "instrument", "field", "field+instrument")


def paired(values, trials):
    """Use both max-score and min-p across models with max over stars inside.

    Put the observed maximum in the joint array before ranking. Count ties
    against detection at each stage. trials has shape (models, resamples).
    """
    values = np.asarray(values)
    trials = np.asarray(trials)
    if values.shape != (len(trials),) or trials.ndim != 2 or not np.isfinite(trials).all():
        raise ValueError("Bad trial maxima")
    if not np.isfinite(values).all():
        raise ValueError("Bad observed maxima")
    together = np.column_stack((values, trials))
    ranks = rankdata(-together, method="max", axis=1)
    min_rank = ranks.min(axis=0)
    p = ranks[:, 0] / together.shape[1]
    adjusted = np.mean(min_rank[None, :] <= ranks[:, 0, None], axis=1)
    max_scores = trials.max(axis=0)
    return p, adjusted, np.array([tail(max_scores, v) for v in values])


def one(root, t, d, shared, shifts, name, draws):
    sid = t.source_id
    if name.startswith("field"):
        data, keep = corrected(d, shifts[shifts.source_id == sid])
    else:
        data, keep = d, np.ones(len(d), bool)
    sys, group, nb = shared[sid]
    x = design(data)
    if "instrument" in name:
        x = np.column_stack([x, calibration_terms(data, root)])
    s = Scan(data, x)
    limit, j, val = fit_band(s, t.mass_for_sim_mj, t.parallax_mas)
    trials = calibrated_null(root, s, t, limit, (sys, group[keep], nb), draws, name)
    if not keep.all():
        # The default RNG would assign the next deviate to a missing visit.
        # Match the actual parent visit index for the paired calculation.
        parent = Scan(d, design(d), build=False)
        raw = draw(parent, sid, shared[sid], "gaussian", draws, stage=965)
        raw = raw[keep] * (s.scale / parent.scale)
        trials["gaussian"] = capped_null(s, coefficients(s), limit, raw)
    row = dict(
        source_id=sid,
        name=t.name,
        variant=name,
        n=len(data),
        grid_day=s.period[j],
        score=val,
        alpha_mas=min(s.alpha[j], limit[j]),
        at_cap=s.alpha[j] >= limit[j],
        n_null=draws,
    )
    for k in NOISE:
        row[k + "_source"] = tail(trials[k], val)
    folds = []
    if sid == WIDE:
        folds = [
            dict(source_id=sid, name=t.name, variant=name, **r)
            for r in held_out(data, t.mass_for_sim_mj, t.parallax_mas, 82.26734267, x)
        ]
    return row, trials, folds


def compare_models(root, out, meta, samples, shared, draws, prime=False):
    shifts = (
        None
        if prime
        else pd.read_csv(out / "control_shifts.csv", dtype={"source_id": str, "transit_id": str})
    )
    records, nulls, folds = [], {}, []
    for t in benchmarks(meta).itertuples():
        sid = t.source_id
        d, order, orbit = samples[sid]
        if order != 2 or orbit is not None:
            raise ValueError(f"Check nuisance model for {sid}")
        for name in MODELS[:2] if prime else MODELS:
            row, trials, cv = one(root, t, d, shared, shifts, name, draws)
            nulls[name, sid] = trials
            records.append(row)
            folds.extend(cv)
            print("Paired", t.name, name, row["grid_day"], flush=True)
    if prime:
        return
    stars = pd.DataFrame(records)
    best = stars.loc[stars.groupby("variant").score.idxmax()].set_index("variant").loc[list(MODELS)]
    best = best.copy()
    for k in NOISE:
        joint = np.array(
            [
                np.maximum.reduce([v[k] for (model, sid), v in nulls.items() if model == m])
                for m in MODELS
            ]
        )
        for m, trial in zip(MODELS, joint):
            sub = stars.variant == m
            stars.loc[sub, k + "_bench"] = [tail(trial, v) for v in stars.loc[sub, "score"]]
            stars.loc[sub, k + "_99"] = np.quantile(trial, 0.99, method="higher")
        p, adj, maximum = paired(best.score.to_numpy(), joint)
        best[k + "_bench"] = p
        best[k + "_minp"] = adj
        best[k + "_maxscore"] = maximum
        best[k + "_bonferroni"] = np.minimum(1, len(MODELS) * p)
    stars.to_csv(out / "paired_search.csv", index=False, float_format="%.10g")
    best.reset_index().to_csv(out / "paired_models.csv", index=False, float_format="%.10g")
    pd.DataFrame(folds).to_csv(out / "paired_folds.csv", index=False, float_format="%.10g")
