"""Stability of the 2M1510 feature under new reference-star choices.

Keep the original ranking fixed. Sets B and C are disjoint from the original
set and each other. The target data, scan law and sky field are the same.
This is a reduction diagnostic, not independent discovery evidence.
"""
import json

import numpy as np
import pandas as pd

from catalog import table
from download import chunks, epochs, get
from epochs import design, read_file, select
from fields import controls, field_batches, nearest
from followup import WIDE, local
from physical import clipped
from robust import calibration_terms, fit_band, held_out
from search import Scan, score, wave
from survey import SEED

SETS = ("A", "B", "C", "BC", "ABC")
N_SUBSETS = 128


def batches(root):
    ids = controls(root, "1510", 48).source_id.tolist()
    if len(set(ids)) != 48:
        raise ValueError("Need 48 distinct comparisons")
    return {f"extra1510_{j}": batch for j, batch in enumerate(chunks(ids[16:], 8))}


def files(root, offline):
    return [get(root, key, epochs(ids), offline, ids) for key, ids in batches(root).items()]


def reference_matrix(root, d):
    fileset = {**field_batches(root, "1510"), **batches(root)}
    allobs = pd.concat([read_file(root / (k + ".csv"))[0] for k in fileset])
    stars, offsets = [], []
    for j, c in enumerate(controls(root, "1510", 48).itertuples()):
        v, state = select(allobs[allobs.source_id == c.source_id].sort_values("day"), 2)
        a = np.full(len(d), np.nan)
        if state == "single":
            m = Scan(v, design(v), build=False)
            i, h = nearest(d, v)
            a[i] = m.z[h] * m.sigma[h]
        offsets.append(a)
        stars.append(
            dict(
                source_id=c.source_id,
                rank=j + 1,
                ensemble="ABC"[j // 16],
                visits=len(v),
                choice=state,
                matches=np.isfinite(a).sum(),
                g=c.phot_g_mean_mag,
                g_rp=c.colour,
                sep_arcsec=c.sep_arcsec,
            )
        )
    return np.array(offsets), pd.DataFrame(stars)


def subtract(d, shifts):
    n = np.isfinite(shifts).sum(axis=0)
    keep = n >= 5
    a = shifts[:, keep]
    v = d.loc[keep].copy()
    shift = np.nanmedian(a, axis=0)
    err = 1.2533 * 1.4826 * np.nanmedian(abs(a - shift), axis=0) / np.sqrt(n[keep])
    v["y"] -= shift
    v["sigma"] = np.hypot(v.sigma, err)
    return v.reset_index(drop=True), keep


def compare(root, out, meta, samples, offline, n_sub=N_SUBSETS):
    manifests = files(root, offline)
    (out / "extra_provenance.json").write_text(json.dumps(manifests, indent=2) + "\n")
    d = samples[WIDE][0]
    t = meta.loc[meta.source_id == WIDE].iloc[0]
    shortlist = table(out, "followup_details").set_index("source_id").loc[WIDE]
    target = shortlist.day
    nuisance = calibration_terms(d, root)
    mat, stars = reference_matrix(root, d)
    stars.to_csv(out / "reference_sets.csv", index=False, float_format="%.10g")
    candidate = np.where(stars.choice == "single")[0]
    configurations = [(key, np.flatnonzero(stars.ensemble.isin(list(key)))) for key in SETS]
    rng = np.random.default_rng([SEED, 1616])
    configurations.extend(
        (f"draw_{i+1}", np.sort(rng.choice(candidate, 16, replace=False))) for i in range(n_sub)
    )
    fits, folds, draws = [], [], []
    for label, idx in configurations:
        v, keep = subtract(d, mat[idx])
        for mode, x in [
            ("field", design(v)),
            ("field+instrument", np.column_stack([design(v), nuisance[keep]])),
        ]:
            s = Scan(v, x)
            limit, k, val = fit_band(s, t.mass_for_sim_mj, t.parallax_mas)
            close = abs(s.freq[k] - 1 / target) < 0.5 / s.span
            row = dict(
                source_id=WIDE,
                ensemble=label,
                variant=mode,
                n=len(v),
                peak_d=s.period[k],
                best_score=val,
                close=close,
            )
            if label not in SETS:
                row["ranks"] = " ".join(map(str, idx + 1))
                draws.append(row)
                continue
            a = local(s, target)
            gain = clipped(s.gain, s.alpha, limit)
            second = np.argmax(np.where(abs(s.freq - s.freq[k]) > 1 / s.span, gain, -1))
            r = Scan(v, np.column_stack([x, wave(v, shortlist.fast_day)]), build=False)
            theta = np.arctan2(v.u.to_numpy(), v.v.to_numpy())
            harmonics = np.column_stack(
                [x, np.sin(3 * theta), np.cos(3 * theta), np.sin(5 * theta), np.cos(5 * theta)]
            )
            q = Scan(v, harmonics, build=False)
            fits.append(
                dict(
                    **row,
                    n_reference=(stars.iloc[idx].choice == "single").sum(),
                    second_day=s.period[second],
                    second_score=score(gain[second] / s.chi, s.df0),
                    local_d=a["day"],
                    local_score=a["score"],
                    alpha_mas=a["alpha_mas"],
                    score_given_fast=r.fixed(target)["score"],
                    score_given_angle=q.fixed(target)["score"],
                )
            )
            for record in held_out(v, t.mass_for_sim_mj, t.parallax_mas, target, x):
                folds.append(dict(source_id=WIDE, ensemble=label, variant=mode, **record))
        if label in SETS:
            print("Reference set", label, fits[-2]["peak_d"], fits[-1]["peak_d"], flush=True)
    for name, rows in [
        ("reference_fits", fits),
        ("reference_splits", folds),
        ("reference_draws", draws),
    ]:
        pd.DataFrame(rows).to_csv(out / (name + ".csv"), index=False, float_format="%.10g")
