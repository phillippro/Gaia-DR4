"""Locate a relative signal and check the two short-period leads without reusing held-out velocities."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import attribution
import joint_shapes
import relative
import resolved
from catalog import table
from download import ROOT
from eccentric_checks import fixed, predict, train
from epochs import blocks, design
from followup import B16, WIDE
from robust import split_ccds
from search import Scan
from survey import N_NULL

FOCUS = (WIDE, B16)


def correct_fold(frames, options, sid, ref, a, b, keep):
    """Recompute the small scan/time correction with no held-out reference visits."""
    other = frames[ref]
    t = other.day.to_numpy()
    good = np.ones(len(t), bool)
    if not keep.all():
        omit = b.day.to_numpy()[~keep]
        good = (t < min(omit) - 7.0) | (t > max(omit) + 7.0)
    x = resolved.motion(other, *options[ref]) / other.sigma.to_numpy()[:, None]
    y = other.y.to_numpy() / other.sigma.to_numpy()
    params, _, rank, _ = np.linalg.lstsq(x[good], y[good], rcond=None)
    if rank < x.shape[1]:
        raise ValueError("Insufficient comparison data")
    order = max(options[sid][0], options[ref][0], 2)
    count = 2 * options[ref][0] + 3
    diff = design(b, order)[:, :count] - design(a, order)[:, :count]
    correction = diff @ params[:count]
    return a.assign(y=a.y - b.y + correction, sigma=np.hypot(a.sigma, b.sigma)), int(good.sum())


def holdout(entry):
    (root, meta, frames, options, _), _ = entry
    info, (s, a, b) = relative.prepare(entry)
    sid, ref = info["source_id"], info["companion_id"]
    h, par = info["host_mj"], info["parallax_mas"]
    rv = table(ROOT, "nirspec") if sid == WIDE else None
    group = blocks(a.day.to_numpy())
    # Use the whole-data fit only to label the band after period selection.
    original = None
    for fold, part in enumerate([[]] + list(np.array_split(np.unique(group), 5))):
        keep = ~np.isin(group, part)
        data, nref = correct_fold(frames, options, sid, ref, a, b, keep)
        if not fold:
            np.testing.assert_allclose(data.y, s.data.y, atol=1.0e-10)
        fit = train(root, data[keep], s.x[keep], h, par)
        if not fold:
            original = fit["day"]
        span = np.ptp(data.day.to_numpy()[keep])
        row = dict(
            source_id=sid,
            companion_id=ref,
            name=meta["name"],
            fold=fold,
            n_train=int(keep.sum()),
            n_test=int((~keep).sum()),
            n_ref_correction=nref,
            train_span=span,
            near_full=abs(1.0 / fit["day"] - 1.0 / original) < 0.5 / span,
            **fit,
            **predict(data, s.x, keep, fit, par, rv)
        )
        print(
            "Relative holdout",
            sid,
            fold,
            round(fit["day"], 4),
            row.get("gain"),
            row.get("span_kms"),
            flush=True,
        )
        yield row


def folds(root, entries):
    rows = []
    for sid in FOCUS:
        rows.extend(holdout(entries[sid]))
    return pd.DataFrame(rows)


def columns(scans, peak):
    """Project the very same signed four-coefficient motion onto each series."""
    for view, s in scans.items():
        if s is None:
            raise ValueError("Missing view " + view)
        yield dict(view=view, **fixed(s, peak))


def process(root, out, n=N_NULL):
    jobs = joint_shapes.jobs_for(root, out, n)
    entries = {j[0][1]["source_id"]: j for j in relative.distinct(jobs)}
    joined = table(out, "joint_shapes")
    joint = joined[joined.winner].set_index("source_id")
    pairs = table(out, "relative_shapes")
    pair = pairs[pairs.winner].set_index("source_id")
    rows = []
    for sid in sorted(pair.index):
        entry = entries[sid]
        (_, t, frames, options, _), _ = entry
        info, (s, _, _) = relative.prepare(entry)
        ref = info["companion_id"]
        scans = {
            "target": Scan(frames[sid], resolved.motion(frames[sid], *options[sid]), build=False),
            "reference": Scan(
                frames[ref], resolved.motion(frames[ref], *options[ref]), build=False
            ),
            "difference": s,
        }
        if sid in FOCUS:
            parts = {k: split_ccds(root, frame) for k, frame in frames.items()}
            for j, subset in enumerate(["AF1-4", "AF6-9"]):
                smaller = {k: part[j].reset_index(drop=True) for k, part in parts.items()}
                scans[subset] = resolved.contrast_data(smaller, options, sid, ref)[1]
        for origin, peak in [("joint", joint.loc[sid]), ("relative", pair.loc[sid])]:
            common = dict(source_id=sid, companion_id=ref, name=t["name"], origin=origin)
            if sid == WIDE:
                template = dict(
                    day=peak.grid_day,
                    ecc=peak.ecc,
                    phase=peak.phase,
                    **{k: peak[k] for k in "AFBG"}
                )
                common.update(
                    predict(
                        s.data,
                        s.x,
                        np.ones(len(s.t), bool),
                        template,
                        info["parallax_mas"],
                        table(ROOT, "nirspec"),
                    )
                )
            for row in columns(scans, peak):
                if row["view"] == "difference":
                    if origin == "relative":
                        np.testing.assert_allclose(
                            row["same_gain"], peak.gain, rtol=2.0e-6, atol=1.0e-6
                        )
                    else:
                        np.testing.assert_allclose(
                            row["free_score"], peak.joint_diff_score, rtol=1.0e-5, atol=1.0e-6
                        )
                rows.append(dict(**common, **row))
    pd.DataFrame(rows).to_csv(out / "pair_transfer.csv", index=False, float_format="%.10g")
    cv = folds(root, entries)
    for r in cv[cv.fold == 0].itertuples():
        p = pair.loc[r.source_id]
        np.testing.assert_allclose(
            [r.day, r.ecc, r.phase, r.train_score],
            [p.grid_day, p.ecc, p.phase, p.score],
            rtol=1.0e-7,
        )
    cv.to_csv(out / "relative_holdout.csv", index=False, float_format="%.10g")
    attribution.process(entries, pair, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    args = p.parse_args()
    process(args.cache, args.out)
