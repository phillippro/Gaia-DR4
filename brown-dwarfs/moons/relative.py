"""Blind search of Gaia target minus reference astrometry, once per distinct pair.

A differential detection cannot by itself identify the moving component.
The selected ID defines the sign, epoch grid and conditional amplitude scale.
No measured period or amplitude is used in choosing that ID.
"""
import argparse
import json
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import joint_shapes
import resolved
import unified
from download import ROOT
from eccentric import SHAPES
from epochs import YEAR, blocks
from long_sensitivity import WINDOWS
from orbit_limit import basis, calibrate
from search import dark_mass, reflex, tail
from survey import N_NULL, NOISE


def direction(job):
    _, t, frames, _, _ = job
    h = t["host_mj"]
    limit = reflex(YEAR, min(0.3 * h, 13), h, t["parallax_mas"])
    return (-limit, -len(frames[t["source_id"]]), int(t["source_id"]))


def distinct(jobs):
    """Choose the more generous scale for two tested stars at one separation."""
    by_pair = defaultdict(list)
    for job in jobs:
        t = job[1]
        by_pair[tuple(sorted([t["source_id"], t["companion_id"]]))].append(job)
    for pair, choices in sorted(by_pair.items()):
        if (
            len(choices) > 2
            or len({j[1]["source_id"] for j in choices}) != len(choices)
            or len({bool(j[1]["formal_pair"]) for j in choices}) != 1
        ):
            raise ValueError("Check pair " + str(pair))
        yield min(choices, key=direction), len(choices)


def prepare(entry):
    (root, t, frames, options, n), count = entry
    sid, ref = t["source_id"], t["companion_id"]
    info, s = resolved.contrast_data(frames, options, sid, ref)
    data = dict(
        source_id=sid,
        companion_id=ref,
        name=t["name"],
        formal_pair=t["formal_pair"],
        directions=count,
        visits=len(frames[sid]),
        reference_visits=len(frames[ref]),
        **info
    )
    if s is None:
        return data, None
    a, b, _ = resolved.unambiguous(frames[sid], frames[ref])
    delta = (a.day.to_numpy() - b.day.to_numpy()) * 86400.0
    mismatch = np.hypot(a.u.to_numpy() - b.u.to_numpy(), a.v.to_numpy() - b.v.to_numpy())
    data.update(
        max_gap_seconds=np.max(np.abs(delta)),
        max_axis_difference=np.max(mismatch),
        span_d=float(np.ptp(s.t)),
        n_null=n,
        scale=s.scale,
        chi2=s.chi,
        groups=int(blocks(s.t)[-1]) + 1,
        host_mj=t["host_mj"],
        cap_mj=min(0.3 * t["host_mj"], 13.0),
        parallax_mas=t["parallax_mas"],
    )
    return data, (s, a, b)


def visit_table(s, a, b, labels):
    clean = s.z * s.sigma
    return pd.DataFrame(
        dict(
            source_id=a.source_id,
            companion_id=b.source_id,
            transit_id=a.transit_id,
            reference_transit_id=b.transit_id,
            tcb_days_j2010=a.day,
            reference_days_j2010=b.day,
            scan_e=a.u,
            scan_n=a.v,
            group7=labels,
            any_multipeak=a.multi | b.multi,
            raw_difference_mas=a.y - b.y,
            correction_mas=s.data.y - (a.y - b.y),
            sigma_mas=s.sigma,
            leverage=s.h,
            null_residual_mas=clean,
        )
    )


def measured(entry):
    (root, t, frames, options, n), _ = entry
    info, series = prepare(entry)
    if series is None:
        return info, None, []
    s, a, b = series
    sid, ref = info["source_id"], info["companion_id"]
    labels = blocks(s.t)
    group = (min(int(sid), int(ref)), labels, info["groups"])
    visits = visit_table(s, a, b, labels)
    folder = root / "relative" / sid
    folder.mkdir(exist_ok=True, parents=True)
    h, cap, par = info["host_mj"], info["cap_mj"], info["parallax_mas"]
    records = []
    for window in WINDOWS:
        resolved.grid(s, info["span_d"], window)
        limit = reflex(s.period, cap, h, par)
        fits, maxima = joint_shapes.bank(folder, sid, s, group, n, limit)
        circ = calibrate(folder, s, sid, group, n, limit, basis(s))
        forms = []
        for (e, ph), item in zip(SHAPES, fits):
            j = int(item[0])
            p = float(s.period[j])
            axis = item[3]
            row = dict(
                **info,
                window=window,
                grid_size=len(s.freq),
                grid_day=p,
                ecc=e,
                phase=ph,
                score=item[2],
                gain=item[1],
                axis_mas=axis,
                limit_mas=limit[j],
                at_cap=axis >= limit[j] * (1.0 - 1.0e-7),
                dark_mj=dark_mass(p, axis, h, par),
                edge=j in (0, len(s.freq) - 1),
                near_annual=abs(1 / p - 1 / YEAR) < 0.5 / info["span_d"],
                max_steps=int(item[4]),
                A=item[5],
                F=item[6],
                B=item[7],
                G=item[8]
            )
            row.update({law + "_fixed_shape": item[9 + k] for k, law in enumerate(NOISE)})
            forms.append(row)
        for law in NOISE:
            if forms[0][law + "_fixed_shape"] != tail(circ[law], forms[0]["score"]):
                raise ValueError("Relative circular control differs")
        records.append((forms, circ, maxima))
    best = max((r for forms, _, _ in records for r in forms), key=lambda r: r["score"])
    p = float(best["grid_day"])
    orbit = resolved.shape(s.data, (p, best["ecc"], -best["phase"] * p)) @ np.array(
        [best[k] for k in "AFBG"]
    )
    offset = s.resid(orbit / s.sigma)
    residual = s.z - offset
    visits["phase"] = (s.t / p) % 1.0
    visits["orbital_al_mas"] = orbit
    visits["projected_orbit_mas"] = offset * s.sigma
    visits["residual_mas"] = residual * s.sigma
    visits["gain"] = s.z ** 2 - residual ** 2
    np.testing.assert_allclose(visits.gain.sum(), best["gain"], rtol=1.0e-8, atol=1.0e-8)
    print(
        "Relative orbits",
        sid,
        t["name"],
        info["matched"],
        *(
            round(float(best[k]), 5)
            for k in ("grid_day", "ecc", "phase", "score", "axis_mas", "dark_mj")
        ),
        flush=True
    )
    return info, visits, records


def summarize(out, runs):
    runs.sort(key=lambda item: item[0]["source_id"])
    inputs = pd.DataFrame([r[0] for r in runs])
    if len(inputs) != 108 or sum(inputs.directions) != 124:
        raise ValueError("Unexpected relative sample")
    inputs.to_csv(out / "relative_inputs.csv", index=False, float_format="%.10g")
    visits = pd.concat([v for _, v, _ in runs if v is not None], ignore_index=True)
    visits.to_csv(out / "relative_visits.csv", index=False, float_format="%.14g")
    full, circular, eccentric = [], [], []
    for _, _, records in runs:
        for forms, circ, all_shapes in records:
            circular.append((forms[0], circ))
            eccentric.append((max(forms, key=lambda r: r["score"]), all_shapes))
            full.extend(forms)
    grid = pd.DataFrame(full)
    grid.to_csv(out / "relative_shape_grid.csv", index=False, float_format="%.10g")
    report = dict(
        templates=len(SHAPES),
        total_grid_points=int(grid.grid_size.sum()),
        matched_visits=len(visits),
    )
    for stem, data in [("relative", circular), ("relative_shapes", eccentric)]:
        for suffix, formal in [("", False), ("_formal", True)]:
            name = stem + suffix
            report[name] = unified.pool(out, name, data, formal)
    (out / "relative.json").write_text(json.dumps(report, indent=2) + "\n")


def process(root, out, n, workers=1):
    jobs = list(distinct(joint_shapes.jobs_for(root, out, n)))
    jobs.sort(key=lambda item: -sum(len(v) for v in item[0][2].values()))
    print(len(jobs), "distinct pairs", flush=True)
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            runs = list(pool.map(measured, jobs))
    else:
        runs = list(map(measured, jobs))
    summarize(out, runs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    process(args.cache, args.out, N_NULL, args.workers)
