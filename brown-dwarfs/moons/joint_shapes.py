"""Eccentric fits to one component with two sky tracks and one parallax.

Use exactly the visits, binary nuisance fits, grids and noise realizations of
the shared-parallax circular search. Compare each orbit to its primary-subtracted
signal at the same phase, without searching the differences for a new period.
"""
import argparse
import json
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import resolved
import survey_shapes
import unified
from catalog import table
from download import ROOT
from eccentric import SHAPES
from epochs import blocks
from long_sensitivity import WINDOWS
from orbit_limit import basis, calibrate
from search import dark_mass, reflex
from survey import N_NULL, NOISE


def bank(root, key, scan, group, n, limits):
    """Store 13 measured fits and the paired draw-by-draw maxima across them."""
    path = survey_shapes.cache_path(root, key, scan, group, n, limits)
    if not path.exists():
        result = survey_shapes.evaluate(root, key, scan, group, n, limits, False)
        with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".part.npz", delete=False) as f:
            np.savez(f, **result)
        Path(f.name).replace(path)
    with np.load(path, allow_pickle=False) as data:
        fits = data["fits"]
        maxima = {k: data[k] for k in NOISE}
    if fits.shape != (len(SHAPES), 9 + len(NOISE)) or not np.isfinite(fits).all():
        raise ValueError("Incomplete joint shape grid")
    circular = calibrate(root, scan, key, group, n, limits, basis(scan))
    for k in NOISE:
        if maxima[k].shape != (n,) or not np.isfinite(maxima[k]).all():
            raise ValueError("Bad joint null")
        if np.any(maxima[k] + 1.0e-9 < circular[k]):
            raise ValueError("Joint draws omit the circular control")
    return fits, maxima


def measured(job):
    root, t, frames, options, n = job
    sid, ref = t["source_id"], t["companion_id"]
    h, par = t["host_mj"], t["parallax_mas"]
    cap = min(0.3 * h, 13.0)
    s, _ = resolved.stack(frames, options, sid)
    span = float(np.ptp(frames[sid].day.to_numpy()))
    labels = blocks(s.t)
    key = min(int(sid), int(ref))
    group = (key, labels, int(labels[-1] + 1))
    cache = root / "joint" / sid
    cache.mkdir(exist_ok=True, parents=True)
    info, diff = resolved.contrast_data(frames, options, sid, ref)
    result = []
    for window in WINDOWS:
        resolved.grid(s, span, window)
        limits = reflex(s.period, cap, h, par)
        fits, maxima = bank(cache, str(key), s, group, n, limits)
        forms = []
        for (e, ph), item in zip(SHAPES, fits):
            j = int(item[0])
            p = float(s.period[j])
            size = item[3]
            row = dict(
                source_id=sid,
                companion_id=ref,
                name=t["name"],
                tier=t["tier"],
                formal_pair=t["formal_pair"],
                host_mj=h,
                parallax_mas=par,
                cap_mj=cap,
                visits=len(frames[sid]),
                reference_visits=len(frames[ref]),
                n_null=n,
                dof=s.df0,
                groups=group[2],
                span_d=span,
                window=window,
                grid_size=len(s.freq),
                grid_day=p,
                ecc=e,
                phase=ph,
                score=item[2],
                gain=item[1],
                axis_mas=size,
                limit_mas=limits[j],
                at_cap=size >= limits[j] * (1.0 - 1.0e-7),
                dark_mj=dark_mass(p, size, h, par),
                edge=j in (0, len(s.freq) - 1),
                near_annual=abs(1 / p - 1 / 365.25) < 0.5 / span,
                max_steps=int(item[4]),
                A=item[5],
                F=item[6],
                B=item[7],
                G=item[8],
                **info,
            )
            for k, law in enumerate(NOISE):
                row[law + "_fixed_shape"] = item[9 + k]
            if diff is not None:
                fixed = diff.fixed(p, e, -p * ph)
                row.update(joint_diff_score=fixed["score"], joint_diff_mas=fixed["alpha_mas"])
            forms.append(row)
        result.append((forms, maxima))
    best = max((r for forms, _ in result for r in forms), key=lambda r: r["score"])
    print(
        "Joint ellipses",
        sid,
        t["name"],
        *(
            round(float(best[k]), 5)
            for k in ("grid_day", "ecc", "phase", "score", "axis_mas", "dark_mj")
        ),
        best.get("joint_diff_score", "-"),
        flush=True,
    )
    return result


def summarize(out, runs):
    runs.sort(key=lambda run: run[0][0][0]["source_id"])
    previous = table(out, "expanded_joint").set_index(["source_id", "window"])
    records = []
    full = []
    for run in runs:
        for forms, sims in run:
            control = forms[0]
            row = previous.loc[(control["source_id"], control["window"])]
            np.testing.assert_allclose(
                [
                    control[k]
                    for k in (
                        "score",
                        "grid_day",
                        "axis_mas",
                        "visits",
                        "reference_visits",
                        "groups",
                        "dof",
                    )
                ],
                [
                    row.score,
                    row.grid_day,
                    row.axis_mas,
                    row.visits,
                    row.reference_visits,
                    row.groups,
                    row.dof,
                ],
                rtol=1.0e-7,
            )
            for law in NOISE:
                if control[law + "_fixed_shape"] != row[law + "_source"]:
                    raise ValueError("Shared-parallax circular control differs")
            records.append((max(forms, key=lambda r: r["score"]), sims))
            full.extend(forms)
    if len(records) != len(previous):
        raise ValueError("Incomplete joint runs")
    grid = pd.DataFrame(full)
    grid.to_csv(out / "joint_shape_grid.csv", index=False, float_format="%.10g")
    report = dict(templates=len(SHAPES), total_grid_points=int(grid.grid_size.sum()))
    for tag, formal in [("joint_shapes", False), ("joint_shapes_formal", True)]:
        report[tag] = unified.pool(out, tag, records, formal)
    (out / "joint_shapes.json").write_text(json.dumps(report, indent=2) + "\n")


def jobs_for(root, out, n):
    _, core = resolved.load_jobs(root, out, n)
    _, _, extra = unified.additional_jobs(root, out, n)
    jobs = unified.paired_jobs(core + extra)
    if len(jobs) != 124 or sum(bool(t["formal_pair"]) for _, t, _, _, _ in jobs) != 57:
        raise ValueError("Check shared-parallax selection")
    return sorted(
        jobs, key=lambda job: (-sum(len(frame) for frame in job[2].values()), job[1]["source_id"])
    )


def process(root, out, n, workers=1):
    jobs = jobs_for(root, out, n)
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
