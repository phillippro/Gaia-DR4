"""Search all three windows for eccentric and circular orbits on 93 hosts.

The trial set is the same as eccentric.py, including the circular template.
Use one simulated time series across every shape and window, including the
short-period catalogue orbits as nuisance terms. Cache maxima per window to
avoid saving the full simulation cubes.
"""
import argparse
import hashlib
import inspect
import json
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from catalog import orbit_table, table, targets
from combined import merged
from download import ROOT
from eccentric import SHAPES, SUPPLEMENT, ellipse
from long_sensitivity import WINDOWS, correct, with_known_orbit
from orbit_limit import best_fit, calibrate, simulate
from search import angular, dark_mass, reflex, score, tail
from survey import N_NULL, NOISE, SEED, draw, load_visits, model, prepare


def cache_path(root, sid, s, group, n, limit):
    """Hash all data, projection matrices, simulation and numerical dependencies."""
    h = hashlib.sha256()
    for name in ["survey", "search", "orbit_limit", "epochs", "eccentric"]:
        h.update((ROOT / (name + ".py")).read_bytes())
    h.update(inspect.getsource(evaluate).encode())
    h.update(sid.encode())
    for a in (
        np.array([SEED, n, group[0], group[2]], np.int64),
        group[1],
        s.t,
        s.freq,
        s.x,
        s.z,
        s.sigma,
        s.data[["u", "v"]].to_numpy(),
        limit,
        SHAPES,
    ):
        h.update(np.ascontiguousarray(a).tobytes())
    folder = root / "shape_search"
    folder.mkdir(exist_ok=True, parents=True)
    return folder / (sid + "-" + h.hexdigest()[:20] + ".npz")


def evaluate(root, sid, s, group, n, limits, reuse):
    """Evaluate one window and return the maxima of each replicated sky series."""
    raw = {k: draw(s, sid, group, k, n) for k in NOISE}
    maxima = {law: np.zeros(n) for law in NOISE}
    fits = []
    for e, ph in SHAPES:
        factors = ellipse(s, e, ph)
        j, gain, c, steps = best_fit(s, limits, factors)
        value = float(score(gain / s.chi, s.df0))
        if e == 0 or reuse:
            # Reuse the circular series and the ten earlier short-period grids.
            directory = root
            if e:
                digest = hashlib.sha256((ROOT / "eccentric.py").read_bytes())
                digest.update(np.asarray([e, ph], dtype="f8").tobytes())
                directory = root / "eccentric" / digest.hexdigest()[:16]
                directory.mkdir(exist_ok=True, parents=True)
            sims = calibrate(directory, s, sid, group, n, limits, factors)
        else:
            sims = {law: simulate(s, limits, factors, raw[law]) for law in NOISE}
        row = [int(j), gain, value, float(angular(c)[0]), steps, *c.tolist()]
        for law in NOISE:
            if not np.isfinite(sims[law]).all() or sims[law].shape != (n,):
                raise ArithmeticError("Invalid null")
            maxima[law] = np.maximum(maxima[law], sims[law])
            row.append(tail(sims[law], value))
        fits.append(row)
        del factors
    return dict(fits=np.array(fits), **maxima)


def window_fit(root, t, sample, group, n, w, short_control):
    sid = t["source_id"]
    h, par = t["mass_for_sim_mj"], t["parallax_mas"]
    cap = min(0.3 * h, 13.0)
    span = float(np.ptp(sample[0].day.to_numpy()))
    lo, hi, oversample = {
        "short": (1.0, 300.0, 5),
        "two cycles": (300.0, min(900.0, span * 0.5), 20),
        "one cycle": (300.0, span, 40),
    }[w]
    s = model(sample, low=lo, high=hi, oversample=oversample)
    limits = reflex(s.period, cap, h, par)
    cache = cache_path(root, sid, s, group, n, limits)
    if not cache.exists():
        data = evaluate(root, sid, s, group, n, limits, w == "short" and short_control)
        with tempfile.NamedTemporaryFile(
            dir=cache.parent, suffix=".part.npz", delete=False
        ) as file:
            np.savez(file, **data)
        Path(file.name).replace(cache)
    with np.load(cache, allow_pickle=False) as saved:
        fits = saved["fits"]
        maxima = {law: saved[law] for law in NOISE}
    if len(fits) != len(SHAPES):
        raise ValueError("Incomplete shape grid")
    rows = []
    for (e, ph), item in zip(SHAPES, fits):
        j = int(item[0])
        p = float(s.period[j])
        size = item[3]
        r = dict(
            source_id=sid,
            name=t["name"],
            tier=t["tier"],
            formal_pair=t["formal_pair"],
            window=w,
            span_d=span,
            n_visits=len(s.t),
            n_null=n,
            grid_size=len(s.freq),
            nuisance_d=sample[2][0] if sample[2] else None,
            host_mj=h,
            cap_mj=cap,
            parallax_mas=par,
            ecc=e,
            phase=ph,
            grid_day=p,
            score=item[2],
            gain=item[1],
            axis_mas=size,
            limit_mas=limits[j],
            free_circular_at_same_mas=s.alpha[j],
            at_cap=size >= limits[j] * (1.0 - 1.0e-7),
            dark_mj=dark_mass(p, size, h, par),
            edge=j in (0, len(s.freq) - 1),
            near_annual=abs(1 / p - 1 / 365.25) < 0.5 / span,
            max_steps=int(item[4]),
            A=item[5],
            F=item[6],
            B=item[7],
            G=item[8],
        )
        for k, law in enumerate(NOISE):
            r[law + "_fixed_shape"] = item[9 + k]
        rows.append(r)
    return rows, maxima


def trial(job):
    root, t, sample, group, n = job
    control = t["tier"] == "benchmark" or t["source_id"] in SUPPLEMENT
    runs = [window_fit(root, t, sample, group, n, w, control) for w in WINDOWS]
    winners = [max(rows, key=lambda r: r["score"]) for rows, _ in runs]
    print("Eccentric windows", t["name"], [round(r["score"], 3) for r in winners], flush=True)
    return runs


def summarize(out, runs):
    all_rows = [r for result in runs for rows, _ in result for r in rows]
    winners = [max(rows, key=lambda r: r["score"]) for result in runs for rows, _ in result]
    matrices = {law: [m[law] for result in runs for _, m in result] for law in NOISE}
    previous = table(out, "windows").set_index(["source_id", "window"])
    for r in all_rows[:: len(SHAPES)]:
        check = previous.loc[(r["source_id"], r["window"])]
        np.testing.assert_allclose(
            [r["score"], r["grid_day"], r["axis_mas"]],
            [check.score, check.grid_day, check.axis_mas],
            rtol=1.0e-7,
        )
        for law in NOISE:
            if r[law + "_fixed_shape"] != check[law + "_source"]:
                raise ValueError("Circular control differs")
    grid = pd.DataFrame(all_rows)
    grid.to_csv(out / "shape_grid.csv", index=False, float_format="%.10g")
    result, summary = correct(winners, matrices)
    summary.update(templates=len(SHAPES), total_grid_points=int(grid.grid_size.sum()))
    for tag, which in [
        ("formal", [bool(r["formal_pair"]) for r in winners]),
        ("bench", [r["tier"] == "benchmark" for r in winners]),
    ]:
        keep = [r for r, ok in zip(winners, which) if ok]
        draws = {law: [m for m, ok in zip(matrices[law], which) if ok] for law in NOISE}
        part, summary[tag] = correct(keep, draws)
        part.to_csv(out / ("shapes_" + tag + ".csv"), index=False, float_format="%.10g")
    result.to_csv(out / "shapes.csv", index=False, float_format="%.10g")
    (out / "shapes.json").write_text(json.dumps(summary, indent=2) + "\n")


def jobs_for(root, out, meta, samples, shared, offline, n):
    catalog = orbit_table(root)
    membership = table(out, "companions").set_index("source_id")
    jobs = []
    for _, stars, series, groups in merged(root, meta, samples, shared, offline):
        for t in stars.sort_values("source_id").to_dict("records"):
            sid = t["source_id"]
            if sid not in series or not np.isfinite(t["mass_for_sim_mj"]):
                continue
            t["formal_pair"] = str(membership.loc[sid, "formal_pair"]) == "True"
            jobs.append((root, t, with_known_orbit(series[sid], sid, catalog), groups[sid], n))
    if len(jobs) != 93 or sum(t["formal_pair"] for _, t, _, _, _ in jobs) != 24:
        raise ValueError("Unexpected sample selection")
    # Schedule the most expensive series early. Keep final order canonical.
    return sorted(jobs, key=lambda job: (-len(job[2][0]), job[1]["source_id"]))


def process(root, out, meta, samples, shared, offline, n, workers=1):
    jobs = jobs_for(root, out, meta, samples, shared, offline, n)
    if workers == 1:
        runs = list(map(trial, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            runs = list(pool.map(trial, jobs))
    runs.sort(key=lambda result: result[0][0][0]["source_id"])
    summarize(out, runs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    meta = targets(args.cache)
    _, samples, shared = prepare(meta, *load_visits(args.cache), orbit_table(args.cache))
    process(args.cache, args.out, meta, samples, shared, True, N_NULL, args.workers)
