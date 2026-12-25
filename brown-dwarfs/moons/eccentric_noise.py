"""Predictive checks of the eccentric grid using shared errors and Keck velocities."""

import argparse
import hashlib
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from catalog import orbit_table, table, targets
from download import ROOT
from eccentric import SHAPES, ellipse
from family import paired
from followup import WIDE
from harmonics import velocity_at
from orbit_limit import simulate
from physical import wilson
from search import reflex, tail
from shared_noise import N_POST, common
from shared_noise import simulate as correlated
from survey import load_visits, model, prepare
from velocities import EXPERIMENTS, contrast, obs


def orbit_rv(solution, rv):
    """The selected astrometry fixes all parameters except sign and RV zero."""
    p, e, phase = solution.grid_day, solution.ecc, solution.phase
    coeff = np.array([solution.A, solution.F, solution.B, solution.G])
    for jitter, offset in EXPERIMENTS:
        dt, values, sigma = obs(rv, jitter, offset)
        # Periastron was -phase * p days after the J2017.5 reference.
        prediction = velocity_at(dt, p, e, -phase * p, coeff, solution.parallax_mas)
        _, flat = contrast(values, sigma)
        for sign in [-1, 1]:
            gamma, r = contrast(values - sign * prediction, sigma)
            chi = r @ r
            model_values = gamma + sign * prediction
            yield dict(
                source_id=WIDE,
                grid_day=p,
                ecc=e,
                phase=phase,
                score=solution.score,
                axis_mas=solution.axis_mas,
                sign=sign,
                jitter=jitter,
                time_shift=offset,
                gamma=gamma,
                rv_span=np.ptp(prediction),
                chi2=chi,
                flat_chi2=flat @ flat,
                predicted_first=model_values[0],
                predicted_second=model_values[1],
                predicted_third=model_values[2],
                tail_two_dof=np.exp(-0.5 * chi),
            )


def simulate_one(args):
    root, t, sample, n = args
    sid = t["source_id"]
    s = model(sample)
    lim = reflex(s.period, t["cap_mj"], t["host_mj"], t["parallax_mas"])
    # The conditional posterior over error models uses only the null fit.
    raw, choices = correlated(s, np.ones(len(s.t), bool), common(s.data, sid, n), t["grid_day"])
    digest = hashlib.sha256()
    for module in [
        "orbit_limit",
        "shared_noise",
        "correlation",
        "eccentric",
        "eccentric_noise",
        "search",
        "epochs",
        "survey",
    ]:
        digest.update((ROOT / (module + ".py")).read_bytes())
    for item in (s.x, s.t, s.z, s.sigma, s.freq, lim, raw):
        digest.update(np.ascontiguousarray(item).tobytes())
    cache = root / "eccentric_post" / sid
    cache.mkdir(exist_ok=True, parents=True)
    peaks = []
    for i, (e, ph) in enumerate(SHAPES):
        file = cache / (digest.hexdigest()[:16] + f"_{i}.npy")
        if file.is_file():
            result = np.load(file, allow_pickle=False)
        else:
            result = simulate(s, lim, ellipse(s, e, ph), raw)
            if not np.isfinite(result).all():
                raise ArithmeticError("Nonfinite posterior predictive maxima")
            with tempfile.NamedTemporaryFile(dir=cache, suffix=".part.npy", delete=False) as handle:
                np.save(handle, result)
            Path(handle.name).replace(file)
        peaks.append(result)
        if i in (0, 4, 8, 12):
            print("Correlated eccentric search", t["name"], i + 1, flush=True)
    return np.stack(peaks), choices


def process(root, out, samples, n, workers=1):
    best = table(out, "eccentric")
    all_shapes = table(out, "eccentric_grid")
    rv = table(ROOT, "nirspec")
    velocities = [
        r for s in all_shapes[all_shapes.source_id == WIDE].itertuples() for r in orbit_rv(s, rv)
    ]
    pd.DataFrame(velocities).to_csv(
        out / "eccentric_velocities.csv", index=False, float_format="%.10g"
    )
    jobs = [(root, t, samples[t["source_id"]], n) for t in best.to_dict("records")]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(simulate_one, jobs))
    else:
        results = list(map(simulate_one, jobs))
    maxima = np.stack([sims.max(axis=0) for sims, _ in results])
    adjusted = best[["source_id", "name", "tier", "grid_day", "ecc", "phase", "score"]].copy()
    adjusted["n_null"] = n
    for tag, keep in [
        ("ten", np.ones(len(best), bool)),
        ("bench", (best.tier == "benchmark").to_numpy()),
    ]:
        score = best.score.to_numpy()[keep]
        p, rank, globalp = paired(score, maxima[keep])
        if tag == "ten":
            adjusted["single_tail"] = p
        adjusted.loc[keep, tag + "_tail"] = globalp
        adjusted.loc[keep, tag + "_rank"] = rank
        for pos, idx in enumerate(np.flatnonzero(keep)):
            k = int(round(globalp[pos] * (n + 1))) - 1
            low, high = wilson(k, n)
            adjusted.loc[idx, tag + "_exceed"] = k
            adjusted.loc[idx, tag + "_lo95"] = low
            adjusted.loc[idx, tag + "_hi95"] = high
    models = []
    for idx, (peaks, choices) in enumerate(results):
        sid = best.source_id.iloc[idx]
        grid = all_shapes[all_shapes.source_id == sid]
        i = SHAPES.index((best.ecc.iloc[idx], best.phase.iloc[idx]))
        adjusted.loc[idx, "chosen_shape_tail"] = tail(peaks[i], best.score.iloc[idx])
        adjusted.loc[idx, "circular_tail"] = tail(peaks[0], grid.score.iloc[0])
        for choice in choices:
            models.append(dict(source_id=sid, **choice))
    adjusted.to_csv(out / "eccentric_predictive.csv", index=False, float_format="%.10g")
    pd.DataFrame(models).to_csv(out / "eccentric_covariance.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--draws", type=int, default=N_POST)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    meta = targets(args.cache)
    _, samples, _ = prepare(meta, *load_visits(args.cache), orbit_table(args.cache))
    process(args.cache, args.out, samples, args.draws, args.workers)
