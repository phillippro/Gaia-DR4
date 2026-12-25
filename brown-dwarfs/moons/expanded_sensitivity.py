"""End-to-end injection recovery for the expanded and formal Gaia pair searches.

Search the union of the three circular frequency grids, including the one-cycle
extension, after projecting known orbits. The reference uses exactly the same
simulated noise before adding a signal. All injections have two cycles or more.
"""
import argparse
import hashlib
import inspect
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from catalog import orbit_table, table, targets
from download import ROOT
from evidence import NEPTUNE, limits
from long_sensitivity import estimate
from orbit_limit import basis, best_fit
from physical import wilson
from search import orientations, reflex, score, wave
from survey import NOISE, SEED, draw, load_visits, model, prepare
from survey_shapes import jobs_for
from unified import additional_jobs

PERIODS = (7.0, 30.0, 100.0, 300.0, 365.25, 500.0, 650.0, 800.0)
MASSES = (NEPTUNE, 1.0, 5.0)


def bank(s):
    """Use exactly the same endpoint-inclusive spacing as the three searches."""
    f = []
    for low, high, k in [(1.0, 300.0, 5), (300.0, min(900.0, s.span / 2), 20), (300.0, s.span, 40)]:
        n = int(np.ceil(k * s.span * (1 / low - 1 / high))) + 1
        f.append(np.linspace(1 / high, 1 / low, n))
    return np.unique(np.concatenate(f))


def scan_many(s, parts, cap, data, chunk=96):
    """Score data columns in chunks without retaining a frequency-by-trial cube."""
    values = []
    for j in range(0, data.shape[1], chunk):
        y = np.ascontiguousarray(data[:, j : j + chunk])
        values.append(np.array(estimate(s, parts, cap, y)))
    return np.concatenate(values, axis=1)


def inject(s, plx, host, allowed, noise, orientation):
    """Unperturbed case followed by one row per (period, mass)."""
    cap = reflex(s.period, min(0.3 * host, 13.0), host, plx)
    parts = basis(s)
    best, gain, _, _ = best_fit(s, cap, parts)
    ctrl = [float(score(gain / s.chi, s.df0)), s.period[best]]
    z = s.resid(noise)
    sims = [scan_many(s, parts, cap, z)]
    period = None
    for p, m in allowed:
        if p != period:
            signal = s.resid((wave(s.data, p) @ orientation) / s.sigma[:, None])
            period = p
        sims.append(scan_many(s, parts, cap, z + reflex(p, m, host, plx) * signal))
    return np.array(ctrl), np.stack(sims)


def simulated(root, t, sample, group, n):
    sid = t["source_id"]
    host = t["mass_for_sim_mj"]
    plx = t["parallax_mas"]
    allowed_mass = min(0.3 * host, 13.0)
    s = model(sample, build=False)
    freq = bank(s)
    cells = [(p, m) for p in PERIODS if s.span >= 2 * p for m in MASSES if m <= allowed_mass]
    orientation = orientations(np.random.default_rng([SEED, 955, int(sid)]), n)
    noise = draw(s, sid, group, "wild", n, stage=955)
    h = hashlib.sha256()
    for f in (scan_many, estimate, inject):
        h.update(inspect.getsource(f).encode())
    for name in ("orbit_limit", "search", "survey", "epochs"):
        h.update((ROOT / (name + ".py")).read_bytes())
    for a in (
        [host, plx],
        cells,
        freq,
        s.t,
        s.z,
        s.x,
        s.sigma,
        s.data[["u", "v"]].to_numpy(),
        orientation,
        noise,
    ):
        h.update(np.ascontiguousarray(a).tobytes())
    folder = root / "expanded_sensitivity"
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / (sid + "-" + h.hexdigest()[:20] + ".npz")
    if not path.exists():
        s.build(freq)
        ctrl, sims = inject(s, plx, host, cells, noise, orientation)
        if not np.isfinite(sims).all():
            raise ValueError("Invalid simulation extrema")
        with tempfile.NamedTemporaryFile(dir=folder, suffix=".part.npz", delete=False) as temp:
            np.savez(temp, ctrl=ctrl, sims=sims)
        Path(temp.name).replace(path)
    with np.load(path, allow_pickle=False) as saved:
        ctrl = saved["ctrl"]
        trials = saved["sims"]
    if trials.shape != (len(cells) + 1, 2, n):
        raise ValueError("Incomplete injections")
    print("Combined injections", t["name"], len(cells), flush=True)
    return s.span, cells, ctrl, trials


def outcomes(t, span, cells, trials, threshold, scope):
    n = trials.shape[2]
    sid = t["source_id"]
    host = t["mass_for_sim_mj"]
    plx = t["parallax_mas"]
    empty, unperturbed = trials[0]
    for (p, m), (value, period) in zip(cells, trials[1:]):
        high = value > threshold
        ok = high & (abs(1 / period - 1 / p) < 0.5 / span)
        base = (empty > threshold) & (abs(1 / unperturbed - 1 / p) < 0.5 / span)
        hits = int(ok.sum())
        low, upper = wilson(hits, n)
        yield dict(
            source_id=sid,
            name=t["name"],
            tier=t["tier"],
            scope=scope,
            formal_pair=t["formal_pair"],
            host_mj=host,
            parallax_mas=plx,
            span_days=span,
            period_d=p,
            moon_mj=m,
            axis_mas=reflex(p, m, host, plx),
            n=n,
            threshold=threshold,
            above=int(high.sum()),
            correct=hits,
            within_ten_pct=int((high & (np.abs(period / p - 1) < 0.1)).sum()),
            reference_hits=int(base.sum()),
            added=int((ok & ~base).sum()),
            lost=int((base & ~ok).sum()),
            fraction=hits / n,
            lo95=low,
            hi95=upper,
        )


def report(out, rows):
    data = pd.DataFrame(rows)
    data.to_csv(out / "expanded_recovery.csv", index=False, float_format="%.10g")
    summary = []
    for (scope, p, m), x in data.groupby(["scope", "period_d", "moon_mj"]):
        summary.append(
            dict(
                scope=scope,
                period_d=p,
                moon_mj=m,
                sources=len(x),
                trials=x.n.sum(),
                correct=x.correct.sum(),
                reference_hits=x.reference_hits.sum(),
                added=x.added.sum(),
                lost=x.lost.sum(),
                within_ten_pct=x.within_ten_pct.sum(),
                fraction=x.correct.sum() / x.n.sum(),
                median_fraction=x.fraction.median(),
                best_fraction=x.fraction.max(),
                above_half=(x.fraction >= 0.5).sum(),
                above_90=(x.fraction >= 0.9).sum(),
            )
        )
    pd.DataFrame(summary).to_csv(
        out / "expanded_sensitivity.csv", index=False, float_format="%.10g"
    )


def run(root, out, meta, samples, shared, offline, n, warm=False):
    _, other, _ = additional_jobs(root, out, 1)
    core = jobs_for(root, out, meta, samples, shared, offline, 1)
    rows = []
    if not warm:
        cuts = {
            "expanded": json.loads((out / "additional.json").read_text())["expanded"],
            "formal": json.loads((out / "expanded_trials.json").read_text())["expanded_formal"],
        }
        thresholds = {
            k: max(mapping[law + "_union_99"] for law in NOISE) for k, mapping in cuts.items()
        }
        previous = table(out, "expanded")
        observed = previous[previous.winner].set_index("source_id", verify_integrity=True)
    for _, t, sample, group, _ in sorted(core + other, key=lambda job: job[1]["source_id"]):
        span, cells, ctrl, trials = simulated(root, t, sample, group, n)
        if warm:
            continue
        ref = observed.loc[t["source_id"]]
        np.testing.assert_allclose(ctrl, [ref.score, ref.grid_day], rtol=1.0e-7, atol=1.0e-8)
        for scope, cut in thresholds.items():
            if scope == "expanded" or t["formal_pair"]:
                rows.extend(outcomes(t, span, cells, trials, cut, scope))
    if not warm:
        report(out, rows)


def extra_bounds(root, out):
    """Same conservative reference score as the original 93-source certificate."""
    thresholds = json.loads((out / "optimal.json").read_text())["optimal_residuals"]
    cut = max(thresholds[k + "_all_99"] for k in NOISE)
    _, other, _ = additional_jobs(root, out, 1)
    rows = []
    for _, t, sample, _, _ in other:
        s = model(sample, build=False)
        h, plx = t["mass_for_sim_mj"], t["parallax_mas"]
        for r in limits(s, cut, h, plx):
            rows.append(
                dict(
                    name=t["name"],
                    source_id=t["source_id"],
                    tier=t["tier"],
                    host_mj=h,
                    parallax_mas=plx,
                    **r
                )
            )
        print("Additional evidence bound", t["name"], rows[-1]["folded_floor_mj"], flush=True)
    pd.DataFrame(rows).to_csv(out / "additional_bounds.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--warm", action="store_true")
    p.add_argument("--bounds-only", action="store_true")
    arg = p.parse_args()
    if arg.bounds_only:
        extra_bounds(arg.cache, arg.out)
    else:
        hosts = targets(arg.cache)
        _, series, groups = prepare(hosts, *load_visits(arg.cache), orbit_table(arg.cache))
        run(arg.cache, arg.out, hosts, series, groups, True, 256, arg.warm)
