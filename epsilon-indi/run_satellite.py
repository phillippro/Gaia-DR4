"""Reproduce both-host astrometric search, resampling, injections and stability tests."""
import argparse
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd
import scipy

from indi_data import read_gaia, supplemental, visits
from indi_model import Model, physical
from satellite import (DATE_BIN, HOSTS, PMAX, PMIN, Scan, refit, stability, tail,
                       template, time_blocks)

SEED = 231226


def inputs(data, gaia_only=False, common=.5):
    naco, _, _ = supplemental(data, offline=True)
    model = Model(visits(read_gaia(data)), naco.iloc[:0] if gaia_only else naco, common=common)
    return model, model.fit()


def dump(file, info):
    file.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")


def search(data, out, count, gaia_only=False):
    m, fit = inputs(data, gaia_only)
    scan = Scan(m, fit)
    prefix = "gaia_" if gaia_only else ""
    seeds = [SEED + 10*int(gaia_only) + j for j in (0, 1)]
    info = dict(seed=seeds, host_order=list(HOSTS), pmin=PMIN, pmax=PMAX, span_d=scan.span,
                grid=len(scan.period), n_gaia=m.ng, n_naco=len(m.n), bin_d=DATE_BIN,
                null=fit.summary(), n_blocks=int(time_blocks(m).max()+1),
                stability={h: stability(physical(fit.p), h) for h in HOSTS},
                versions=dict(python=platform.python_version(), numpy=np.__version__,
                              pandas=pd.__version__, scipy=scipy.__version__))
    print(prefix, "grid", info["grid"], "gains", scan.scores.max(axis=1), flush=True)
    peaks = scan.candidates(3 if gaia_only else 6)
    fitted = [refit(m, fit, r.host, r.grid_day) for r in peaks.itertuples()]
    peaks = pd.concat([peaks, pd.DataFrame(fitted)], axis=1)
    peaks["within_HW99"] = [r.refined_day < info["stability"][r.host]["period_d"]
                            for r in peaks.itertuples()]
    periods = pd.DataFrame({"period_d": scan.period, "Ba": scan.scores[0], "Bb": scan.scores[1]})
    periods.to_csv(out / (prefix+"periodogram.csv"), index=False, float_format="%.10g")
    for seed, kind in zip(seeds, ("wild", "gaussian")):
        result, trials = scan.calibrate(np.random.default_rng(seed), count, kind)
        info[kind] = result
        peaks[kind+"_global_fap"] = [tail(trials.gain, x) for x in peaks.gain]
        peaks[kind+"_host_fap"] = [tail(trials[r.host], r.gain) for r in peaks.itertuples()]
        trials.to_csv(out / (prefix+kind+"_maxima.csv"), index=False, float_format="%.10g")
        print(prefix, kind, result, flush=True)
    peaks.to_csv(out / (prefix+"peaks.csv"), index=False)
    dump(out / (prefix+"search.json"), info)
    return scan, info, peaks


def sensitivity(data, out, peaks):
    g = visits(read_gaia(data))
    naco = supplemental(data, True)[0]
    rows = []
    cases = [("common_zero", g, 0.), ("common_one", g, 1.), ("paired", g[g.paired], .5)]
    cases += [(f"omit_{yr}", g[g.season != yr], .5) for yr in sorted(g.season.unique())]
    for name, sub, common in cases:
        m = Model(sub, naco, common=common)
        fit = m.fit()
        for r in peaks[peaks["rank"] == 1].itertuples():
            f = m.fit(fit.p, extra=template(m, r.host, r.refined_day)[0])
            rows.append(dict(case=name, host=r.host, period_d=r.refined_day,
                             gain=fit.white@fit.white-f.white@f.white,
                             alpha_mas=np.linalg.svd(f.p[-4:].reshape(2, 2), compute_uv=False)[0]))
    pd.DataFrame(rows).to_csv(out / "sensitivity.csv", index=False)


def crosscheck(data, out):
    """Compare the same periods and hosts in the two overlapping data sets."""
    rows = []
    runs = {"joint": inputs(data), "gaia": inputs(data, gaia_only=True)}
    for name, file in [("joint", "peaks.csv"), ("gaia", "gaia_peaks.csv")]:
        for r in pd.read_csv(out / file).itertuples():
            row = dict(selected_by=name, host=r.host, period_d=r.refined_day)
            for label, (m, null) in runs.items():
                f = m.fit(null.p, extra=template(m, r.host, r.refined_day)[0])
                row[label+"_gain"] = null.white @ null.white - f.white @ f.white
                row[label+"_mas"] = np.linalg.svd(f.p[-4:].reshape(2, 2), compute_uv=False)[0]
            rows.append(row)
    pd.DataFrame(rows).to_csv(out / "crosscheck.csv", index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path("observed"))
    ap.add_argument("--out", type=Path, default=Path("satellite_results"))
    ap.add_argument("--stage", choices=["all", "search", "inject", "dynamics", "plot"], default="all")
    ap.add_argument("--null", type=int, default=5000)
    ap.add_argument("--trials", type=int, default=256)
    a = ap.parse_args()
    if a.null < 100 or a.trials < 1:
        ap.error("Need at least 100 null simulations and one injection per grid cell")
    out, data = a.out, a.data
    out.mkdir(parents=True, exist_ok=True)
    if a.stage in ("all", "search"):
        scan, info, peaks = search(data, out, a.null)
        sensitivity(data, out, peaks)
        del scan
        search(data, out, min(a.null, 2000), gaia_only=True)
        crosscheck(data, out)
    if a.stage in ("all", "inject"):
        from inject_satellite import injections
        m, fit = inputs(data)
        info = json.loads((out / "search.json").read_text())
        scan = Scan(m, fit)
        if len(scan.period) != info["grid"] or not np.isclose(fit.white@fit.white, info["null"]["chi2"]):
            raise ValueError("Rerun null calibration for these inputs")
        injections(scan, info, out, a.trials, SEED+2)
        del scan
    if a.stage in ("all", "dynamics"):
        from satellite_dynamics import run
        m, fit = inputs(data)
        run(out, fit.p)
    if a.stage in ("all", "plot"):
        from plot_satellite import plot
        plot(out)


if __name__ == "__main__":
    main()
