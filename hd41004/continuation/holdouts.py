"""Leave one relative position out, then predict it from the remaining data.

The velocity sample is fixed. Each training set gets its own multistart
solutions. The held-out position never enters their initialization or ranking.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
import platform
from pathlib import Path

import numpy as np
import scipy

import binary as b


def train(data, omitted):
    keep = np.ones(data[2].shape[1], dtype=bool)
    keep[list(omitted)] = False
    return b.Joint((*data[:2], data[2][:, keep]))


def fit_fold(omitted, data, path):
    model = train(data, omitted)
    starts = [
        b.initial(z, v, 963, node)
        for z in (-30, 30, -55, 55)
        for v in (-0.55, 0.55)
        for node in (0.0, np.pi)
    ]
    fixed = b.trials(model, starts, 963.0)
    seeds = [b.unpack(r) for r in fixed[::2] if r["converged"]]
    free = b.trials(
        model, seeds + [b.initial(z, 0.4, p, 0.0) for z in (-30, 30) for p in (730, 1100, 1350)]
    )
    name = "-".join(str(i + 1) for i in omitted)
    b.save_json(path / f"omit-{name}.json", dict(fixed=fixed, free=free))
    print(
        f"Rows {name} withheld. Training scores {fixed[0]['chi2']:.2f}, "
        f"{free[0]['chi2']:.2f}. Free P {free[0]['P_A_d']:.2f}",
        flush=True,
    )


def prediction(row, jd, model):
    t = np.atleast_1d(jd)
    x = b.unpack(row)
    r, _ = b.outer(t, x, model.total, model.plx)
    e, n = model.plx * (r - b.reflex(t, x[6:]))
    return np.hypot(e, n), np.degrees(np.arctan2(e, n)) % 360


def score(row, obs, model):
    jd, sep, esep, pa, epa = obs
    rho, theta = prediction(row, jd, model)
    ds, dp = rho[0] - sep, (theta[0] - pa + 180) % 360 - 180
    return dict(
        pred_sep_mas=rho[0],
        pred_PA_deg=theta[0],
        delta_sep_mas=ds,
        delta_PA_deg=dp,
        delta_sep_quoted=ds / esep,
        delta_PA_quoted=dp / epa,
        withheld_score=(ds / esep) ** 2 + (dp / epa) ** 2,
    )


def summarize(data, folds, path, out):
    table, solutions = [], []
    for omitted in folds:
        name = "-".join(str(i + 1) for i in omitted)
        model = train(data, omitted)
        for mode, attempts in json.loads((path / f"omit-{name}.json").read_text()).items():
            winner = attempts[0]
            check = model.residual(b.unpack(winner))
            if not (
                winner["converged"] and np.isclose(check @ check, winner["chi2"], atol=1e-5, rtol=0)
            ):
                raise ValueError(f"Failed training-set check on {name} {mode}")
            solutions.append(dict(omitted=name, mode=mode, **winner))
            others = [r for r in attempts if r["converged"] and r["chi2"] - winner["chi2"] <= 4]
            for i in omitted:
                obs = data[2][:, i]
                sep = [prediction(r, obs[0], model)[0][0] for r in others]
                table.append(
                    dict(
                        omitted=name,
                        mode=mode,
                        row=i + 1,
                        jd=obs[0],
                        year=2000 + (obs[0] - 2451545) / b.YEAR,
                        n_train=len(model.rel[0]),
                        attempted=len(attempts),
                        converged=sum(r["converged"] for r in attempts),
                        training_score=winner["chi2"],
                        P_A_d=winner["P_A_d"],
                        K_A_mps=winner["K_A_mps"],
                        e_A=winner["e_A"],
                        phase_A_2017p5=winner["A_phase_2017p5"],
                        radial_overlap=winner["pericentre_au"] < winner["A_apocentre_au"],
                        **score(winner, obs, model),
                        near_min_delta_mas=min(sep) - obs[1],
                        near_max_delta_mas=max(sep) - obs[1],
                    )
                )
    b.write_table(out / "held_out.tsv", table)
    b.write_table(out / "fold_fits.tsv", solutions)
    stats = {}
    for mode in ("fixed", "free"):
        rows = [r for r in table if r["mode"] == mode and r["n_train"] == 8]
        stats[mode] = {
            "heldout_score_sum": sum(r["withheld_score"] for r in rows),
            "median_absolute_sep_error_mas": np.median([abs(r["delta_sep_mas"]) for r in rows]),
            "median_absolute_PA_error_deg": np.median([abs(r["delta_PA_deg"]) for r in rows]),
            "counts_radial_overlap": sum(bool(r["radial_overlap"]) for r in rows),
            "attempts": sum(r["attempted"] for r in rows),
            "converged": sum(r["converged"] for r in rows),
        }
    return stats


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--out", type=Path, default=Path("followup"))
    cli.add_argument("--work", type=Path, default=Path("work/holdouts"))
    cli.add_argument("--workers", type=int, default=1)
    cli.add_argument("--resume", action="store_true")
    args = cli.parse_args()
    data = b.load(args.data)
    if len(data[2][0]) != 9:
        raise ValueError("This diagnostic is for the nine-epoch relative compilation")
    folds = [(i,) for i in range(9)] + [(0, 2)]
    args.out.mkdir(parents=True, exist_ok=True)
    args.work.mkdir(parents=True, exist_ok=True)
    record = dict(
        input_sha256=b.provenance([args.data / f for f in b.FILES]),
        code_sha256=b.provenance([Path(__file__), Path(b.__file__)]),
        numpy=np.__version__,
        python=platform.python_version(),
        scipy=scipy.__version__,
    )
    manifest = args.work / "inputs.json"
    if args.resume and (not manifest.exists() or json.loads(manifest.read_text()) != record):
        raise ValueError("Cannot resume with changed inputs, code or runtime")
    b.save_json(manifest, record)
    needed = [
        fold
        for fold in folds
        if not args.resume
        or not (args.work / ("omit-" + "-".join(str(i + 1) for i in fold) + ".json")).exists()
    ]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(partial(fit_fold, data=data, path=args.work), needed))
    stats = summarize(data, folds, args.work, args.out)
    b.save_json(
        args.out / "holdouts.json",
        dict(
            **record,
            singles=stats,
            pair="Post-hoc sensitivity excluding rows 1 and 3. Excluded from scores.",
        ),
    )
