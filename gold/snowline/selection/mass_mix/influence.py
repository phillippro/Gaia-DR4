"""Leave a detected star out of both the fitting and the evaluation samples."""
import argparse
from pathlib import Path
import tempfile
import numpy as np

from components import NOISE, GROUPS, load, write, OUTPUT, require
from compare import CELLS, Survey, OPTIONS
from concave import compile_solver
from resample import PAIR


def fits(survey, fold, solver):
    return [survey.search(fold, model, OPTIONS["primary"], solver=solver) for model in PAIR]


def delta(survey, solutions, fold):
    a, b = [survey.evaluate(z, fold) for z in solutions]
    return (b - a)[CELLS % 2 == fold].sum(0)


def direct(survey, solutions, fold):
    contributions = []
    for fit, _, _, cols in solutions:
        f = fit.fractions[survey.cell // 4]
        a = survey.design[: len(survey.cell), cols]
        contributions.append(np.log((a * f).sum(1)))
    x = contributions[1] - contributions[0]
    x[survey.cell % 2 != fold] = 0.0
    return x


def run(data, out, solver=None):
    rows = []
    for noise, rate in zip(NOISE, data["rate"]):
        r = rate.mean(1)
        v = data["logs"][0]
        full = Survey(data, v, r)
        solutions = [fits(full, fold, solver) for fold in (0, 1)]
        base = [delta(full, solutions[k], k) for k in (0, 1)]
        contribution = sum(direct(full, solutions[k], k) for k in (0, 1))
        for j, c in enumerate(data["cell"]):
            fold = c % 2
            n = data["n"].copy()
            n[c] -= 1
            mult = np.ones(len(data["cell"]))
            mult[j] = 0.0
            q = Survey({**data, "n": n}, v, r, mult)
            # The star contributed to the fit for the opposite sky and to the
            # test of its own sky. Refit only the affected direction.
            opp = 1 - fold
            changed = fits(q, opp, solver)
            test = delta(q, solutions[fold], fold)
            pred = delta(q, changed, opp)
            if abs(test[2] - base[fold][2] + contribution[j]) > 1.0e-7:
                raise ArithmeticError("Held-out star leaked into the opposite training set")
            counts, conditional, score, expected = pred + test
            reference = base[0][2] + base[1][2]
            rows.append(
                dict(
                    noise=noise,
                    source_id=int(data["source"][j]),
                    cell=c,
                    group=GROUPS[c // 4],
                    held_out=contribution[j],
                    training_change=pred[2] - base[opp][2],
                    reference=reference,
                    omit=score,
                    difference=score - reference,
                    counts=counts,
                    conditional=conditional,
                )
            )
        print(noise, "omissions", len(data["cell"]), flush=True)
    require(len(rows) == 896, "Invalid number of deletions")
    write(rows, "influence", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--cache", type=Path, required=True)
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        run(load(a.cache), a.out, compile_solver(tmp))
