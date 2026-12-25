"""Check the two leading eccentricity forecasts by direct Gaussian quadrature.

Use the fixed 2027 and 2032 dates and independent 6 m/s errors. For a
measured velocity difference, predict the conditional mean eccentricity.
Evaluate both the posterior risk and the risk on a separate integration.
"""
import argparse
from pathlib import Path
import numpy as np

from five_model import INPUT, OUT, HERE
from assess import parameters
from forecast_rv import rv_orbit, get_draws
from prospects import velocity
from posterior import derive, write
from visit_design import epoch

CASES = ((68988, "updated"), (68988, "updated_no_activity"), (72659, "gaps"), (72659, "joint"))


def integrate(e, dv, weight, split, noise=6.0, resolution=8):
    """Integrate the predictive density and eccentricity-weighted density.

    Return unnormalized group contributions to make deleting a run exact
    after changing a prior. No quantization of the underlying velocities.
    """
    if noise <= 0.0 or resolution < 4 or not np.isfinite(weight).all() or np.min(weight) < 0.0:
        raise ValueError("Bad weights or grid")
    n = len(e)
    groups = np.unique(split)
    if n != len(dv) or n != len(split) or weight.shape[1] != n or len(groups) < 2:
        raise ValueError("Input size or split count")
    sd = np.sqrt(2.0) * noise
    step = sd / resolution
    grid = np.arange(dv.min() - 9.0 * sd, dv.max() + 9.0 * sd + step, step)
    if len(grid) > 30000:
        raise ArithmeticError("Check extreme velocity draws")
    densities = []
    moments = []
    factor = step / (sd * np.sqrt(2.0 * np.pi))
    for j in groups:
        subset = np.flatnonzero(split == j)
        a = weight[:, subset]
        y = e[subset]
        moments.append(np.column_stack((a.sum(1), a @ y, a @ (y * y))))
        h = np.vstack([a, a * y])
        s = np.zeros((len(h), len(grid)))
        for i in range(0, len(y), 384):
            iz = slice(i, i + 384)
            z = (grid[None, :] - dv[subset[iz], None]) / sd
            s += h[:, iz] @ np.exp(-0.5 * z * z)
        densities.append(factor * s.reshape(2, len(a), len(grid)))
    result = np.asarray(densities)
    stats = np.asarray(moments)
    np.testing.assert_allclose(result.sum(-1).transpose(0, 2, 1), stats[:, :, :2], rtol=2.0e-9)
    return stats, result


def loss(stats, density, training, testing):
    """Score predictions on any subset, with its own unconditional mean as baseline."""
    mass, mean, second = stats[testing].sum(0)
    mean /= mass
    variance = second / mass - mean ** 2
    if variance <= 0.0:
        raise ArithmeticError("No spread in eccentricity")
    m0, m1 = density[training].sum(0)
    t0, t1 = density[testing].sum(0) / mass
    tr = stats[training].sum(0)
    valid = m0 > 1.0e-275 * tr[0]
    if t0[~valid].sum() > 1.0e-12:
        raise ArithmeticError("Prediction requires log-scaled Gaussian tails")
    pred = np.divide(m1, m0, out=np.full_like(m1, tr[1] / tr[0]), where=valid)
    delta = pred - mean
    decrease = 2.0 * (delta @ (t1 - mean * t0)) - (delta * delta) @ t0
    if decrease > variance + 1.0e-12:
        raise ArithmeticError("Negative risk")
    start = np.sqrt(variance)
    after = np.sqrt(max(0.0, variance - decrease))
    return dict(start=start, after=after, absolute=start - after, gain=1.0 - after / start)


def variants(hd, tag, p):
    e = p[:, 1]
    laws = dict(
        reference=np.ones(len(e)),
        thermal=2.0 * e,
        declining_e=2.0 * (1.0 - e),
        longer=np.sqrt(p[:, 0]),
        shorter=1.0 / np.sqrt(p[:, 0]),
    )
    if hd == 72659:
        host, v = parameters(hd, tag, p)
        inner = derive(p[:, 7:], host)
        laws.update(
            cap_120yr=(v["period_yr"] < 120.0).astype(float),
            no_radial_overlap=(v["periastron_au"] > inner["au"] * (1.0 + p[:, 8])).astype(float),
        )
    return laws


def experiment(hd, tag, folder, cases=None):
    if cases is None:
        cases = get_draws(folder, tag, hd)
    split = np.repeat(np.arange(len(cases)), [len(a) for a in cases])
    p = np.vstack(cases)
    t = np.array([epoch(hd, j) for j in (2027, 2032)])
    if hd == 68988:
        v = rv_orbit(p, t)
    else:
        from five_model import System

        v = velocity(System(hd, None, gaps=tag == "gaps"), p, t)
    laws = variants(hd, tag, p)
    w = np.array(list(laws.values()))
    w /= w.mean(1)[:, None]
    stats, density = integrate(p[:, 1], v[:, 1] - v[:, 0], w, split)
    runs = np.arange(len(cases))
    full = np.ones(len(cases), dtype=bool)
    for j, key in enumerate(laws):
        test = [("pooled", -1, full, full)]
        for i in runs:
            inside = runs == i
            outside = ~inside
            test.extend(
                [
                    ("run", i, inside, inside),
                    ("omit", i, outside, outside),
                    ("predict", i, outside, inside),
                ]
            )
        for kind, i, train, evaluate in test:
            yield dict(
                hd=hd,
                mode=tag,
                variant=key,
                comparison=kind,
                run=i,
                **loss(stats[:, j, :], density[:, :, j, :], train, evaluate)
            )


def run(folder, first, out):
    rows = []
    for hd, tag in CASES:
        current = list(experiment(hd, tag, first if hd == 68988 else folder))
        rows.extend(current)
        print(
            hd,
            tag,
            np.round(
                [
                    r["absolute"]
                    for r in current
                    if r["variant"] == "reference" and r["comparison"] in ("pooled", "predict")
                ],
                5,
            ),
            flush=True,
        )
    write(rows, "forecast_check", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    p.add_argument("--first", type=Path, default=HERE.parent / "inputs/draws")
    p.add_argument("--out", type=Path, default=OUT)
    run(**vars(p.parse_args()))
