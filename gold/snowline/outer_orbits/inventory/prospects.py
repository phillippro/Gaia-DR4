"""Value of a pair of RV measurements for the wide orbits and two possible entrants."""
import argparse
from pathlib import Path

import numpy as np
from five_model import (
    INPUT,
    OUT,
    HD,
    HOST,
    System,
    TAU,
    MODES,
    EPOCH,
    SHORT,
    binary_shifts,
    orbital_xy,
)
from assess import CONFIG, parameters, boxes
from posterior import write
from forecast_rv import get_draws, information
from visit_design import test_pairs, score_validation, epoch
from migrations import classify


def sine_samples(s, p, seed):
    a = s.rv
    t = a[:, 3].astype(int)
    X = np.column_stack((np.eye(s.nrv)[t], a[:, 4:]))
    q = s.evaluate(p)[:, 4 : 4 + s.nrv + 2]
    rng = np.random.default_rng(seed)
    d = []
    for k in range(0, len(p), 512):
        b = p[k : k + 512]
        var = a[None, :, 2] + b[:, 15 + t] ** 2
        normal = (X.T[None, :, :] / var[:, None, :]) @ X
        normal[:, -1, -1] += 1.0
        normal[:, -2, -2] += 1.0
        l = np.linalg.cholesky(normal)
        v = rng.normal(size=(len(b), s.nrv + 2, 1))
        d.append(np.linalg.solve(l.swapaxes(1, 2), v)[:, :, 0])
    return (q + np.vstack(d))[:, -2:]


def velocity(s, p, ts, coherent=False):
    if ts.ndim != 1:
        raise ValueError("Times must be one-dimensional")
    b = []
    for i in range(0, len(p), 512):
        x = p[i : i + 512].T[:, :, None]
        u = orbital_xy(ts[None, :], x)[2]
        if s.count > 1:
            u += orbital_xy(ts[None, :], x[7:])[2]
        b.append(u)
    v = np.vstack(b)
    if s.binary:
        z, grid = binary_shifts(ts[:, None], np.empty((0, 9)), np.empty((0, 5)), shift=s.shift)
        np.testing.assert_allclose(z, s.los)
        j = p[:, 19].astype(int)
        w = (p[:, 19] - j)[:, None]
        v += grid[j] * (1.0 - w) + grid[j + 1] * w
    if coherent:
        sine = sine_samples(s, p, [2026122428, s.hd])
        period, sigma = SHORT[s.hd]
        phi = TAU * (ts - EPOCH) / period
        v += sine @ (sigma * np.array([np.sin(phi), np.cos(phi)]))
    return v


def other_quantities(s, draws, tag):
    """Loss for period, companion mass and joint cut membership in a two-visit design."""
    p = np.vstack(draws)
    split = np.repeat(np.arange(len(draws)), [len(x) for x in draws])
    times = np.array([epoch(s.hd, k) for k in (2027, 2028, 2030, 2032)])
    v = velocity(s, p, times)
    _, a = parameters(s.hd, tag, p)
    i, o = classify(a["mj"], a["au"])
    member = i if s.hd == 169830 else o
    qs = dict(log_period=np.log(a["period_yr"]), log_companion_mass=np.log(a["mj"]))
    # Rare events have unstable split estimates. Only report the Brier risk
    # when both categories have at least 50 draws in each resampled ensemble.
    if all(
        np.bincount(member[split == j].astype(int), minlength=2).min() >= 50
        for j in np.unique(split)
    ):
        qs["in_bin"] = member.astype(float)
    for j, years in enumerate([1, 3, 5], 1):
        dv = v[:, j] - v[:, 0]
        for key, target in qs.items():
            direct = information(target, dv, 6.0)
            cv = [score_validation(target, dv, 6.0, split == k) for k in np.unique(split)]
            gain = 1.0 - (1.0 - np.array(cv)) ** 2
            yield dict(
                hd=s.hd,
                mode=tag,
                years=years,
                noise=6.0,
                quantity=key,
                mean=target.mean(),
                initial_loss=target.var(),
                expected_loss=direct["rms_sd"] ** 2,
                fractional_gain=direct["fractional_variance_gain"],
                validation_min=gain.min(),
                validation_max=gain.max(),
            )


def run(folder, lib, out):
    estimates, cv, season, loss = [], [], [], []
    for tag, hd in CONFIG:
        s = System(hd, lib, **MODES[tag])
        draws = get_draws(folder, tag, hd)
        loss.extend(other_quantities(s, draws, tag))
        for coherent in [False, True] if s.use_short else [False]:
            a, b, d = test_pairs(hd, tag, draws, lambda p, t: velocity(s, p, t, coherent), coherent)
            estimates.extend(a)
            cv.extend(b)
            season.append(d)
            print(tag, hd, coherent, d["fractional_sd_gain_p50"], flush=True)
    write(estimates, "visits", out)
    write(cv, "visits_validation", out)
    write(season, "seasons", out)
    write(loss, "prediction_loss", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    p.add_argument("--out", type=Path, default=OUT)
    run(**vars(p.parse_args()))
