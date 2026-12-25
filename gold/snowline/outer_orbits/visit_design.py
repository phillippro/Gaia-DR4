"""Seasonal and independent-ensemble checks on a two-visit radial-velocity experiment."""
import argparse
from datetime import date
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.stats import qmc

from kepler_fit import HD, INPUT, OUT, Target
from sample import MODES
from posterior import write
from forecast_rv import information, linear_draws, rv_orbit, get_draws


def score_validation(e, dv, sigma, test, resolution=24):
    """Predict e with data from one set of integrals, assess expected loss on another.

    Both risks integrate over the hypothetical measurement, including measurement noise.
    A negative gain is possible. The baseline uses the true validation mean.
    """
    if not test.any() or test.all() or len(test) != len(dv) or sigma <= 0.0:
        raise ValueError("Invalid split")
    sd = np.sqrt(2.0) * sigma
    y = (dv - dv.min()) * (resolution / sd)
    start = y.astype(int)
    frac = y - start
    j = start + 8 * resolution
    size = int(start.max()) + 16 * resolution + 3
    if size > 2000000:
        raise ValueError("Inspect prediction range")

    def grid(weight):
        r = np.bincount(j, (1.0 - frac) * weight, minlength=size) + np.bincount(
            j + 1, frac * weight, minlength=size
        )
        return gaussian_filter1d(r, resolution, mode="constant", truncate=10.0)

    centered = e - np.mean(e[test])
    q = grid(~test)
    b = grid((~test) * centered)
    # A rare orbit can put validation mass outside the training range.
    # In those tails, sum the original Gaussian weights after subtracting
    # their largest log weight. A mean fallback biases the predictive score.
    test_q = grid(test)
    stable = q > 1.0e-10
    predictions = np.divide(b, q, out=np.zeros_like(q), where=stable)
    uncertain = np.flatnonzero((~stable) & (test_q > 0.0))
    train_dv = (dv[~test] - dv.min()) / sd
    train_y = centered[~test]
    for i in range(0, len(uncertain), 64):
        h = uncertain[i : i + 64]
        logw = -0.5 * (h[:, None] / resolution - 8.0 - train_dv[None, :]) ** 2
        w = np.exp(logw - logw.max(axis=1, keepdims=True))
        predictions[h] = (w @ train_y) / w.sum(axis=1)
    V = np.mean(centered[test] ** 2)
    change = (
        np.sum(2.0 * grid(test * centered) * predictions - test_q * predictions ** 2) / test.sum()
    )
    return 1.0 - np.sqrt(max(0.0, 1.0 - change / V))


def epoch(hd, year):
    # Common dates within viable seasons by RA. Continuous JD values denote intervals,
    # not times of night at a particular telescope.
    month = {142: 9, 156279: 6, 204313: 8, 169830: 6, 183263: 7}.get(hd, 1)
    return 2451545.0 + (date(int(year), month, 15) - date(2000, 1, 1)).days


def test_pairs(hd, tag, draws, predict, activity=False, season=5):
    p = np.vstack(draws)
    e = p[:, 1]
    if len(draws) < 2:
        raise ValueError("Independent proposals required")
    splits = np.repeat(np.arange(len(draws)), [len(a) for a in draws])
    shifts = (qmc.Sobol(2, scramble=True, seed=20261224).random_base2(season) - 0.5) * 70.0
    times = [epoch(hd, k) for k in range(2027, 2033)]
    pairs = np.r_[
        np.array([[times[0], x] for x in times[1:]]), np.array([times[0], times[-1]]) + shifts
    ]
    ts, index = np.unique(pairs.ravel(), return_inverse=True)
    velocities = predict(p, ts)
    rows = []
    test = []
    for i, (first, last) in enumerate(index.reshape(-1, 2)):
        dv = velocities[:, last] - velocities[:, first]
        z = dict(
            hd=hd,
            mode=tag,
            coherent=int(activity),
            pair=i,
            years=i + 1 if i < 5 else 5,
            jd1=ts[first],
            jd2=ts[last],
        )
        for sd in [3.0, 6.0, 12.0] if i < 5 else [6.0]:
            stat = information(e, dv, sd)
            q = np.percentile(dv, [16.0, 50.0, 84.0])
            row = dict(**z, per_visit=sd, delta16=q[0], delta50=q[1], delta84=q[2], **stat)
            rows.append(row)
            if i < 5:
                for j in range(len(draws)):
                    mask = splits == j
                    cv = score_validation(e, dv, sd, mask)
                    test.append(
                        dict(
                            **z,
                            per_visit=sd,
                            split=j,
                            validation_gain=cv,
                            direct_gain=stat["fractional_sd_gain"]
                        )
                    )
    a = [r for r in rows if r["pair"] >= 5]
    overview = dict(hd=hd, mode=tag, coherent=int(activity), trials=len(a))
    for key in ("rms_sd", "fractional_sd_gain", "absolute_sd_gain"):
        x = [v[key] for v in a]
        for ending, number in zip(
            ["min", "p16", "p50", "p84", "max"], np.percentile(x, [0, 16, 50, 84, 100])
        ):
            overview[key + "_" + ending] = number
    return rows, test, overview


def run(folder, lib, out):
    estimates, checks, seasons = [], [], []
    for tag in ("updated", "broad_visit", "broad_nightly", "updated_no_activity", "updated_gaia"):
        for hd in HD:
            if tag.startswith("broad") and hd != 26161:
                continue
            if tag.endswith("activity") and hd != 68988:
                continue
            t = Target(hd, lib, **MODES[tag])
            draws = get_draws(folder, tag, hd)
            for coherent in [False, True] if t.activity else [False]:

                def predict(p, times):
                    v = rv_orbit(p, times)
                    if coherent:
                        rng = np.random.default_rng([2026122418, hd, list(MODES).index(tag)])
                        a = linear_draws(t, p, rng)
                        v += a[:, 3:] @ t.act(times).T
                    return v

                rows, cv, season = test_pairs(hd, tag, draws, predict, coherent)
                estimates.extend(rows)
                checks.extend(cv)
                seasons.append(season)
                print(tag, hd, coherent, season["fractional_sd_gain_p50"], flush=True)
    write(estimates, "visits", out)
    write(checks, "visits_validation", out)
    write(seasons, "seasons", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    p.add_argument("--out", type=Path, default=OUT)
    run(**vars(p.parse_args()))
