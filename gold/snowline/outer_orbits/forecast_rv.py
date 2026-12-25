"""Out-of-time HIRES checks, RV forecasts and eccentricity information for new observations."""
import argparse
from datetime import date
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.special import logsumexp

from kepler_fit import HD, INPUT, OUT, JREF, DAYS, Target, orbital_xy, input_table
from sample import MODES
from posterior import write


def get_draws(folder, tag, hd):
    with np.load(folder / f"draws_{tag}_{hd}.npz") as z:
        return [z[name] for name in sorted(z.files)]


def rv_orbit(p, time):
    # Vectorize in blocks to limit storage when predicting long time sequences.
    t = time[None, :]
    pieces = []
    for j in range(0, len(p), 512):
        q = p[j : j + 512].T[:, :, None]
        v = orbital_xy(t, q)[2]
        if q[11].max() > 0.0:
            v += orbital_xy(t, q[11:])[2]
        pieces.append(v)
    return np.vstack(pieces)


def linear_draws(t, p, rng):
    """Draw offsets and the two activity coefficients conditional on each orbit."""
    a = t.rv
    idx = a[:, 3].astype(int)
    A = np.column_stack((np.eye(3)[idx], a[:, 4:]))
    means = t.evaluate(p)[:, 4:9]
    parts = []
    for j in range(0, len(p), 512):
        b = p[j : j + 512]
        var = b[:, 8 + idx] ** 2 + a[None, :, 2]
        gram = (A.T[None, :, :] / var[:, None, :]) @ A
        gram[:, 3, 3] += 1.0
        gram[:, 4, 4] += 1.0
        s = np.linalg.cholesky(gram)
        z = rng.normal(size=(len(b), 5))
        parts.append(np.linalg.solve(s.transpose(0, 2, 1), z[:, :, None])[:, :, 0])
    return means + np.vstack(parts)


def temporal(t, p, seed):
    """No velocities after the last CLS visit to that star are used for fitting."""
    r = input_table("hires")
    r = r[(r.hd == t.hd) & r.later]
    if r.BJD.min() <= t.rv[:, 0].max() or set(r.tel) != {"j"}:
        raise ValueError("Temporal check leaked data or changed instrument")
    rng = np.random.default_rng(seed)
    j = t.instruments.index("j")
    coef = linear_draws(t, p, rng)
    v = rv_orbit(p, r.BJD.values)
    v += coef[:, j, None] + coef[:, 3:] @ t.act(r.BJD.values).T
    noise = np.sqrt(r.e_RVcor.to_numpy() ** 2 + p[:, 8 + j, None] ** 2)
    predictive = v + rng.normal(size=v.shape) * noise
    actual = r.RVcor.to_numpy()
    # Difference between the mean of the last and first quartile of later times.
    n = len(r)
    m = max(1, n // 4)

    def change(a):
        return np.mean(a[..., -m:], axis=-1) - np.mean(a[..., :m], axis=-1)

    visits = []
    for k, (_, b) in enumerate(r.iterrows()):
        q = np.percentile(predictive[:, k], [2.5, 16.0, 50.0, 84.0, 97.5])
        visits.append(
            dict(
                hd=t.hd,
                jd=b.BJD,
                observed=b.RVcor,
                error=b.e_RVcor,
                p025=q[0],
                p16=q[1],
                p50=q[2],
                p84=q[3],
                p975=q[4],
                residual=b.RVcor - q[2],
                outside95=int(not q[0] <= actual[k] <= q[4]),
                cdf=np.mean(predictive[:, k] <= actual[k]),
            )
        )
    summary = dict(
        hd=t.hd,
        early=len(t.rv),
        cut=t.cut,
        heldout=n,
        first=r.BJD.min(),
        last=r.BJD.max(),
        outside95=sum(a["outside95"] for a in visits),
        mean_abs=np.mean([abs(a["residual"]) for a in visits]),
    )
    if n >= 2:
        d = change(predictive)
        obs = change(actual)
        q = np.percentile(d, [2.5, 16.0, 50.0, 84.0, 97.5])
        summary.update(
            each_end=m,
            change=obs,
            change_p025=q[0],
            change_p16=q[1],
            change_p50=q[2],
            change_p84=q[3],
            change_p975=q[4],
            cdf_change=np.mean(d <= obs),
        )
    return visits, summary


def information(e, velocity, noise, resolution=24):
    """Integrate the expected posterior variance on a fine uniform velocity grid.
    The new instrument offset is arbitrary. Only the difference is observed.
    """
    if e.shape != velocity.shape or noise <= 0.0:
        raise ValueError("Wrong prediction inputs")
    sd = np.sqrt(2.0) * noise
    step = sd / resolution
    mean = e.mean()
    a = e - mean
    var = np.mean(a * a)
    if var <= 0.0:
        raise ValueError("No eccentricity spread")
    y = (velocity - velocity.min()) / step
    start = y.astype(int)
    fraction = y - start
    size = start.max() + int(np.ceil(16.0 * resolution)) + 3
    j = start + int(8 * resolution)
    if size > 2000000:
        raise ValueError("Inspect predicted velocity span")

    def smooth(w):
        h = np.bincount(j, (1.0 - fraction) * w, minlength=size) + np.bincount(
            j + 1, fraction * w, minlength=size
        )
        return gaussian_filter1d(h, resolution, mode="constant", truncate=7.0) / len(y)

    p, b, c = smooth(np.ones(len(a))), smooth(a), smooth(a * a)
    ok = p > 1.0e-16
    assert abs(p[ok].sum() - 1) < 1.0e-9
    assert abs(c[ok].sum() / var - 1.0) < 1.0e-8
    vv = np.maximum(0.0, c[ok] / p[ok] - (b[ok] / p[ok]) ** 2)
    expected = p[ok] @ vv
    mean_sd = p[ok] @ np.sqrt(vv)
    if expected > var + 1.0e-9:
        raise ArithmeticError("Increase in expected variance")
    return dict(
        prior_sd=np.sqrt(var),
        rms_sd=np.sqrt(expected),
        mean_sd=mean_sd,
        fractional_variance_gain=1.0 - expected / var,
        fractional_sd_gain=1.0 - np.sqrt(expected / var),
        absolute_sd_gain=np.sqrt(var) - np.sqrt(expected),
    )


def january(year):
    return 2451545.0 + (date(year, 1, 15) - date(2000, 1, 1)).days


def forecast(t, tag, p, run, full):
    years = np.arange(2027, 2033)
    times = np.array([january(int(year)) for year in years])
    v = rv_orbit(p, times)
    rows = []
    for i, yr in enumerate(years[:-1]):
        for j in range(i + 1, len(times)):
            if not full and (i != 0 or j not in (1, 3, 5)):
                continue
            change = v[:, j] - v[:, i]
            lo, median, hi = np.percentile(change, [16, 50, 84])
            for noise in [3.0, 6.0, 12.0] if full else [6.0]:
                stats = information(p[:, 1], change, noise)
                rows.append(
                    dict(
                        hd=t.hd,
                        mode=tag,
                        ensemble=run,
                        year1=yr,
                        year2=years[j],
                        jd1=times[i],
                        jd2=times[j],
                        per_visit=noise,
                        delta16=lo,
                        delta50=median,
                        delta84=hi,
                        **stats,
                    )
                )
    return rows


def run(folder, out, lib, tags):
    points, checks, future, repeats = [], [], [], []
    for tag in tags:
        for hd in HD:
            t = Target(hd, lib, **MODES[tag])
            draws = get_draws(folder, tag, hd)
            p = np.vstack(draws)
            if tag == "early":
                r, s = temporal(t, p, [2026122413, hd])
                points.extend(r)
                checks.append(s)
                print("Temporal", s, flush=True)
            future.extend(forecast(t, tag, p, -1, True))
            for ix, b in enumerate(draws):
                repeats.extend(forecast(t, tag, b, ix, False))
    if points:
        write(points, "later_velocities", out)
        write(checks, "time_test", out)
    write(future, "forecast", out)
    write(repeats, "forecast_repeat", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=INPUT / "draws")
    p.add_argument("--tags", nargs="+", default=["joint", "early", "updated"])
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--lib", type=Path, required=True)
    run(**vars(p.parse_args()))
