"""Differential 963-day injections into *synthetic* windows at predicted GOST visits."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr, ndtri
from scipy.optimize import minimize_scalar

from binary import (
    DEFAULT,
    EPOCH,
    FILES,
    REF_A,
    TAU,
    YEAR,
    Joint,
    ellipse,
    forecast_branch,
    load,
    outer,
    provenance,
    save_json,
    sky,
    unpack,
    write_table,
)

SCALE = np.array([58.9, 176.8])[:, None]  # assumed mas per sample
RATIOS = (0.035, 0.05625, 0.075)
AMPLITUDE, NOISE = 0.20, 0.27
PHASES = np.arange(12) / 12
GRID = np.arange(720) / 720
CUTOFF = 2451545 + YEAR * 19.5


def visits(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream, skipinitialspace=True))
    if any(r["Target"].strip() != "HD41004" for r in rows):
        raise ValueError("Wrong GOST target")
    g = np.array(
        [
            [
                float(row[k])
                for k in (
                    "ObservationTimeAtBarycentre[BarycentricJulianDateInTCB]",
                    "scanAngle[rad]",
                    "parallaxFactorAlongScan",
                )
            ]
            for row in rows
        ]
    )
    if not np.isfinite(g).all() or np.any(np.diff(g[:, 0]) <= 0):
        raise ValueError("Require time-ordered finite GOST rows")
    return len(g), g[g[:, 0] < CUTOFF].T


def scan(xy, h):
    east, north = xy
    s, c = np.sin(h), np.cos(h)
    return np.array([east * s + north * c, -east * c + north * s])


def orbit(t, h, phases):
    m = TAU * ((t - REF_A) / 963.0 + np.asarray(phases)[:, None])
    u, v, _ = ellipse(m, 0.74, np.radians(97.0))
    return scan(sky(u, v, 1.1, 0.4), h)


def profile(center, size, mixture):
    """Sample-integrated Gaussian mixture and its center derivative."""
    d = np.arange(size) - center[:, None]
    val, grad = np.zeros_like(d), np.zeros_like(d)
    for weight, width in mixture:
        lo, hi = (d - 0.5) / width, (d + 0.5) / width
        val += weight * (ndtr(hi) - ndtr(lo))
        grad += weight * (np.exp(-0.5 * lo ** 2) - np.exp(-0.5 * hi ** 2)) / (width * np.sqrt(TAU))
    return val, grad


def psf(xy, mismatch=False):
    # Analytic AF2–9 model from HD41004_Image_Fit/twoD.py, fixed widths.
    x, dx = profile(xy[0], 18, ((0.68, 0.69 if mismatch else 0.67), (0.21, 1.48), (0.11, 4.0)))
    y, dy = profile(xy[1], 12, ((0.85, 0.78 if mismatch else 0.76), (0.15, 1.8)))
    return np.stack(
        [
            x[:, :, None] * y[:, None, :],
            dx[:, :, None] * y[:, None, :],
            x[:, :, None] * dy[:, None, :],
        ]
    )


def fit_window(image, guess, sep, ratio):
    """Refit the common AL/AC translation, flux and flat background per window."""
    xy = guess.copy()
    amp, bg = np.ones(len(image)), np.zeros(len(image))
    for _ in range(12):
        z, dx, dy = psf(xy) + ratio * psf(xy + sep)
        model = amp[:, None, None] * z + bg[:, None, None]
        jac = np.stack(
            [dx * amp[:, None, None], dy * amp[:, None, None], z, np.ones_like(z)], axis=-1
        ).reshape(len(z), -1, 4)
        weights = 1 / np.maximum(model.reshape(len(z), -1), 0.001)
        lhs = (jac * weights[..., None]).transpose(0, 2, 1)
        rhs = lhs @ (image - model).reshape(len(z), -1, 1)
        delta = np.linalg.solve(lhs @ jac, rhs)[:, :, 0]
        xy += delta[:, :2].T
        amp += delta[:, 2]
        bg += delta[:, 3]
        if np.max(np.abs(delta)) < 1e-9:
            return xy
    raise RuntimeError("Image fit did not converge")


def orbit_projection(model, x, t, h, pf):
    """Profile out the local six-state outer orbit and seven scan terms.

    Evaluate the joint RV/relative residual derivatives at the reference orbit.
    These external data stay fixed in the paired differences. Keep inner
    elements fixed. Allow signed local outer perturbations even at a bound.
    """
    s, c, dt = np.sin(h), np.cos(h), (t - EPOCH) / YEAR
    nuisance = np.c_[s, c, dt * s, dt * c, pf, np.sin(3 * h), np.cos(3 * h)]

    def response(p):
        xy, _ = outer(t, p, model.total, model.plx)
        al = -model.mb / model.total * model.plx * scan(xy, h)[0]
        return np.r_[model.residual(p), al / NOISE]

    delta = np.diag([1e-4, 1e-4, 1e-4, 1e-5, 1e-5, 1e-6])
    design = np.array(
        [
            (response(x + d) - response(x - d)) / (2 * d[j])
            for j, d in enumerate(np.pad(delta, ((0, 0), (0, len(x) - 6))))
        ]
    ).T
    extras = np.zeros((len(design), nuisance.shape[1]))
    extras[-len(t) :] = nuisance
    full = np.column_stack([design, extras])
    if np.linalg.matrix_rank(full) < full.shape[1]:
        raise ValueError("Rank deficient scan/orbit design")
    # AL block of the joint residual projector. This block alone is not idempotent.
    basis = np.linalg.qr(full, mode="reduced")[0][-len(t) :]
    return np.eye(len(t)) - basis @ basis.T


def measure(delta, phase, template, bank, Q, grouped, t, h):
    weighted = Q @ template
    power = weighted @ template
    gain = weighted @ delta / (AMPLITUDE * power)
    # Scan over phase with a nonnegative amplitude, fixed sky orientation.
    scores = bank @ (Q @ delta)
    norm = np.sum((bank @ Q) * bank, axis=1)
    j = np.argmax(scores / np.sqrt(norm))

    def negative_score(trial):
        unit = orbit(t, h, [trial])[0, 0]
        w = Q @ unit
        return -(w @ delta) / np.sqrt(w @ unit)

    step = 1 / len(GRID)
    best = minimize_scalar(
        negative_score,
        method="bounded",
        bounds=(GRID[j] - step, GRID[j] + step),
        options={"xatol": 1e-10},
    )
    if not best.success:
        raise RuntimeError("Could not refine phase")
    unit = orbit(t, h, [best.x])[0, 0]
    alpha = max((unit @ Q @ delta) / (unit @ Q @ unit), 0.0)
    bias = (best.x - phase + 0.5) % 1 - 0.5 if alpha > 1e-10 else None
    # Median one-sided upper endpoint at a blank signal, known phase.
    # Propagate only the AL noise. Other observations are conditioned on.
    def endpoint(variance):
        return ndtri(0.95) * NOISE * np.sqrt(variance) / (power * gain) if gain > 0 else None

    return dict(
        gain=gain,
        apparent_signed_mas=AMPLITUDE * gain,
        fitted_mas=alpha,
        phase_bias_cycles=bias,
        null95_mas=endpoint(weighted @ weighted),
        grouped95_mas=endpoint(weighted @ grouped @ weighted),
    )


def simulate(model, x, cadence, mismatch):
    t, h, pf = cadence
    groups = np.cumsum(np.r_[True, np.diff(t) > 4.0])
    white = np.eye(len(t))
    grouped = 0.5 * (white + (groups[:, None] == groups))
    Q = orbit_projection(model, x, t, h, pf)
    sep = scan(model.plx * outer(t, x, model.total, model.plx)[0], h) / SCALE
    rng = np.random.default_rng(41004)
    center = np.array([[8.5], [5.5]]) + rng.uniform(-0.5, 0.5, sep.shape)
    bank = orbit(t, h, GRID)[0]
    shifts = orbit(t, h, PHASES)
    rows = []
    for q in RATIOS:
        primary, secondary = psf(center, mismatch)[0], psf(center + sep, mismatch)[0]
        baseline = fit_window(primary + q * secondary, center, sep, q)
        for star in ("A", "B"):
            for phase, motion in zip(PHASES, shifts.transpose(1, 0, 2)):
                shift = AMPLITUDE * motion / SCALE
                if star == "A":
                    image = psf(center + shift, mismatch)[0] + q * secondary
                else:
                    image = primary + q * psf(center + sep + shift, mismatch)[0]
                # Separation held to the outer orbit during the image fit.
                delta = (fit_window(image, center, sep, q) - baseline)[0] * SCALE[0, 0]
                result = measure(delta, phase, motion[0], bank, Q, grouped, t, h)
                if star == "B":  # only interpret B as leakage into A
                    result["null95_mas"] = result["grouped95_mas"] = None
                rows.append(
                    dict(
                        psf="wider" if mismatch else "matched",
                        q=q,
                        injected=star,
                        phase=phase,
                        **result
                    )
                )
    return rows


def summarize(rows):
    for mismatch in ("matched", "wider"):
        for q in RATIOS:
            block = [r for r in rows if r["psf"] == mismatch and r["q"] == q]

            def values(key, star="A"):
                return np.array([r[key] for r in block if r["injected"] == star])

            yield dict(
                psf=mismatch,
                q=q,
                median_A_gain=np.median(values("gain")),
                max_abs_A_phase_days=963 * np.max(abs(values("phase_bias_cycles"))),
                median_A_fitted_mas=np.median(values("fitted_mas")),
                median_B_to_A_gain=np.median(values("gain", "B")),
                median_abs_B_phase_days=963 * np.median(abs(values("phase_bias_cycles", "B"))),
                max_abs_B_to_A_gain=np.max(abs(values("gain", "B"))),
                white95_median_mas=np.median(values("null95_mas")),
                white95_min_mas=min(values("null95_mas")),
                white95_max_mas=max(values("null95_mas")),
                grouped95_median_mas=np.median(values("grouped95_mas")),
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=DEFAULT)
    cli.add_argument("--out", type=Path, default=Path("results"))
    args = cli.parse_args()
    model = Joint(load(args.data))
    x = unpack(forecast_branch(args.out))
    fit = json.loads((args.out / "fit.json").read_text())
    if fit["input_sha256"] != provenance([args.data / name for name in FILES]):
        raise ValueError("Refit the changed inputs before simulating")
    path = args.data / "HD41004_gost.csv"
    n, visits_used = visits(path)
    rows = simulate(model, x, visits_used, False) + simulate(model, x, visits_used, True)
    write_table(args.out / "injections.tsv", rows)
    write_table(args.out / "forecast.tsv", list(summarize(rows)))
    save_json(
        args.out / "forecast.json",
        dict(
            kind="synthetic images on GOST predictions",
            input_sha256=provenance([path, args.out / "fixed.tsv"]),
            total_GOST=n,
            used_GOST=len(visits_used[0]),
            groups=int(1 + sum(np.diff(visits_used[0]) > 4)),
            cutoff_jd=CUTOFF,
            phase_trials=len(rows),
            visits_per_trial=len(visits_used[0]),
            reference_outer_state=x[:6].tolist(),
            input_mas=AMPLITUDE,
            noise_mas=NOISE,
            seed=41004,
            true_Gaia_windows=0,
        ),
    )
