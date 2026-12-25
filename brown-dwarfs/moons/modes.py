"""Predictive check of the 82 and 164 d neighbourhoods with eccentricity.

This is a local comparison conditional on one of these two neighbourhoods.
It does not average over the period search or calibrate an eccentric discovery.
"""
import numpy as np
import pandas as pd
from scipy.stats import qmc

from calibrated import corrected
from catalog import table
from download import ROOT
from epochs import design
from family import MODELS
from followup import WIDE
from harmonics import HALF_WIDTH
from robust import calibration_terms
from search import Scan, reflex
from survey import SEED
from velocities import KM_PER_AU_DAY, contrast, obs

POWER = 16
REPS = 4


def kepler(mean, e):
    # A signed offset provides good starting values near high-e pericentre.
    angle = mean + 0.85 * e * np.sign(np.sin(mean))
    for _ in range(15):
        delta = (angle - e * np.sin(angle) - mean) / (1 - e * np.cos(angle))
        angle -= delta
        if np.max(abs(delta)) < 3.0e-12:
            break
    else:
        raise ArithmeticError("Nonconvergent ellipse")
    return np.cos(angle), np.sin(angle)


def physical_draws(z, center, s, host, plx, allow_e, dt, frequency=None):
    freq = 1 / center + (2 * z[:, 0] - 1) * HALF_WIDTH / s.span if frequency is None else frequency
    m = 0.05 + z[:, 1] * (min(0.3 * host, 13.0) - 0.05)
    c = 2 * z[:, 2] - 1
    om = 2 * np.pi * z[:, 3]
    node = 2 * np.pi * z[:, 4]
    e = 0.9 * z[:, 5] if allow_e else np.zeros(len(z))
    phase = 2 * np.pi * z[:, 6] if allow_e else np.zeros(len(z))
    axis = reflex(1 / freq, m, host, plx)
    co, so, cn, sn = np.cos(om), np.sin(om), np.cos(node), np.sin(node)
    root = np.sqrt(1.0 - e * e)
    b = 2 * np.pi * freq
    mean = b[:, None] * np.concatenate((s.t, dt))[None, :] - phase[:, None]
    if frequency is not None:
        mean = np.remainder(mean + np.pi, 2 * np.pi) - np.pi
    u, v = kepler(mean, e[:, None])
    cr, sr = u[:, -len(dt) :], v[:, -len(dt) :]
    speed = axis * np.sqrt(1.0 - c * c) / plx * b * KM_PER_AU_DAY
    rv = (
        speed[:, None]
        * (co[:, None] * root[:, None] * cr - so[:, None] * sr)
        / (1 - e[:, None] * cr)
    )
    x = u[:, : len(s.t)] - e[:, None]
    y = v[:, : len(s.t)] * root[:, None]
    a = axis[:, None] * (co[:, None] * x - so[:, None] * y)
    h = (axis * c)[:, None] * (so[:, None] * x + co[:, None] * y)
    east = cn[:, None] * a - sn[:, None] * h
    north = sn[:, None] * a + cn[:, None] * h
    sky = east * s.data.u.to_numpy() + north * s.data.v.to_numpy()
    return m, e, sky, rv


def integrate(z, scans, host, plx, center, allow_e, rv):
    dt, v, err = obs(rv, 0, 0)
    _, resid = contrast(v, err)
    baseline = scans["nominal"]
    data = []
    for i in range(0, len(z), 2048):
        m, e, sky, velocity = physical_draws(
            z[i : i + 2048], center, baseline, host, plx, allow_e, dt
        )
        _, q = contrast(velocity, err)
        rv_ratio = np.exp(-0.5 * np.sum(q * q, axis=1)) * np.cosh(q @ resid)
        weights = []
        for name, s in scans.items():
            if not np.array_equal(s.t, baseline.t):
                raise ValueError("Time selections differ across reductions")
            a = sky / s.sigma[None, :]
            norm = np.einsum("ij,ij->i", a, a) - np.sum((a @ s.q) ** 2, axis=1)
            weights.append(np.exp(a @ s.z - 0.5 * norm))
        data.append(np.column_stack([m, e, rv_ratio, *weights]))
    values = np.vstack(data)
    m, e, ratio = values[:, :3].T
    rows = []
    for j, name in enumerate(scans):
        for mass_prior, factor in [("uniform", np.ones(len(z))), ("log uniform", 1 / m)]:
            for ep, wt in (
                [("uniform", np.ones(len(z))), ("low e", 2 * (1 - e / 0.9))]
                if allow_e
                else [("circular", np.ones(len(z)))]
            ):
                prior = wt * factor
                ast = prior * values[:, 3 + j]
                joint = ast * ratio
                rows.append(
                    dict(
                        variant=name,
                        mass_prior=mass_prior,
                        shape=ep,
                        local_ast=ast.sum() / prior.sum(),
                        local_joint=joint.sum() / prior.sum(),
                        relative_rv=joint.sum() / ast.sum(),
                        mean_mass_mj=(joint @ m) / joint.sum(),
                        mean_e=(joint @ e) / joint.sum(),
                        joint_high_e=joint[e >= 0.8].sum() / joint.sum(),
                        effective_joint=joint.sum() ** 2 / (joint @ joint),
                    )
                )
    return rows


def compare(root, out, meta, samples, power=POWER, reps=REPS):
    t = meta.loc[meta.source_id == WIDE].iloc[0]
    d = samples[WIDE][0]
    p = table(out, "followup_details").set_index("source_id").loc[WIDE, "day"]
    shifts = table(out, "control_shifts")
    field, _ = corrected(d, shifts[shifts.source_id == WIDE])
    rv = table(ROOT, "nirspec")
    scans = {}
    for name in MODELS:
        v = field if name.startswith("field") else d
        x = design(v)
        if "instrument" in name:
            x = np.column_stack([x, calibration_terms(v, root)])
        scans[name] = Scan(v, x, build=False)
    data = []
    for j in range(reps):
        z = qmc.Sobol(7, scramble=True, seed=SEED + 2004 + j).random_base2(power)
        for factor in (1, 2):
            for ecc in (False, True):
                rows = integrate(z, scans, t.mass_for_sim_mj, t.parallax_mas, p * factor, ecc, rv)
                data.extend(dict(rep=j, multiplier=factor, **r) for r in rows)
        print("Conditional orbital integration", j + 1, "of", reps, flush=True)
    results = []
    df = pd.DataFrame(data)
    keys = ["variant", "mass_prior", "shape", "multiplier"]
    for key, frame in df.groupby(keys, sort=False):
        variant, mass_prior, shape, mult = key
        ref = df[
            (df.variant == variant)
            & (df.mass_prior == mass_prior)
            & (df["shape"] == "circular")
            & (df.multiplier == 1)
        ]
        row = dict(
            source_id=WIDE,
            **dict(zip(keys, key)),
            center_d=p * mult,
            n_rep=reps,
            n_per_rep=2 ** power,
            min_effective_weight=frame.effective_joint.min()
        )
        for col in [
            "local_ast",
            "local_joint",
            "relative_rv",
            "mean_mass_mj",
            "mean_e",
            "joint_high_e",
        ]:
            a = frame[col].to_numpy()
            if col.startswith("local_"):
                a = a / ref[col].to_numpy()
            row[col] = np.mean(a)
            row[col + "_se"] = np.std(a, ddof=1) / np.sqrt(reps)
        results.append(row)
    pd.DataFrame(results).to_csv(out / "mode_comparison.csv", index=False, float_format="%.10g")
