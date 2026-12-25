"""Local parameter stability if the observed circular signal were present.

This is an alternative-model bootstrap within one frequency neighbourhood.
It measures conditional precision, not detection confidence or orbital odds.
"""
import numpy as np
import pandas as pd

from calibrated import corrected
from catalog import table
from epochs import design
from followup import B16, WIDE, local
from long_checks import J05, J19
from physical import coefficients, semiaxis
from robust import calibration_terms
from search import Scan, angular, dark_mass, wave
from survey import NOISE, SEED


def rv_scale(coeff, period, plx):
    a, b = np.linalg.svd(np.asarray(coeff).reshape(-1, 2, 2), compute_uv=False).T
    # For a projected circle b/a = |cos(i)|.
    return (
        np.sqrt(np.maximum(0.0, a * a - b * b))
        / plx
        * (2 * np.pi * 149597870.7)
        / (86400.0 * period)
    )


def local_trials(d, x, p, mass, plx, sid, count, halfwidth=0.65, long_max=900.0):
    z = Scan(d, x, build=False)
    opt = local(z, p)
    p = opt["day"]
    low = max(1 / p - halfwidth / z.span, 1 / (long_max if p > 300 else 300))
    high = min(1 / p + halfwidth / z.span, 1 / (300 if p > 300 else 1))
    z.build(np.linspace(low, high, 301))
    coeff = coefficients(z)
    alternative = Scan(d, np.column_stack([x, wave(d, p)]), build=False)
    sky = np.array([opt[b] for b in ("cos_E", "sin_E", "cos_N", "sin_N")])
    signal = wave(d, p) @ sky / z.sigma
    base = dict(
        day=p,
        alpha_mas=angular(sky)[0],
        assumed_host_mj=mass,
        assumed_plx=plx,
        conditional_mj=dark_mass(p, angular(sky)[0], mass, plx),
        conditional_rv_kms=rv_scale(sky, p, plx)[0],
    )
    rows = []
    for k, kind in enumerate(NOISE):
        rng = np.random.default_rng([SEED, 7202, k, int(sid)])
        noise = alternative.noise(rng, count, kind)
        y = z.resid(noise + signal[:, None])
        indices, samples = [], []
        for i in range(0, count, 192):
            proj = z.bank @ y[:, i : i + 192]
            j = np.einsum("ijk,ijk->ik", proj, proj).argmax(axis=0)
            w = proj[j, :, np.arange(len(j))]
            samples.append(np.einsum("nij,nj->ni", coeff[j], w))
            indices.extend(j)
        idx = np.asarray(indices)
        fitted = np.vstack(samples)
        periods = z.period[idx]
        axes = semiaxis(fitted)
        masses = np.array([dark_mass(p0, aa, mass, plx) for p0, aa in zip(periods, axes)])
        rv = rv_scale(fitted, periods, plx)
        row = dict(
            **base,
            noise=kind,
            n=count,
            edge_fraction=np.mean((idx == 0) | (idx == len(z.freq) - 1))
        )
        for label, values in [
            ("day", periods),
            ("axis_mas", axes),
            ("dark_mj", masses),
            ("rv_kms", rv),
        ]:
            for tag, q in zip(
                ["p025", "p16", "p50", "p84", "p975"], [0.025, 0.16, 0.50, 0.84, 0.975]
            ):
                row[tag + "_" + label] = np.quantile(values, q)
        rows.append(row)
    return rows


def measure(out, root, meta, samples, count=4999):
    shifts = pd.read_csv(out / "control_shifts.csv", dtype={"source_id": str, "transit_id": str})
    shortlist = table(out, "followup_details").set_index("source_id")
    long = table(out, "long_checks").set_index("source_id")
    rows = []
    for sid in [WIDE, B16, J05, J19]:
        t = meta.loc[meta.source_id == sid].iloc[0]
        d = samples[sid][0]
        trial = (shortlist if sid in (WIDE, B16) else long).loc[sid, "day"]
        variants = [("nominal", d, design(d))]
        if sid in (WIDE, B16):
            field, _ = corrected(d, shifts[shifts.source_id == sid])
            inst = np.column_stack([design(field), calibration_terms(field, root)])
            variants.extend([("field", field, design(field)), ("field+instrument", field, inst)])
        for label, v, x in variants:
            plx = t.parallax_other if sid in (J05, J19) else t.parallax_mas
            vals = local_trials(v, x, trial, t.mass_for_sim_mj, plx, sid, count)
            rows.extend(dict(name=t["name"], source_id=sid, variant=label, **b) for b in vals)
        print("Conditional bootstrap", t["name"], flush=True)
    pd.DataFrame(rows).to_csv(out / "conditional.csv", index=False, float_format="%.10g")
