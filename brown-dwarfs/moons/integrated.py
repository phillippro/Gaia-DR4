"""Integrate circular and eccentric orbital support over the full 1--300 d range for 2M1510 B.

This is conditional on one selected star and on the specified model and
priors. The survey-wide resampling and this integrated comparison answer
different questions. No occurrence or discovery probability is inferred.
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
from modes import physical_draws
from robust import calibration_terms
from search import MAX_DAY, MIN_DAY, Scan, reflex
from survey import SEED
from velocities import KM_PER_AU_DAY, contrast, obs

REPS = 8
POWER = 19
ECCENTRIC_POWER = 18


def orbit_blocks(z, s, t, rv, period, eccentric=False, proposal=None):
    """Each row has a common orbit, astrometric likelihoods, and RV ratio.

    Draw period uniform in log, with extra samples targeting the main
    frequency interval. Correct the mixture exactly by importance weighting.
    """
    freq = 1 / period
    half = HALF_WIDTH / s.span
    llo = np.log(1 / (freq + half))
    lhi = np.log(1 / (freq - half))
    width = np.log(MAX_DAY / MIN_DAY)
    prior_local = (lhi - llo) / width
    if rv is None:
        if eccentric:
            raise ValueError("Supply velocity times for eccentric projection")
        dt = np.array([])
    else:
        dt, vel, err = obs(rv, 0.0, 0.0)
        _, v0 = contrast(vel, err)
    for start in range(0, len(z), 4096):
        block = z[start : start + 4096]
        frac, mass, cosi, phase, node = block[:, :5].T
        lp = np.where(
            frac < 0.25,
            llo + 4 * frac * (lhi - llo),
            np.log(MIN_DAY) + (frac - 0.25) * width / 0.75,
        )
        if proposal is None:
            local = (lp >= llo) & (lp <= lhi)
            prior_weight = 1 / (0.75 + 0.25 * local / prior_local)
        else:
            lp, prior_weight = proposal(frac)
            local = (lp >= llo) & (lp <= lhi)
        p = np.exp(lp)
        if eccentric:
            mass, e, sky, pred = physical_draws(
                block, period, s, t.mass_for_sim_mj, t.parallax_mas, True, dt, frequency=1 / p
            )
        else:
            b = 2 * np.pi / p
            mass = 0.05 + mass * (min(13.0, 0.3 * t.mass_for_sim_mj) - 0.05)
            axis = reflex(p, mass, t.mass_for_sim_mj, t.parallax_mas)
            c = 2 * cosi - 1
            phase = phase * 2 * np.pi
            node = node * 2 * np.pi
            y = b[:, None] * s.t + phase[:, None]
            x = axis[:, None] * np.cos(y)
            h = (axis * c)[:, None] * np.sin(y)
            cn, sn = np.cos(node)[:, None], np.sin(node)[:, None]
            sky = (x * cn - h * sn) * s.data.u.to_numpy() + (x * sn + h * cn) * s.data.v.to_numpy()
            k = axis * np.sqrt(1.0 - c * c) * b * KM_PER_AU_DAY / t.parallax_mas
            pred = k[:, None] * np.cos(b[:, None] * dt + phase[:, None])
        if rv is not None:
            _, r = contrast(pred, err)
            lr = np.exp(-0.5 * np.sum(r * r, axis=1)) * np.cosh(r @ v0)
        else:
            lr = np.ones(len(p))
        yield p, mass, local, prior_weight, lr, sky, e if eccentric else None, prior_local


def draws(z, scans, t, rv, period, eccentric=False):
    s = scans["nominal"]
    if not all(np.array_equal(s.t, r.t) for r in scans.values()):
        raise ValueError("Different times in the four 2M1510 reductions")
    result = []
    for p, mass, local, prior_weight, lr, sky, e, prior_local in orbit_blocks(
        z, s, t, rv, period, eccentric
    ):
        columns = [p, mass, local, prior_weight, lr]
        for name in MODELS:
            m = scans[name]
            a = sky / m.sigma[None, :]
            delta = 2 * (a @ m.z) - np.einsum("ij,ij->i", a, a) + np.sum((a @ m.q) ** 2, axis=1)
            # Same nuisance design and proper motions in both models.
            columns.extend([np.exp(0.5 * delta), np.exp(-0.5 * m.df0 * np.log1p(-delta / m.chi))])
        if eccentric:
            columns.append(e)
        result.append(np.column_stack(columns))
    return np.vstack(result), prior_local


def summarize(data, eccentric=False):
    day, mass, local, wt, rv = data[:, :5].T
    if eccentric:
        e = data[:, -1]
        shapes = [("uniform", wt), ("low e", wt * 2 * (1 - e / 0.9))]
    else:
        shapes = [("circular", wt)]
    rows = []
    for i, name in enumerate(MODELS):
        for j, kind in enumerate(["fixed", "integrated"]):
            x = data[:, 5 + 2 * i + j]
            for shape, weight in shapes:
                for prior, w in [("uniform", weight), ("log uniform", weight / mass)]:
                    w = w / w.sum()
                    astro = w * x
                    joint = astro * rv
                    rows.append(
                        dict(
                            shape=shape,
                            variant=name,
                            noise_scale=kind,
                            mass_prior=prior,
                            astrometry_ratio=astro.sum(),
                            joint_ratio=joint.sum(),
                            relative_rv=joint.sum() / astro.sum(),
                            local_fraction=(joint @ local) / joint.sum(),
                            long_fraction=(joint @ (day > 100)) / joint.sum(),
                            mean_mj=joint @ mass / joint.sum(),
                            ess=joint.sum() ** 2 / (joint @ joint),
                        )
                    )
    return rows


def compare(root, out, meta, samples, power=None, reps=REPS, eccentric=False):
    if power is None:
        power = ECCENTRIC_POWER if eccentric else POWER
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
        z = qmc.Sobol(
            7 if eccentric else 5, scramble=True, seed=SEED + 9000 + j + 100 * eccentric
        ).random_base2(power)
        values, prior_local = draws(z, scans, t, rv, p, eccentric)
        rows = summarize(values, eccentric)
        data.extend(dict(rep=j, **r) for r in rows)
        print(
            "Full period integration",
            "eccentric" if eccentric else "circular",
            j + 1,
            "of",
            reps,
            flush=True,
        )
    df = pd.DataFrame(data)
    results = []
    keys = ["variant", "noise_scale", "mass_prior"] + (["shape"] if eccentric else [])
    for key, frame in df.groupby(keys, sort=False):
        row = dict(
            source_id=WIDE,
            **dict(zip(keys, key)),
            n_rep=reps,
            n_per_rep=2 ** power,
            min_effective_weight=frame.ess.min(),
            prior_local=prior_local
        )
        for col in [
            "astrometry_ratio",
            "joint_ratio",
            "relative_rv",
            "local_fraction",
            "long_fraction",
            "mean_mj",
        ]:
            a = frame[col].to_numpy()
            row[col] = np.mean(a)
            row[col + "_se"] = np.std(a, ddof=1) / np.sqrt(reps)
        results.append(row)
    filename = "integrated_eccentric.csv" if eccentric else "integrated.csv"
    pd.DataFrame(results).to_csv(out / filename, index=False, float_format="%.10g")
