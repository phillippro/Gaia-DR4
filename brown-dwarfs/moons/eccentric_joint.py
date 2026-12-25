"""Full 1–300 day comparison for 2M1510 B with eccentricity, shared errors and RV.

Use the same physical prior and scrambled draws as integrated.py. First
recover the uncorrelated results, then marginalise nine covariance models.
All odds are conditional on having selected this object for follow-up.
"""
import argparse
import hashlib
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import softmax
from scipy.stats import qmc

from calibrated import corrected
from catalog import orbit_table, table, targets
from correlation import SCALES, block_fit, gains
from download import ROOT
from epochs import EPOCH, design
from family import MODELS
from followup import WIDE
from harmonics import HALF_WIDTH
from integrated import ECCENTRIC_POWER, REPS, orbit_blocks
from robust import calibration_terms
from search import Scan
from shared_noise import SPECS
from survey import SEED, load_visits, prepare


def mixtures(s, period):
    models = [block_fit(s, period, g, r) for g, r in SPECS]
    prior = np.r_[0.5, np.full(len(models) - 1, 0.5 / (len(models) - 1))]
    lognull = np.stack([m.log_null for m in models], axis=1)
    weights = softmax(lognull + np.log(prior), axis=1)
    return models, weights


def blend(s, noise, sky):
    """Integrate over covariance using the null posterior weights.

    Returns arrays for scales [fixed, integrated] and for covariance
    alternatives [independent only, marginalised, correlated only].
    """
    models, weights = noise
    gain = gains(sky / s.sigma[None, :], models)
    chi = np.array([m.chi for m in models])[:, None]
    lr = np.array([np.exp(0.5 * gain), np.exp(-0.5 * s.df0 * np.log1p(-gain / chi))])
    if not np.isfinite(lr).all():
        raise ArithmeticError("Invalid likelihood ratio")
    mixed = np.einsum("ij,ijk->ik", weights, lr)
    partial = weights[:, 1:] / weights[:, 1:].sum(axis=1, keepdims=True)
    coloured = np.einsum("ij,ijk->ik", partial, lr[:, 1:])
    return np.stack([lr[:, 0], mixed, coloured], axis=1)


def integrate(scans, models, rv, t, period, seed, power):
    z = qmc.Sobol(7, scramble=True, seed=seed).random_base2(power)
    records = {}
    for day, mass, local, wt, lr, sky, e, base in orbit_blocks(
        z, scans["nominal"], t, rv, period, True
    ):
        rival = np.abs(1.0 / day - 0.5 / period) < HALF_WIDTH / scans["nominal"].span
        priors = [wt, wt / mass, wt * 2 * (1.0 - e / 0.9), wt * 2 * (1.0 - e / 0.9) / mass]
        for name, s in scans.items():
            vals = blend(s, models[name], sky)
            for j, w in enumerate(priors):
                key = (
                    name,
                    "uniform" if j % 2 == 0 else "log uniform",
                    "uniform" if j < 2 else "low e",
                )
                if key not in records:
                    records[key] = np.zeros((2, 3, 8))
                astro = vals * w
                joint = astro * lr
                rec = records[key]
                rec[:, :, 0] += w.sum()
                rec[:, :, 1] += astro.sum(axis=-1)
                rec[:, :, 2] += joint.sum(axis=-1)
                rec[:, :, 3] += joint[:, :, local].sum(axis=-1)
                rec[:, :, 4] += joint[:, :, rival].sum(axis=-1)
                rec[:, :, 5] += (joint * joint).sum(axis=-1)
                rec[:, :, 6] += (joint * mass).sum(axis=-1)
                rec[:, :, 7] += (joint * e).sum(axis=-1)
    rows = []
    for (name, prior, shape), rec in records.items():
        for i, scale in enumerate(SCALES):
            for j, noise in enumerate(["independent", "mixture", "shared only"]):
                norm, astro, joint, near, rival, squared, mass, ecc = rec[i, j]
                rows.append(
                    dict(
                        variant=name,
                        noise_scale=scale,
                        mass_prior=prior,
                        shape=shape,
                        covariance=noise,
                        prior_local=float(base),
                        white_weight=float(models[name][1][i, 0]),
                        astrometry_ratio=astro / norm,
                        joint_ratio=joint / norm,
                        relative_rv=joint / astro,
                        local_fraction=near / joint,
                        twice_fraction=rival / joint,
                        mean_mj=mass / joint,
                        mean_e=ecc / joint,
                        ess=joint ** 2 / squared,
                    )
                )
    return rows


def process(root, out, meta, samples, power=ECCENTRIC_POWER, reps=REPS):
    t = meta.loc[meta.source_id == WIDE].iloc[0]
    d = samples[WIDE][0]
    shifts = table(out, "control_shifts")
    field, _ = corrected(d, shifts[shifts.source_id == WIDE])
    period = table(out, "followup_details").set_index("source_id").loc[WIDE, "day"]
    rv = table(ROOT, "nirspec")
    scans = {}
    digest = hashlib.sha256()
    for module in [
        "eccentric_joint",
        "correlation",
        "integrated",
        "modes",
        "velocities",
        "epochs",
        "shared_noise",
        "search",
        "harmonics",
    ]:
        digest.update((ROOT / (module + ".py")).read_bytes())
    digest.update((ROOT / "nirspec.csv").read_bytes())
    digest.update(np.asarray([period, t.mass_for_sim_mj, t.parallax_mas, power]).tobytes())
    for name in MODELS:
        v = field if name.startswith("field") else d
        x = design(v)
        if "instrument" in name:
            x = np.column_stack([x, calibration_terms(v, root)])
        s = Scan(v, x, build=False)
        if not np.array_equal(s.t, d.day.to_numpy() - EPOCH):
            raise ValueError("Different visit times")
        scans[name] = s
        for arr in [s.t, s.x, s.data.y.to_numpy(), s.sigma]:
            digest.update(np.ascontiguousarray(arr).tobytes())
    models = {name: mixtures(s, period) for name, s in scans.items()}
    data = []
    cache = root / "joint_integration"
    cache.mkdir(exist_ok=True)
    for i in range(reps):
        seed = SEED + 9100 + i
        path = cache / (digest.hexdigest()[:18] + f"_{seed}.json")
        if not path.exists():
            rows = integrate(scans, models, rv, t, period, seed, power)
            with tempfile.NamedTemporaryFile("w", dir=cache, suffix=".part", delete=False) as f:
                json.dump(rows, f, allow_nan=False)
            Path(f.name).replace(path)
        data.extend(json.loads(path.read_text()))
        print("Eccentric Keck integration", i + 1, flush=True)
    df = pd.DataFrame(data)
    keys = ["variant", "noise_scale", "mass_prior", "shape", "covariance"]
    outrows = []
    for choice, frame in df.groupby(keys, sort=False):
        info = dict(
            source_id=WIDE,
            **dict(zip(keys, choice)),
            n_rep=reps,
            n_per_rep=2 ** power,
            min_effective_weight=frame.ess.min(),
            prior_local=frame.prior_local.iloc[0],
            null_white_weight=frame.white_weight.iloc[0],
        )
        for metric in [
            "astrometry_ratio",
            "joint_ratio",
            "relative_rv",
            "local_fraction",
            "twice_fraction",
            "mean_mj",
            "mean_e",
        ]:
            vals = frame[metric].to_numpy()
            info[metric] = np.mean(vals)
            info[metric + "_se"] = np.std(vals, ddof=1) / np.sqrt(reps)
        outrows.append(info)
    pd.DataFrame(outrows).to_csv(out / "eccentric_joint.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--power", type=int, default=ECCENTRIC_POWER)
    p.add_argument("--reps", type=int, default=REPS)
    args = p.parse_args()
    meta = targets(args.cache)
    _, samples, _ = prepare(meta, *load_visits(args.cache), orbit_table(args.cache))
    process(args.cache, args.out, meta, samples, args.power, args.reps)
