"""External check on the 2M1510 wide component using three Keck velocities.

Input: Triaud et al. (2020), Supplementary Table 3, arXiv:2001.07175.
Only the tertiary. The close eclipsing binary has separate measurements.
The RV data never enter the Gaia search or the choice of a trial period.
"""
import numpy as np
import pandas as pd
from scipy.special import chndtr
from scipy.stats import qmc

from calibrated import corrected
from catalog import table
from download import ROOT
from epochs import EPOCH, design
from family import MODELS
from followup import WIDE, local
from robust import calibration_terms
from search import Scan, dark_mass, reflex, wave
from survey import SEED

KM_PER_AU_DAY = 149597870.7 / 86400.0
REF_HJD = 55197.5 + EPOCH  # JD J2017.5 minus 2,400,000
N_REP = 4
POWER = 18
N_FREQ = 512
EXPERIMENTS = ((0.0, 0.0), (0.5, 0.0), (1.0, 0.0), (0.0, 0.5))


def line_of_sight(coeff):
    """Recover a third row making both columns orthogonal with equal length.

    The two allowed signs reflect the ascending-node ambiguity. No sky
    rotation, hand convention or additional phase offset may be fitted.
    """
    _, (a, b), vt = np.linalg.svd(np.asarray(coeff).reshape(2, 2))
    row = np.sqrt(max(0.0, a * a - b * b)) * vt[1]
    # Deterministic sign labels even if the SVD implementation changes.
    return -row if row[np.argmax(abs(row))] < 0 else row


def velocity(coeff, period, plx, dt):
    z = line_of_sight(coeff)
    speed = 2 * np.pi * KM_PER_AU_DAY / (plx * period)
    phase = (2 * np.pi / period) * np.asarray(dt)
    return (z[1] * np.cos(phase) - z[0] * np.sin(phase)) * speed, np.linalg.norm(z) * speed


def obs(rv, jitter, offset):
    t = rv.hjd_minus_2400000.to_numpy() - REF_HJD + offset
    sigma = np.hypot(((rv.plus_kms + rv.minus_kms) * 0.5).to_numpy(), jitter)
    return t, rv.rv_kms.to_numpy(), sigma


def contrast(values, sigma):
    mean = np.average(values, axis=-1, weights=sigma ** -2)
    return mean, (values - mean[..., None]) / sigma


def exact(rv, fit, plx):
    """Fit one RV offset for each sign and for a constant velocity."""
    coeff = [fit[k] for k in ("cos_E", "sin_E", "cos_N", "sin_N")]
    rows, pred = [], []
    for jitter, offset in EXPERIMENTS:
        t, v, err = obs(rv, jitter, offset)
        shape, k = velocity(coeff, fit["day"], plx, t)
        const, flat = contrast(v, err)
        for sign in (-1, 1):
            gamma, r = contrast(v - sign * shape, err)
            chi2 = r @ r
            rows.append(
                dict(
                    day=fit["day"],
                    alpha_mas=fit["alpha_mas"],
                    rv_kms=k,
                    span_kms=np.ptp(shape),
                    sign=sign,
                    jitter_kms=jitter,
                    time_offset_d=offset,
                    gamma_kms=gamma,
                    chi2=chi2,
                    flat_chi2=flat @ flat,
                    delta_chi2=chi2 - flat @ flat,
                    tail_df2=np.exp(-chi2 / 2),
                )
            )
            if jitter == 0 and offset == 0:
                for j in range(len(v)):
                    pred.append(
                        dict(
                            hjd_minus_2400000=rv.hjd_minus_2400000.iloc[j],
                            rv_kms=v[j],
                            sigma_kms=err[j],
                            mean_kms=const,
                            sign=sign,
                            orbital_rv_kms=sign * shape[j],
                            fitted_rv_kms=gamma + sign * shape[j],
                        )
                    )
    return rows, pred


def sufficient(s, center):
    """Integrate in frequency by midpoint quadrature, flat linear sky priors."""
    step = (1.30 / s.span) / N_FREQ
    f = 1 / center + (np.arange(N_FREQ) + 0.5 - N_FREQ / 2) * step
    m = np.stack([s.resid(wave(s.data, 1 / fi) / s.sigma[:, None]) for fi in f])
    return 1 / f, m.transpose(0, 2, 1) @ s.z, m.transpose(0, 2, 1) @ m


def likelihood_grid(grid, points, mass, plx):
    """Draw isotropic circles with uniform companion mass and orbital phases."""
    periods, linear, gram = grid
    index = np.floor(points[:, 0] * len(periods)).astype(int)
    p = periods[index]
    m = 0.05 + (min(13.0, 0.3 * mass) - 0.05) * points[:, 1]
    size = reflex(p, m, mass, plx)
    inc = 2 * points[:, 2] - 1
    phase = 2 * np.pi * points[:, 3]
    node = 2 * np.pi * points[:, 4]
    a, b, x, y = np.cos(node), np.sin(node), np.cos(phase), np.sin(phase)
    coeff = (
        np.column_stack(
            [a * x - b * y * inc, -a * y - b * x * inc, b * x + a * y * inc, -b * y + a * x * inc]
        )
        * size[:, None]
    )
    log_weight = np.einsum("ni,ni->n", linear[index], coeff) - 0.5 * np.einsum(
        "ni,nij,nj->n", coeff, gram[index], coeff
    )
    k = size / plx * 2 * np.pi * KM_PER_AU_DAY / p * np.sqrt(1 - inc ** 2)
    return np.exp(log_weight - log_weight.max()), p, m, k, phase


def rv_evidence(rv, p, k, phase, jitter, offset):
    """Predict held-out RV contrasts. Integrate out an unconstrained zero point.

    The averaging over the two nodes also makes the test invariant to the
    convention for a positive radial velocity. The second quantity uses a
    noncentral chi-square CDF for dispersion about a free constant.
    """
    t, v, err = obs(rv, jitter, offset)
    pred = k[:, None] * np.cos(2 * np.pi * t[None, :] / p[:, None] + phase[:, None])
    _, flat = contrast(v, err)
    _, q = contrast(pred, err)
    chi = flat @ flat
    lam = np.einsum("ij,ij->i", q, q)
    dot = q @ flat
    lr = 0.5 * (np.exp(-lam * 0.5 + dot) + np.exp(-lam * 0.5 - dot))
    return lr, chndtr(chi, len(v) - 1, lam)


def integrate(rv, s, fit, mass, plx):
    """Compare the relative RV predictive density with a constant-velocity fit.

    Condition on a local circular signal, Gaia errors as specified, and either
    of two mass priors. This is not the evidence for the astrometric discovery.
    """
    grid = sufficient(s, fit["day"])
    reps = []
    for rep in range(N_REP):
        points = qmc.Sobol(d=5, scramble=True, seed=SEED + 996 + rep).random_base2(POWER)
        w, p, m, k, phi = likelihood_grid(grid, points, mass, plx)
        for jitter, offset in EXPERIMENTS:
            ratio, prob = rv_evidence(rv, p, k, phi, jitter, offset)
            for prior, weights in (("uniform", w), ("log uniform", w / m)):
                u = weights / weights.sum()
                reps.append(
                    dict(
                        prior=prior,
                        jitter_kms=jitter,
                        time_offset_d=offset,
                        ess=1 / (u @ u),
                        predictive_ratio=u @ ratio,
                        p_as_quiet=u @ prob,
                        mean_k=u @ k,
                        mean_k_with_rv=(u * ratio) @ k / (u @ ratio),
                    )
                )
    out = []
    keys = ["prior", "jitter_kms", "time_offset_d"]
    for key, subset in pd.DataFrame(reps).groupby(keys, sort=False):
        entry = dict(zip(keys, key))
        entry.update(
            day=fit["day"],
            n_freq=N_FREQ,
            n_per_rep=2 ** POWER,
            replicates=N_REP,
            min_effective_weights=subset.ess.min(),
        )
        for k in ("predictive_ratio", "p_as_quiet", "mean_k", "mean_k_with_rv"):
            entry[k] = subset[k].mean()
            entry[k + "_se"] = subset[k].std(ddof=1) / np.sqrt(N_REP)
        out.append(entry)
    return out


def check_rv(root, out, meta, samples):
    rv = table(ROOT, "nirspec")
    if not (rv.source_id == WIDE).all() or len(rv) != 3:
        raise ValueError("Check wide-component velocities")
    t = meta.loc[meta.source_id == WIDE].iloc[0]
    d = samples[WIDE][0]
    shifts = table(out, "control_shifts")
    raw = table(out, "followup_details").set_index("source_id").loc[WIDE, "day"]
    field, _ = corrected(d, shifts[shifts.source_id == WIDE])
    records, predictions, averaged = [], [], []
    for name in MODELS:
        data = field if name.startswith("field") else d
        x = design(data)
        if "instrument" in name:
            x = np.column_stack([x, calibration_terms(data, root)])
        s = Scan(data, x, build=False)
        fit = local(s, raw)
        info = dict(
            source_id=WIDE,
            name=t["name"],
            variant=name,
            dark_mj=dark_mass(fit["day"], fit["alpha_mas"], t.mass_for_sim_mj, t.parallax_mas),
        )
        rows, pred = exact(rv, fit, t.parallax_mas)
        records.extend(dict(**info, **r) for r in rows)
        predictions.extend(dict(**info, **r) for r in pred)
        checks = integrate(rv, s, fit, t.mass_for_sim_mj, t.parallax_mas)
        averaged.extend(dict(**info, **r) for r in checks)
        print("Keck", name, rows[0]["span_kms"], checks[0]["predictive_ratio"], flush=True)
    for name, rows in [
        ("rv_fixed", records),
        ("rv_predictions", predictions),
        ("rv_predictive", averaged),
    ]:
        pd.DataFrame(rows).to_csv(out / (name + ".csv"), index=False, float_format="%.10g")
