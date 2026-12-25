"""Sensitivity to groups of Gaia transits with positively correlated errors.

Test two selected sources. The same physical orbit priors and data enter all
covariances. Compute the normalising determinant for each baseline fit before
averaging over covariance alternatives. No survey-level odds are implied.
"""
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.special import softmax
from scipy.stats import qmc

from calibrated import corrected
from catalog import table
from download import ROOT
from epochs import EPOCH, blocks, design
from followup import B16, WIDE
from integrated import POWER as WIDE_POWER
from integrated import orbit_blocks
from robust import calibration_terms
from search import MAX_DAY, MIN_DAY, Scan, angular, reflex, score, wave
from survey import SEED

GAPS = (0.25, 7.0)
RHO = (0.20, 0.40, 0.60, 0.80)
POWER = 18
REPS = 8
SCALES = ("fixed", "integrated")


def block_fit(s, period, gap, rho, labels=None):
    """Work in units of the supplied single-transit errors.

    P=(I-Z diag(c) Z')/(1-rho) for block membership Z, with one c per
    group. The matrix H satisfies P-PX(X'PX)^-1 X'P = P-HH'.
    """
    if labels is None:
        group = blocks(s.t, gap if gap else 0.0)
    else:
        if len(labels) != len(s.t) or np.any(np.diff(labels) < 0):
            raise ValueError("Invalid correlation groups")
        group = np.unique(labels, return_inverse=True)[1]
    index = np.flatnonzero(np.r_[True, np.diff(group) != 0])
    size = np.bincount(group)
    c = rho / (1.0 - rho + size * rho)
    p = (np.eye(len(group)) - (group[:, None] == group[None, :]) * c[group]) / (1.0 - rho)
    logdet = (len(group) - len(size)) * np.log1p(-rho) + np.log(1.0 - rho + size * rho).sum()
    x = s.w
    y = s.data.y.to_numpy() / s.sigma
    px = p @ x
    l = np.linalg.cholesky(x.T @ px)
    h = np.linalg.solve(l, px.T).T
    a = p - h @ h.T
    # Subtract the least-squares fit before applying the projection matrix.
    # Otherwise tiny cancellation errors in H can couple to large motions.
    b = np.linalg.solve(x.T @ px, px.T @ y)
    z = p @ (y - x @ b)
    chi = (y - x @ b) @ z
    w = wave(s.data, period) / s.sigma[:, None]
    coeff = np.linalg.solve(w.T @ a @ w, w.T @ z)
    gain = coeff @ w.T @ z
    log_base = -0.5 * logdet - np.log(np.diag(l)).sum()
    log_null = np.array([log_base - 0.5 * chi, log_base - 0.5 * s.df0 * np.log(chi)])
    return SimpleNamespace(
        gap=gap,
        rho=rho,
        ngroup=len(size),
        index=index,
        c=c,
        h=h,
        z=z,
        chi=chi,
        df=s.df0,
        log_null=log_null,
        gain=gain,
        alpha=angular(coeff)[0],
        fixed_score=score(gain / chi, s.df0),
        scale=np.sqrt(chi / s.df0),
    )


def gains(g, models):
    """Compute all GLS reductions in chi-squared from each fixed sky path."""
    total = np.einsum("ij,ij->i", g, g)
    grouped = {}
    for m in models:
        if m.gap not in grouped and m.rho:
            grouped[m.gap] = np.add.reduceat(g, m.index, axis=1) ** 2
    out = []
    for m in models:
        norm = (total - grouped[m.gap] @ m.c) / (1.0 - m.rho) if m.rho else total
        out.append(2 * g @ m.z - norm + np.sum((g @ m.h) ** 2, axis=1))
    return np.array(out)


def sampler(knots, weights):
    """Invert a continuous proposal and return its exact log-period prior ratio."""
    q = weights / np.sum(weights)
    cdf = np.r_[0.0, np.cumsum(q)]
    cdf[-1] = 1.0
    step = np.diff(knots)
    ratio = step / (knots[-1] - knots[0]) / q

    def sample(u):
        k = np.searchsorted(cdf, u, side="right") - 1
        return knots[k] + step[k] * (u - cdf[k]) / q[k], ratio[k]

    return sample


def proposal(s, models, t):
    """Stratify samples towards aliases under several noise models.

    A crude Gaussian coefficient integral estimates which frequency bins
    need more samples. It affects only the proposal. Use the original
    physical mass and orientation priors in the actual integration.
    """
    n = int(np.ceil(16 * s.span * (1 / MIN_DAY - 1 / MAX_DAY)))
    edge = -np.log(np.linspace(1 / MAX_DAY, 1 / MIN_DAY, n + 1)[::-1])
    f = np.exp(-0.5 * (edge[:-1] + edge[1:]))
    unif = np.diff(edge) / (edge[-1] - edge[0])
    u = s.data.u.to_numpy() / s.sigma
    v = s.data.v.to_numpy() / s.sigma
    # White plus intermediate correlations at each gap.
    selected = [m for m in models if m.rho <= 0.4]
    values = [[] for _ in selected]
    for lo in range(0, n, 256):
        freq = f[lo : lo + 256]
        theta = (2 * np.pi * freq[:, None]) * s.t
        co, si = np.cos(theta), np.sin(theta)
        mat = np.stack([co * u, si * u, co * v, si * v], axis=1)
        scale = reflex(1 / freq, 5.0, t.mass_for_sim_mj, t.parallax_mas) / 2
        mat *= scale[:, None, None]
        for j, m in enumerate(selected):
            # Wave' (P - HH') Wave and Wave' P r
            a = mat @ mat.transpose(0, 2, 1)
            if m.rho:
                sums = np.add.reduceat(mat, m.index, axis=2)
                a = (a - (sums * m.c) @ sums.transpose(0, 2, 1)) / (1 - m.rho)
            h = mat @ m.h
            a -= h @ h.transpose(0, 2, 1)
            b = mat @ m.z
            a += np.eye(4)
            power = np.sum(b * np.linalg.solve(a, b[:, :, None])[:, :, 0], axis=1)
            values[j].append(0.5 * (power - np.linalg.slogdet(a)[1]))
    q = 0.35 * unif
    for v in values:
        q += 0.65 / len(selected) * softmax(0.9 * np.concatenate(v) + np.log(unif))
    return sampler(edge, q)


def trials(z, t, s, models, rv, period, propose=None):
    # Accumulate normalised evidence and effective weight by batch.
    # Last dimensions are noise scale, mass prior and correlation family.
    chi = np.array([m.chi for m in models])[:, None]
    norm = np.zeros(2)
    weight = np.zeros((2, 2, len(models)))
    local_weight = np.zeros_like(weight)
    by_square = np.zeros_like(weight)
    for _, mass, local, wt, lr, sky, _, _ in orbit_blocks(z, s, t, rv, period, proposal=propose):
        d = gains(sky / s.sigma[None, :], models)
        x = np.array([np.exp(d / 2), np.exp(-s.df0 / 2 * np.log1p(-d / chi))])
        prior = np.array([wt, wt / mass])
        norm += prior.sum(axis=1)
        for j, row in enumerate(prior):
            joint = x * (lr * row)
            weight[:, j] += joint.sum(axis=2)
            local_weight[:, j] += joint[:, :, local].sum(axis=2)
            by_square[:, j] += np.sum(joint ** 2, axis=2)
    return weight / norm[None, :, None], local_weight / norm[None, :, None], weight ** 2 / by_square


def summarize(t, s, mode, rv, period, power, reps):
    specs = [(0.0, 0.0)] + [(gap, rho) for gap in GAPS for rho in RHO]
    models = [block_fit(s, period, *q) for q in specs]
    propose = None if rv is not None else proposal(s, models, t)
    a = []
    for j in range(reps):
        z = qmc.Sobol(5, scramble=True, seed=SEED + 9000 + j).random_base2(power)
        a.append(trials(z, t, s, models, rv, period, propose))
        print("Correlations", t["name"], mode, j + 1, "of", reps, flush=True)
    ratios, near, ess = (np.stack(x) for x in zip(*a))
    log_null = np.stack([m.log_null for m in models])
    prior = np.r_[0.5, np.full(len(models) - 1, 0.5 / (len(models) - 1))]
    rows = []
    for i, scale in enumerate(SCALES):
        null = softmax(log_null[:, i] + np.log(prior))
        for j, mass in enumerate(("uniform", "log uniform")):
            b = ratios[:, i, j, :]
            c = near[:, i, j, :]
            for k in range(len(models) + 1):
                summary = k == len(models)
                pieces = null if summary else np.eye(len(models))[k]
                evidence = b @ pieces
                part = (c @ pieces) / evidence
                row = dict(
                    source_id=t.source_id,
                    name=t["name"],
                    variant=mode,
                    velocities=rv is not None,
                    n=len(s.t),
                    reference_day=period,
                    noise_scale=scale,
                    mass_prior=mass,
                    average=summary,
                    n_rep=reps,
                    n_per_rep=2 ** power,
                    ratio=evidence.mean(),
                    ratio_se=evidence.std(ddof=1) / np.sqrt(reps),
                    local_fraction=part.mean(),
                    local_fraction_se=part.std(ddof=1) / np.sqrt(reps),
                )
                if not summary:
                    m = models[k]
                    row.update(
                        gap_days=m.gap,
                        rho=m.rho,
                        groups=m.ngroup,
                        log_null_relative=log_null[k, i] - log_null[0, i],
                        prior_weight=prior[k],
                        null_weight=null[k],
                        alternative_weight=null[k] * b[:, k].mean() / (b @ null).mean(),
                        min_effective_weight=ess[:, i, j, k].min(),
                        residual_scale=m.scale,
                        gain_at_period=m.gain,
                        score_at_period=m.fixed_score,
                        alpha_at_period=m.alpha,
                    )
                rows.append(row)
    return rows


def series(t, s, mode, period):
    d = s.data
    w = wave(d, period)
    y = d.y.to_numpy()
    p = np.column_stack([s.x, w])
    coef = np.linalg.lstsq(p / s.sigma[:, None], y / s.sigma, rcond=None)[0]
    residual = y - p @ coef
    signal = w @ coef[-4:]
    baseline = s.z * s.sigma
    projected = s.resid(signal / s.sigma) * s.sigma
    np.testing.assert_allclose(residual, baseline - projected, atol=1.0e-7)
    return pd.DataFrame(
        dict(
            source_id=t.source_id,
            name=t["name"],
            variant=mode,
            period_d=period,
            transit_id=d.transit_id.to_numpy(),
            group7=blocks(s.t) + 1,
            tcb_days_j2010=s.t + EPOCH,
            phase=np.mod(s.t / period, 1.0),
            scan_e=d.u.to_numpy(),
            scan_n=d.v.to_numpy(),
            n_ccd=d.n.to_numpy(),
            sigma_mas=s.sigma,
            null_residual_mas=baseline,
            orbital_al_mas=signal,
            projected_orbit_mas=projected,
            residual_mas=residual,
            gain=(baseline ** 2 - residual ** 2) / s.sigma ** 2,
        )
    )


def compare(root, out, meta, samples, power=None, reps=REPS):
    shifts = table(out, "control_shifts")
    details = table(out, "followup_details").set_index("source_id")
    rows, visits = [], []
    for sid in (WIDE, B16):
        t = meta[meta.source_id == sid].iloc[0]
        period = details.loc[sid, "day"]
        rv = table(ROOT, "nirspec") if sid == WIDE else None
        d = samples[sid][0]
        field, _ = corrected(d, shifts[shifts.source_id == sid])
        for mode, v in [("nominal", d), ("field+instrument", field)]:
            x = design(v)
            if mode != "nominal":
                x = np.column_stack([x, calibration_terms(v, root)])
            s = Scan(v, x, build=False)
            visits.append(series(t, s, mode, period))
            exponent = power or (WIDE_POWER if sid == WIDE else POWER)
            rows.extend(summarize(t, s, mode, rv, period, exponent, reps))
    pd.concat(visits).to_csv(out / "fitted_visits.csv", index=False, float_format="%.12g")
    pd.DataFrame(rows).to_csv(out / "correlation.csv", index=False, float_format="%.10g")
