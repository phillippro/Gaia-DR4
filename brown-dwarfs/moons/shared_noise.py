"""Posterior predictive null with a shared offset within groups of visits.

This is a diagnostic of the original, unwhitened limited score. It estimates
noise from the same data that supplied the periodograms. The resulting tail
areas are posterior predictive comparisons, not frequentist false-alarm rates.
"""
import numpy as np
import pandas as pd
from scipy.special import softmax
from scipy.stats import chi2

from calibrated import corrected
from catalog import table
from correlation import GAPS, RHO, block_fit
from epochs import blocks, design
from family import MODELS, paired
from physical import benchmarks, capped_null, coefficients
from robust import calibration_terms, fit_band
from search import Scan, tail
from survey import SEED

N_POST = 19999
SPECS = [(0.0, 0.0)] + [(gap, rho) for gap in GAPS for rho in RHO]


def common(d, sid, n):
    """Keep the original timing indices when a reduction omits some visits."""
    rng = np.random.default_rng([SEED, 823, int(sid)])
    z = rng.standard_normal((len(d), n))
    u = rng.uniform(size=n)
    scale = rng.uniform(size=n)
    groups = {}
    for gap in GAPS:
        label = blocks(d.day.to_numpy(), gap)
        groups[gap] = (label, rng.standard_normal((int(label.max() + 1), n)))
    return z, u, scale, groups


def simulate(s, keep, base, period):
    z, u, scale, groups = base
    fits = []
    for gap, rho in SPECS:
        labels = groups[gap][0][keep] if gap else None
        fits.append(block_fit(s, period, gap, rho, labels))
    prior = np.r_[0.5, np.full(len(fits) - 1, 0.5 / (len(fits) - 1))]
    weights = softmax(np.array([r.log_null[1] for r in fits]) + np.log(prior))
    k = np.searchsorted(np.cumsum(weights), u)
    if k.max() >= len(fits):
        raise ArithmeticError("Invalid posterior covariance draw")
    noise = z[keep].copy()
    q = chi2.ppf(scale, s.df0)
    components = []
    for j, m in enumerate(fits):
        draw = k == j
        if m.rho:
            label, offset = groups[m.gap]
            noise[:, draw] = (
                np.sqrt(1.0 - m.rho) * noise[:, draw]
                + np.sqrt(m.rho) * offset[:, draw][label[keep]]
            )
        noise[:, draw] *= np.sqrt(m.chi / q[draw])
        components.append(
            dict(
                gap_days=m.gap,
                rho=m.rho,
                groups=m.ngroup,
                post_weight=weights[j],
                draws=int(draw.sum()),
                best_scale=m.scale,
            )
        )
    return noise, components


def check(root, out, meta, samples, n=N_POST):
    shifts = table(out, "control_shifts")
    rows, model_rows, weights = [], [], []
    sims = {name: [] for name in MODELS}
    for t in benchmarks(meta).itertuples():
        sid = t.source_id
        d = samples[sid][0]
        base = common(d, sid, n)
        for name in MODELS:
            if name.startswith("field"):
                v, keep = corrected(d, shifts[shifts.source_id == sid])
            else:
                v, keep = d, np.ones(len(d), bool)
            x = design(v)
            if "instrument" in name:
                x = np.column_stack([x, calibration_terms(v, root)])
            s = Scan(v, x)
            lim, j, val = fit_band(s, t.mass_for_sim_mj, t.parallax_mas)
            noise, components = simulate(s, keep, base, s.period[j])
            r = capped_null(s, coefficients(s), lim, noise)
            sims[name].append(r)
            item = dict(source_id=sid, name=t.name, variant=name)
            rows.append(
                dict(**item, grid_day=s.period[j], score=val, n_sim=n, individual_tail=tail(r, val))
            )
            for component in components:
                weights.append(dict(**item, **component))
        print("Correlated trials", t.name, flush=True)
    stars = pd.DataFrame(rows)
    best = stars.loc[stars.groupby("variant").score.idxmax()].set_index("variant").loc[list(MODELS)]
    maxima = np.stack([np.maximum.reduce(sims[k]) for k in MODELS])
    ps, minimum, maximum = paired(best.score.to_numpy(), maxima)
    for j, name in enumerate(MODELS):
        idx = stars.variant == name
        stars.loc[idx, "benchmark_tail"] = [tail(maxima[j], x) for x in stars.loc[idx, "score"]]
        model_rows.append(
            dict(
                variant=name,
                **best.loc[name].to_dict(),
                benchmark_tail=ps[j],
                adjusted_minp=minimum[j],
                adjusted_maxscore=maximum[j]
            )
        )
    for key, data in [
        ("predictive_noise", pd.DataFrame(weights)),
        ("predictive_search", stars),
        ("predictive_models", pd.DataFrame(model_rows)),
    ]:
        data.to_csv(out / (key + ".csv"), index=False, float_format="%.10g")
