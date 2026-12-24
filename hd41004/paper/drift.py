"""Marginalize the RV drift using priors in physical units, in m/s/year.

For speed, reuse the sine/cosine design at each Sobol point for the full
sensitivity grid. The internal proposal is a Gaussian prior on the drift
scaled by the unknown noise. Integrating the density ratio over its exact
conditional Gaussian distribution gives the desired fixed-width prior.
"""
import numpy as np
from scipy.special import logsumexp, ndtri, gammaincinv
from scipy.stats import qmc
from scipy.optimize import least_squares
from observations import OUT, b, velocities, pairs
from doppler import dataset, basis, SEEDS, PERIODS

WIDTHS = (
    0.0,
    0.5,
    1.0,
    1.5,
    2.0,
    2.5,
    3.0,
    4.0,
    5.0,
    7.5,
    10.0,
    15.0,
    20.0,
    30.0,
    50.0,
    100.0,
    np.inf,
)


def slope_update(width, r, mean, scale):
    """Prior SD is width, independent of the RV scale.

    The proposal SD is scale * width / 10.  Return the log normalization
    correction and the target conditional mean and variance of the drift.
    """
    if width == 0 or np.isinf(width):
        return np.zeros_like(scale), mean, r * scale ** 2
    v = r * scale ** 2
    delta = (1 - (10 / scale) ** 2) / width ** 2
    den = 1 + delta * v
    if np.min(den) <= 0:
        raise ValueError("invalid Gaussian correction")
    return np.log(scale / 10) - 0.5 * (np.log(den) + mean ** 2 * delta / den), mean / den, v / den


def integrate_widths(period, seed, power=16, widths=WIDTHS):
    t, y, X, _ = dataset("trend")
    x = X[:, 1] - X[:, 1].mean()
    xx = x @ x
    xy = x @ y
    yy = y @ y
    result = [[] for _ in widths]
    pts = qmc.Sobol(6, seed=seed, scramble=True).random_base2(power)
    for pt in np.array_split(pts, max(1, len(pts) // 1024)):
        a = basis(t, np.full(len(pt), period), 0.95 * pt[:, 1], pt[:, 2] - 0.5)
        a -= a.mean(axis=1, keepdims=True)
        at = a.transpose(0, 2, 1)
        h = at @ a
        z = at @ y
        u = at @ x
        g = u[:, :, None] * u[:, None, :]
        normal = ndtri(pt[:, 3:5])
        ch = {n: 2 * gammaincinv(n / 2, pt[:, 5]) for n in (len(t) - 3, len(t) - 4)}
        for k, width in enumerate(widths):
            # Flat drift loses a degree of freedom. With a proper proposal the
            # normal prior has the same normalization as one extra observation.
            nu = len(t) - 3 - int(np.isinf(width))
            r = 1 / (xx + (10 / width) ** 2) if width else 0.0
            gram = h - r * g
            rhs = z - r * xy * u
            cov = np.linalg.inv(gram)
            mu = (cov @ rhs[:, :, None])[:, :, 0]
            rss = yy - r * xy ** 2 - (rhs * mu).sum(axis=1)
            scale = np.sqrt(rss / ch[nu])
            ab = mu + (np.linalg.cholesky(cov) @ normal[:, :, None])[:, :, 0] * scale[:, None]
            K2 = (ab * ab).sum(axis=1)
            slope = r * (xy - (u * ab).sum(axis=1))
            update, mu_s, var_s = slope_update(width, r, slope, scale)
            lw = -nu / 2 * np.log(rss) - 0.5 * np.log(np.linalg.det(gram)) - np.log(K2) + update
            lw[(K2 < 25) | (K2 > 250000)] = -np.inf
            result[k].append(np.c_[lw, mu_s, var_s])
    out = []
    for width, tables in zip(widths, result):
        lw, mu, var = np.vstack(tables).T
        logz = logsumexp(lw) - np.log(len(pts))
        weight = np.exp(lw - logsumexp(lw))
        ave = weight @ mu
        out.append(
            dict(
                sd_mpsyr=width,
                period=period,
                seed=seed,
                proposed=len(pts),
                mean_slope=ave,
                sd_slope=np.sqrt(weight @ ((mu - ave) ** 2 + var)),
                ess=1 / (weight @ weight),
                max_fraction=max(weight),
                relative_normalizer=logz,
            )
        )
    return out


def secondary_slope():
    """A separate local diagnostic. Errors use the fitted white scatter."""
    t, y, v, _, _ = velocities()
    dt = (t - b.REF_B) / b.YEAR
    dt -= dt.mean()

    def residual(x):
        r = v - b.inner(t, x, b.REF_B)[2] - x[-1] * dt
        return r - r.mean()

    fit = least_squares(
        residual, np.r_[pairs.secondary(t, v), 0.0], x_scale="jac", ftol=1e-12, xtol=1e-12
    )
    if not fit.success:
        raise ValueError("secondary fit failed")
    n = len(t) - len(fit.x) - 1
    sig = np.sqrt(2 * fit.cost / n)
    se = sig * np.sqrt(np.linalg.inv(fit.jac.T @ fit.jac)[-1, -1])
    r = -0.4 / 0.7
    return dict(
        B_drift_mps_yr=fit.x[-1],
        local_se=se,
        residual_scatter=sig,
        A_implied_mps_yr=fit.x[-1] * r,
        A_local_se=abs(r) * se,
        assumed_mass_ratio=-r,
        B_period_d=fit.x[0],
        B_e=fit.x[1],
        B_K=fit.x[4],
    )


def run():
    result = []
    sec = secondary_slope()
    print(sec, flush=True)
    b.save_json(OUT / "secondary_drift.json", sec)
    for seed in SEEDS:
        tables = [integrate_widths(period, seed) for period in PERIODS]
        for left, right in zip(*tables):
            assert left["sd_mpsyr"] == right["sd_mpsyr"]
            delta = right.pop("relative_normalizer") - left.pop("relative_normalizer")
            result.extend([dict(**r, lnZ_963_minus_821=delta) for r in (left, right)])
        print(
            seed,
            [
                (r["sd_mpsyr"], round(r["lnZ_963_minus_821"], 4))
                for r in result
                if r["seed"] == seed and r["period"] == 821
            ],
            flush=True,
        )
        b.write_table(OUT / "drift_prior.tsv", result)


if __name__ == "__main__":
    run()
