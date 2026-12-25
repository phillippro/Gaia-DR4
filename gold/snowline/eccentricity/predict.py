"""Predictive comparison on OpenOrbit point estimates, not an orbit-posterior fit."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import betaln, digamma, expit, ndtr

SQRT2PI = np.sqrt(2*np.pi)
BETA = "beta"
MIX = "rayleigh_gaussian"


def density(e, x, params, family, gradient=False):
    """Log densities on 0 < e < 1. x is a centred log2 mass or log2 mass ratio."""
    e, x = np.broadcast_arrays(np.asarray(e, float), np.asarray(x, float))
    p = np.asarray(params)
    if family == BETA:
        a, b = 1 + np.exp(p[0] + p[2]*x), 1 + np.exp(p[1] + p[3]*x)
        loge, log1e = np.log(e), np.log1p(-e)
        logp = (a-1)*loge + (b-1)*log1e - betaln(a, b)
        if not gradient:
            return logp
        psi = digamma(a+b)
        da = (a-1) * (loge - digamma(a) + psi)
        db = (b-1) * (log1e - digamma(b) + psi)
        return logp, np.stack([da, db, da*x, db*x])
    if family != MIX:
        raise ValueError(f"Unknown density family {family}")
    r, mu, s, intercept, slope = p
    eta = intercept + slope*x
    zr = -np.expm1(-.5/r**2)
    lo, hi = -mu/s, (1-mu)/s
    zg = ndtr(hi) - ndtr(lo)
    rayleigh = np.log(e) - 2*np.log(r) - .5*(e/r)**2 - np.log(zr)
    gaussian = -.5*((e-mu)/s)**2 - np.log(s*SQRT2PI*zg)
    left = rayleigh - np.logaddexp(0, eta)
    right = gaussian - np.logaddexp(0, -eta)
    logp = np.logaddexp(left, right)
    if not gradient:
        return logp
    g = np.exp(right-logp)
    plo, phi = np.exp(-.5*np.array([lo, hi])**2)/SQRT2PI
    dr = -2/r + (e**2 + np.exp(-.5/r**2)/zr)/r**3
    dm = (e-mu)/s**2 - (plo-phi)/(s*zg)
    ds = -1/s + (e-mu)**2/s**3 - (lo*plo-hi*phi)/(s*zg)
    dw = g-expit(eta)
    return logp, np.stack([(1-g)*dr, g*dm, g*ds, dw, dw*x])


def fit(e, x, family, varying=False, width_floor=.04):
    """Maximum likelihood with bounded scales and multiple mixture initializations."""
    e, x = np.asarray(e), np.asarray(x)
    if not (np.isfinite(x).all() and ((0 < e) & (e < 1)).all() and len(e) > 5):
        raise ValueError("Need finite covariates and at least six interior eccentricities")
    if family == BETA:
        slope = (-3, 3) if varying else (0, 0)
        bounds = [(-5, 4), (-5, 4), slope, slope]
        starts = [[.5, 1., 0., 0.]]
    elif family == MIX:
        slope = (-8, 8) if varying else (0, 0)
        bounds = [(width_floor, .6), (.10, .85), (width_floor, .4), (-6, 6), slope]
        starts = [[.2, .53, .12, 0., 0.], [.3, .33, .10, 0., 0.],
                  [.24, .66, .09, -1., 0.], [.15, .45, .2, 1., 0.]]
    else:
        raise ValueError(f"Unknown family {family}")

    def nll(p):
        logp, jac = density(e, x, p, family, gradient=True)
        return -logp.mean(), -jac.mean(axis=1)

    fits = [minimize(nll, p, method="L-BFGS-B", jac=True, bounds=bounds,
                     options={"ftol": 1e-12, "gtol": 1e-7, "maxiter": 400}) for p in starts]
    good = [f for f in fits if f.success and np.isfinite(f.fun)]
    if not good:
        raise RuntimeError("No optimizer convergence for " + family)
    return min(good, key=lambda f: f.fun).x


def evaluate(train, test, varying=False, floor=.04, covariate="mass"):
    if covariate not in ("q", "mass"):
        raise ValueError("Expected q or mass")
    if len(set(train.source_id) & set(test.source_id)):
        raise ValueError("Training and test hosts overlap")

    def xy(data):
        m = data.mass_mj/6. if covariate == "mass" else data.q/.007
        return data.e.to_numpy(), np.log2(m.to_numpy())

    e, x = xy(train)
    te, tx = xy(test)
    params, scores, insample = {}, {}, {}
    for family in (BETA, MIX):
        p = fit(e, x, family, varying, floor)
        params[family] = p
        insample[family] = density(e, x, p, family).sum()
        scores[family] = density(te, tx, p, family)
    return params, scores, insample[MIX] - insample[BETA]


def scores_table(hosts):
    """GOLD membership splits hosts. A second check holds out sky pixels outside GOLD."""
    summary, fits, individual = [], [], []
    mid = hosts[(hosts.mass_mj >= 4) & (hosts.mass_mj < 10)]
    for name, data, varying, floor, cov in [
        ("4-10", mid, False, .04, "mass"),
        ("4-10_wider_floor", mid, False, .08, "mass"),
        ("4-10_narrow_floor", mid, False, .02, "mass"),
        ("4-10_mass", mid, True, .04, "mass"),
        ("4-10_q", mid, True, .04, "q"),
        ("0.8-23_mass", hosts, True, .04, "mass"),
        ("0.8-23_q", hosts, True, .04, "q"),
        ("4-10_near", mid[(mid.distance_pc <= 200) & mid.days.between(300, 3000)], False, .04, "mass"),
        ("4-10_common", mid[mid.common_domain], False, .04, "mass"),
    ]:
        train, test = data[data.in_gold], data[~data.in_gold]
        params, scores, train_diff = evaluate(train, test, varying, floor, cov)
        delta = scores[MIX] - scores[BETA]
        # Refit the training sample and rescore held-out hosts after omitting the same sky pixel.
        leave = []
        for region in sorted(data.sky.unique()):
            a, b = train[train.sky != region], test[test.sky != region]
            _, v, _ = evaluate(a, b, varying, floor, cov)
            leave.append((v[MIX]-v[BETA]).mean())
        summary.append(dict(comparison=name, training=len(train), test=len(test),
                            train_mix_minus_beta=train_diff, beta=scores[BETA].sum(),
                            mixture=scores[MIX].sum(), mix_minus_beta=delta.sum(),
                            fixed_fit_se=delta.std(ddof=1)*np.sqrt(len(test)),
                            mean_delta=delta.mean(), omit_min_mean=min(leave), omit_max_mean=max(leave)))
        for family, p in params.items():
            fits.append(dict(comparison=name, model=family, covariate=cov, varying=varying,
                             width_floor=floor, **{f"p{i}": v for i, v in enumerate(p)}))
        individual.append(pd.DataFrame(dict(comparison=name, source_id=test.source_id.to_numpy(),
                                            sky=test.sky.to_numpy(), log_beta=scores[BETA],
                                            log_mixture=scores[MIX], delta=delta)))
    outside = mid[~mid.in_gold]
    folds = []
    for sky in sorted(outside.sky.unique()):
        train, test = outside[outside.sky != sky], outside[outside.sky == sky]
        _, v, _ = evaluate(train, test)
        folds.append(pd.DataFrame(dict(comparison="4-10_outside_sky", source_id=test.source_id.to_numpy(),
                                       sky=sky, log_beta=v[BETA], log_mixture=v[MIX], delta=v[MIX]-v[BETA])))
    individual.extend(folds)
    return {"predictive_scores": pd.DataFrame(summary), "density_parameters": pd.DataFrame(fits),
            "held_out": pd.concat(individual, ignore_index=True)}


def bootstrap_scores(hosts, n, seed=37650):
    """Resample both disjoint host sets separately, refit, then re-evaluate on test draws."""
    mid = hosts[(hosts.mass_mj >= 4) & (hosts.mass_mj < 10)]
    train, test = mid[mid.in_gold], mid[~mid.in_gold]
    rng = np.random.default_rng(seed)
    draws = []
    for rep in range(n):
        a = train.iloc[rng.integers(len(train), size=len(train))]
        b = test.iloc[rng.integers(len(test), size=len(test))]
        p, scores, _ = evaluate(a, b)
        delta = scores[MIX] - scores[BETA]
        draws.append((rep, delta.sum(), *p[MIX][:4]))
    return pd.DataFrame(draws, columns=["draw", "mix_minus_beta", "rayleigh_scale", "gaussian_location",
                                        "gaussian_scale", "gaussian_logit"])

def shapes(tables, hosts):
    """Densities used in the primary comparison and the observed held-out histogram."""
    f = tables["density_parameters"]
    params = f.loc[f.comparison.eq("4-10")].set_index("model")
    grid = (np.arange(10000) + .5) / 10000
    curves = {"e": grid}
    modes = []
    for family, k in [(BETA, 4), (MIX, 5)]:
        p = params.loc[family, [f"p{i}" for i in range(k)]].to_numpy(dtype=float)
        v = np.exp(density(grid, 0, p, family))
        curves[family] = v
        peaks = np.flatnonzero((v[1:-1] > v[:-2]) & (v[1:-1] > v[2:])) + 1
        for i in peaks:
            modes.append((family, grid[i], v[i], v.mean()))
    y = hosts.loc[~hosts.in_gold & hosts.mass_mj.ge(4) & hosts.mass_mj.lt(10), "e"]
    counts, edges = np.histogram(y, bins=20, range=(0., 1.))
    hist = pd.DataFrame(dict(lower=edges[:-1], upper=edges[1:], n=counts,
                             density=counts/np.diff(edges)/len(y)))
    return {"curves": pd.DataFrame(curves).iloc[::20].reset_index(drop=True),
            "modes": pd.DataFrame(modes, columns=["model", "mode", "density", "integral"]),
            "test_histogram": hist}
