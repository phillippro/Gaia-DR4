"""Uncertainty and controls for fitted eccentricities in the selected catalogue."""
import numpy as np
import pandas as pd

from catalogue import BINS, PRIMARY, samples

BANDS = ("inner", "centre", "outer")
SEED = 30798
N_BOOT = 10000


def bootstrap_means(values, rng, reps=N_BOOT):
    values = np.asarray(values, float)
    # Sample rows in chunks to bound peak memory for the full screened selection.
    result = np.empty(reps)
    for start in range(0, reps, 512):
        stop = min(reps, start + 512)
        result[start:stop] = values[rng.integers(len(values), size=(stop-start, len(values)))].mean(1)
    return result


def interval(v):
    return np.quantile(v, [.025, .975])


def summarize(s):
    rng = np.random.default_rng(SEED)
    rows, differences, profiles, windows = [], [], [], []
    cuts = [*samples(s), ("screened", s), ("warned", s[s.flag_bits.ne(0)]),
            ("bit4", s[s.bit4]), ("no_bit4", s[~s.bit4])]
    for sample, data in cuts:
        draws, means = {}, {}
        for label, a, b in BINS:
            x = data[(data.mass_mj >= a) & (data.mass_mj < b)]
            if x.empty:
                continue
            means[label] = x.e.mean()
            draws[label] = bootstrap_means(x.e, rng)
            lo, hi = interval(draws[label])
            rows.append(dict(sample=sample, mass=label, n=len(x), mean_e=x.e.mean(),
                             lo=lo, hi=hi, median_e=x.e.median(), median_mj=x.mass_mj.median(),
                             median_pc=x.distance_pc.median(), median_host=x.host_msun.median(),
                             median_days=x.days.median(), flagged=x.flag_bits.ne(0).sum(),
                             long_warning=x.bit4.sum(), gold=x.in_gold.sum(),
                             both=x.membership.eq("both").sum(), linear_only=x.membership.eq("linear_only").sum(),
                             period_only=x.membership.eq("period_only").sum(), neither=x.membership.eq("neither").sum()))
            for scale in ("linear", "period", "radius"):
                groups = [x.loc[x[scale] == k, "e"].values for k in BANDS]
                n = [len(y) for y in groups]
                centres = [y.mean() if len(y) else np.nan for y in groups]
                contrast = centres[1] - .5*(centres[0]+centres[2])
                lo, hi = np.nan, np.nan
                if min(n) >= 5:
                    lo, hi = interval(sum(w*bootstrap_means(v, rng)
                                          for v, w in zip(groups, [-.5, 1., -.5])))
                profiles.append([sample, label, scale, len(x), *n, len(x)-sum(n),
                                 *centres, contrast, lo, hi])
            if label in ("2-8", "4-10"):
                for k in ("all", *BANDS):
                    part = x if k == "all" else x[x.linear == k]
                    l, h, other = [part.window.eq(m).sum() for m in ("low", "high", "other")]
                    windows.append([sample, label, k, len(part), l, h, other, h/(h+l) if h+l else np.nan])
        for a, b in [("10-23", "0.8-4"), ("10-13", "0.8-4"), ("4-10", "0.8-4"), ("10-23", "4-10")]:
            if a in draws and b in draws:
                differences.append([sample, a, b, means[a]-means[b], *interval(draws[a]-draws[b])])
    return {
        "means": pd.DataFrame(rows),
        "mass_differences": pd.DataFrame(differences, columns="sample a b delta lo hi".split()),
        "profiles": pd.DataFrame(profiles, columns=(
            "sample mass scale n inner centre outer outside e_inner e_centre e_outer contrast lo hi").split()),
        "windows": pd.DataFrame(windows, columns="sample mass band n low high other high_among_windows".split())
    }


def hc3(X, y):
    """OLS and leverage-corrected sandwich covariance. Each row is one host."""
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError("Rank-deficient control matrix")
    u = np.linalg.pinv(X)
    b = u @ y
    h = (u.T * X).sum(1)
    if np.max(h) >= 1-1e-9:
        raise ValueError("A single host determines a coefficient")
    v = u * ((y-X@b)/(1-h))
    return b, v@v.T


def covariates(x):
    return np.column_stack([np.log2(x.mass_mj/6), np.log(x.distance_pc/100),
                            np.log(x.host_msun/.8), np.log(x.days/1000)])


def slope_tables(s):
    """Mass association and the extra linear-centre term given a fixed-period centre."""
    slopes, extra = [], []
    for sample, data in samples(s):
        for label, a, b in [*PRIMARY, ("0.8-13", .8, 13), ("0.8-23", .8, 23)]:
            x = data[(data.mass_mj >= a) & (data.mass_mj < b)]
            if len(x) < 20:
                continue
            y = x.e.values
            C = covariates(x)
            for mode, cov in [("mass_only", C[:, :1]), ("adjusted", C)]:
                X = np.column_stack([np.ones(len(x)), cov])
                beta, V = hc3(X, y)
                slopes.append([sample, label, mode, len(x), beta[1], np.sqrt(V[1, 1])])
            if label != "4-10":
                continue
            for degree in (1, 2):
                Z = C if degree == 1 else np.column_stack([C, C*C])
                X = np.column_stack([np.ones(len(x)), Z, x.linear.eq("centre"), x.period.eq("centre")])
                beta, V = hc3(X, y)
                L, P = np.eye(len(beta))[-2:]
                for name, w in [("linear", L), ("period", P), ("linear_minus_period", L-P)]:
                    est, se = w@beta, np.sqrt(w@V@w)
                    extra.append([sample, label, degree, name, len(x), est, se, est-1.96*se, est+1.96*se])
    return {"slopes": pd.DataFrame(slopes, columns="sample mass mode n per_doubling hc3_se".split()),
            "joint_centres": pd.DataFrame(extra, columns="sample mass degree term n estimate hc3_se lo hi".split())}
