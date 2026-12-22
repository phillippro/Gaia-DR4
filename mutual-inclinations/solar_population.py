"""Compare three population families on overlapping published summaries.
Smooth approximations to individual likelihoods, not orbit posterior chains.
"""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import erf, logsumexp

RAD = np.pi / 180
CUT = 1.25


def cdf(kind, t, s):
    if kind == "Fisher":
        k = (RAD * s) ** -2
        return np.expm1(-2 * k * np.sin(t * RAD / 2) ** 2) / np.expm1(-2 * k)
    if kind == "Gaussian":
        return erf(t / (np.sqrt(2) * s)) / erf(180 / (np.sqrt(2) * s))
    if kind == "Rayleigh":
        return np.expm1(-0.5 * (t / s) ** 2) / np.expm1(-0.5 * (180 / s) ** 2)
    raise ValueError(kind)


def published():
    def models(t):
        return [
            0.71 * cdf("Rayleigh", t, 1.7) + 0.29 * cdf("Rayleigh", t, 20.3),
            cdf("Gaussian", t, 15.0),
            cdf("Fisher", t, 9.6),
            cdf("Rayleigh", t, 8.1),
            cdf("Gaussian", t, 15.2),
            cdf("Rayleigh", t, 10.0),
        ]

    return pd.DataFrame(
        [[t] + models(t) for t in [CUT, 3, 5, 10, 15, 20]],
        columns=[
            "degrees",
            "H",
            "L",
            "K",
            "H_single",
            "K_Gaussian",
            "L_Rayleigh_approx",
        ],
    )


def normal_grid(n=140):
    # Piecewise angle grid and log width grid
    borders = np.unique(
        np.r_[
            np.linspace(0, 3, 601), np.linspace(3, 20, 851), np.linspace(20, 180, 1601)
        ]
    )
    x = 0.5 * (borders[1:] + borders[:-1])
    edges = np.geomspace(0.1, 60, n + 1)
    s = np.sqrt(edges[:-1] * edges[1:])
    return x, borders, s, np.diff(edges)


def reconstruct(row, x, b, tail="normal"):
    # Fit a smooth, finite likelihood *times* each published interim prior
    # to the 16%, 50%, 84% quantiles. Limits remain finite at both poles.
    q = np.array([row.median - row.minus, row.median, row.median + row.plus])
    w = np.diff(b)
    if row.interim == "isotropic":
        w = w * np.sin(x * RAD)

    def shape(z):
        peak, l, r = z
        u = (x - peak) / np.where(x < peak, np.exp(l), np.exp(r))
        y = -u * u / 2 if tail == "normal" else -2.5 * np.log1p(u * u / 4)
        return np.exp(y - y.max())

    def fun(z):
        post = np.cumsum(shape(z) * w)
        return np.interp(q, b, np.r_[0, post / post[-1]]) - [0.16, 0.50, 0.84]

    tries = []
    for start in [q[1], q[0], 0.0]:
        est = least_squares(
            fun,
            [start, np.log(row.minus), np.log(row.plus)],
            bounds=([-180, -4, -4], [360, 7, 7]),
            max_nfev=95,
        )
        tries.append(est)
        if np.max(abs(est.fun)) < 0.0001:
            break
    best = min(tries, key=lambda a: a.cost)
    return shape(best.x), max(abs(best.fun))


def sample():
    d = pd.read_csv("giant_pairs.csv")
    # One primary pair per host. L gives one summary per host and does
    # not always specify planet labels in Fig. 4. Match at host level.
    d = d[(d.host != "GJ876") | d.pair.isin(["b-c", "host"])].copy()
    assert not d.duplicated(["host", "study"]).any()
    d = d.reset_index(drop=True)
    return d


def weights(samples, logwt):
    ix = np.argsort(samples)
    w = np.exp(logwt[ix] - logsumexp(logwt))
    return np.interp([0.025, 0.5, 0.975], w.cumsum() - 0.5 * w, samples[ix])


def mixture_grid(s, m):
    # Product quadrature. Symmetric iid prior for both widths, then sort.
    i, j = np.triu_indices(len(s))
    nodes, w = np.polynomial.legendre.leggauss(m)
    f = (1 + nodes[:, None]) / 2
    u = cdf("Rayleigh", CUT, s)
    ratio = f * u[i] + (1 - f) * u[j]
    return i, j, f, w[:, None] / 2, ratio, np.argsort(ratio.ravel())


def infer(F, s, ds, grid, prior="flat"):
    # F is a dict of per-host likelihoods marginalized over the latent angle.
    sw = ds / ds.sum() if prior == "flat" else np.ones(len(s)) / len(s)
    out = {}
    for kind in ["Fisher", "Gaussian", "Rayleigh"]:
        lp = np.log(sw) + np.log(F[kind]).sum(axis=0)
        p = cdf(kind, CUT, s)
        out[kind] = [*weights(p, lp), logsumexp(lp), weights(s, lp)[1]]
    i, j, f, w, y, ix = grid
    lp = np.log(w * sw[i] * sw[j] * np.where(i == j, 1, 2))
    for z in F["Rayleigh"]:
        lp += np.log(f * z[i] + (1 - f) * z[j])
    lz = logsumexp(lp)
    wt = np.exp(lp.ravel()[ix] - lz)
    out["Mixture"] = [
        *np.interp([0.025, 0.5, 0.975], wt.cumsum() - wt * 0.5, y.ravel()[ix]),
        lz,
        np.nan,
    ]
    return out


def run(n=140):
    d = sample()
    overlap = pd.crosstab(d.host, d.study)
    overlap.to_csv("overlap.csv")
    common = overlap.index[overlap.sum(axis=1) == 3]
    x, b, s, ds = normal_grid(n)
    grid = mixture_grid(s, 26)
    families = ["Fisher", "Gaussian", "Rayleigh"]
    W = {k: np.diff(cdf(k, b[None, :], s[:, None]), axis=1) for k in families}
    tab = []
    audit = []
    for tail in ["normal", "t4"]:
        ll = []
        for row in d.itertuples():
            u, error = reconstruct(row, x, b, tail)
            ll.append(u)
            audit.append([row.study, row.host, tail, error])
        ll = np.array(ll)
        basis = {kind: np.maximum(ll @ w.T, 1e-280) for kind, w in W.items()}

        def evaluate(key, idx, prior="flat"):
            ids = np.array(idx, dtype=int)
            assert not d.loc[ids].host.duplicated().any()
            out = infer({k: v[ids] for k, v in basis.items()}, s, ds, grid, prior)
            for kind, (lo, med, hi, z, scale) in out.items():
                tab.append(
                    dict(
                        sample=key,
                        tail=tail,
                        prior=prior,
                        n=len(idx),
                        model=kind,
                        F025=lo,
                        F50=med,
                        F975=hi,
                        dlnZ=z - out["Fisher"][3],
                        width50=scale,
                    )
                )

        for a in "HLK":
            u = d[d.study == a]
            evaluate(a, u.index)
            evaluate(a + "_common", u[u.host.isin(common)].index)
        for order in ["KHL", "HLK", "LKH"]:
            u = (
                d.assign(r=d.study.map(order.index))
                .sort_values("r")
                .drop_duplicates("host")
                .sort_values("host")
            )
            evaluate(order, u.index)
            if order != "KHL":
                continue
            evaluate("KHL", u.index, "log")
            ok = np.array([e[3] <= 0.03 for e in audit[-len(d) :]])
            evaluate("KHL_audit", u.index[ok[u.index]])
            evaluate("KHL_no876", u[u.host != "GJ876"].index)
            evaluate(
                "KHL_nores",
                u[~u.host.isin(["GJ876", "HD82943", "HD128311", "HD37124"])].index,
            )
            if tail == "normal":
                for h in u.host:
                    evaluate("drop_" + h, u[u.host != h].index)
    pd.DataFrame(audit, columns=["study", "host", "tail", "max_cdf_error"]).to_csv(
        "quantile_audit.csv", index=False, float_format="%.7g"
    )
    df = pd.DataFrame(tab)
    df.to_csv("common_models.csv", index=False, float_format="%.8g")
    published().to_csv("published_cdf.csv", index=False, float_format="%.9g")
    print(df.iloc[:44].to_string(index=False))
    print(pd.DataFrame(audit).groupby([0, 2])[3].describe())


if __name__ == "__main__":
    run()
