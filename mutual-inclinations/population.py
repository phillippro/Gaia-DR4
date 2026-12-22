"""Marginal likelihood for noisy sky inclinations with an unobserved relative node.
The three literature sources do not supply homogeneous orbit likelihoods.
Run from the project root. All input angles are in degrees.
"""
import numpy as np
import pandas as pd
from scipy.special import i0e, logsumexp, ndtri, ndtr
from scipy.optimize import minimize
from scipy.stats import qmc, chi2, multivariate_t
from scipy.interpolate import CubicSpline
from functools import lru_cache

D = np.pi / 180
GRID = np.linspace(np.log(0.12), np.log(700), 361)


def sample():
    d = pd.read_csv("constraints.csv").set_index("host")
    d["P"] = pd.read_csv("coverage.csv").set_index("host").period_min_d
    assert d.index.is_unique and (d.P > 0).all()
    return d


@lru_cache(maxsize=128)
def sky(b):
    # x = signed departure of outer orbit from edge-on. p(x) follows
    # by integrating the vMF pole density over the sky node analytically.
    # Work in degrees for the noise convolution.
    x = np.arange(-89.95, 90, 0.1)
    k = 1 / (np.exp(GRID[:, None]) * D) ** 2
    h = k * np.cos(b * D) * np.cos(x * D)
    pdf = (
        (k / (-np.expm1(-2 * k)))
        * i0e(h)
        * np.exp(-2 * k * np.sin((x - b) * D / 2) ** 2)
        * np.cos(x * D)
        * D
    )
    assert np.max(abs(pdf.sum(axis=1) * 0.1 - 1)) < 1e-6
    return x, pdf


@lru_cache(maxsize=128)
def curve(y, sy, b, minimum):
    x, pdf = sky(b)
    # Fold a Gaussian error on signed inclination, then transform the
    # observed |x| to ||x|-b| for the minimum-angle plot in Dai et al.
    vals = [b + y] if minimum else [y]
    if minimum and b > y:
        vals.append(b - y)
    noise = sum(
        np.exp(-0.5 * ((x - z) / sy) ** 2) + np.exp(-0.5 * ((x + z) / sy) ** 2)
        for z in vals
    )
    return np.log(np.maximum((pdf @ noise) * 0.1 / (sy * np.sqrt(2 * np.pi)), 1e-290))


def matrix(d, sd=5, edge=False):
    return np.stack(
        [
            curve(
                r.offset_deg,
                sd if r.source == "D" else r.error_deg,
                0 if edge else r.b_deg,
                r.source == "D",
            )
            for r in d.itertuples()
        ]
    )


def replace_likelihoods(d, L, curves):
    # Average mirrored inner inclinations, integrating over the outer pole.
    # The unknown node is uniform in each conditional orbit likelihood.
    L = L.copy()
    for host in curves:
        if host not in d.index:
            continue
        j = d.index.get_loc(host)
        x, pdf = sky(d.loc[host, "b_deg"])
        ll = np.interp(x + 90, curves.index, curves[host])
        ll = np.logaddexp(ll, ll[::-1]) - np.log(2)
        L[j] = np.log(np.maximum(pdf @ np.exp(ll) * 0.1, 1e-290))
    return L


def fit(
    d,
    L,
    kind="split",
    adjust=True,
    scale=1.0,
    bits=15,
    seed=7,
    scatter=False,
    step=False,
    source_term=False,
):
    # Conditional population widths in degrees. Regularization per dex.
    X = [np.ones(len(d))]
    prior = [0.85]
    if kind == "split":
        X.append(d.giant.to_numpy() - 0.5)
        prior.append(scale)
    elif kind == "mass":
        X.append(np.log10(d.m_jup.to_numpy() / 0.1))
        prior.append(0.7 * scale)
    if source_term:
        X.append((d.source == "D").astype(float).to_numpy() - 0.5)
        prior.append(0.7)
    if adjust:
        X.extend(
            [
                (d.P.to_numpy() < 5).astype(float)
                if step
                else np.log10(d.P.to_numpy() / 10),
                d.multi.to_numpy() - 0.5,
                (d.e.to_numpy() - 0.35) / 0.3,
            ]
        )
        prior.extend([0.75, 1.0, 0.6])
    X = np.array(X).T
    mu = np.zeros(len(prior))
    mu[0] = np.log(15)
    prior = np.array(prior)
    # Uniform midpoint quadrature in truncated-normal eccentricity quantiles.
    if scatter:
        es = d.e_error.fillna(0.1).to_numpy()[:, None]
        ee = d.e.to_numpy()[:, None]
        lo = ndtr(-ee / es)
        hi = ndtr((1 - ee) / es)
        shifts = ndtri(lo + (hi - lo) * (np.arange(9) + 0.5) / 9) * es / 0.3
    spline = CubicSpline(GRID, L.T, axis=0)

    def target(par):
        v = par @ X.T
        if scatter:
            v = v[:, :, None] + par[:, None, -1:] * shifts
        a = np.clip(v, GRID[0], GRID[-1])
        j = np.minimum(((a - GRID[0]) / (GRID[1] - GRID[0])).astype(int), len(GRID) - 2)
        dx = a - GRID[j]
        ids = np.arange(len(d))[:, None] if scatter else np.arange(len(d))
        co = spline.c[:, j, ids]
        t = ((co[0] * dx + co[1]) * dx + co[2]) * dx + co[3]
        if scatter:
            t = logsumexp(t, axis=2) - np.log(9)
        return (
            t.sum(axis=1)
            - 0.5 * np.sum(((par - mu) / prior) ** 2, axis=1)
            - np.log(prior * np.sqrt(2 * np.pi)).sum()
        )

    def objective(q):
        return -target(q[None, :])[0]

    res = minimize(objective, mu, method="BFGS", tol=1e-5)
    if not res.success and np.linalg.norm(res.jac) > 0.002:
        raise RuntimeError(res.message)
    S = res.hess_inv * 1.55
    U = qmc.Sobol(len(mu) + 1, scramble=True, seed=seed).random_base2(bits)
    par = res.x + (ndtri(U[:, :-1]) @ np.linalg.cholesky(S).T) / np.sqrt(
        chi2.ppf(U[:, -1:], 6) / 6
    )
    logw = np.concatenate(
        [target(q) for q in np.array_split(par, max(1, len(par) // 2048))]
    ) - multivariate_t.logpdf(par, res.x, S, 6)
    w = np.exp(logw - logsumexp(logw))
    out = dict(
        n=len(d),
        giants=int(d.giant.sum()),
        logZ=logsumexp(logw) - np.log(len(w)),
        ESS=1 / (w @ w),
    )
    if kind != "null":

        def quant(v):
            j = np.argsort(v)
            return np.interp(
                [0.025, 0.16, 0.5, 0.84, 0.975], np.cumsum(w[j]) - 0.5 * w[j], v[j]
            )

        v = par[:, 1]
        out.update(zip(["lo", "q16", "median", "q84", "hi"], quant(np.exp(v))))
        out["p_negative"] = w[v < 0].sum()
        if kind == "mass":
            out["alpha"] = quant(v / np.log(10))[2]
    return out


def run(
    orbits="orbit_screen.csv",
    curves="conditional.csv",
    output="hierarchy.csv",
    joint_only=False,
):
    d = sample()
    o = pd.read_csv(orbits).set_index("host")
    rows = []
    cl = pd.read_csv(curves, index_col="i_deg")

    def add(
        key, D0, kind="split", adjust=True, sd=5, edge=False, conditional=False, **kw
    ):
        D0 = D0.copy()
        if kind == "mass":
            D0 = D0.dropna(subset=["m_jup"])
        L = matrix(D0, sd, edge)
        if conditional:
            L = replace_likelihoods(D0, L, cl)
        a = fit(D0, L, kind, adjust, **kw)
        z = fit(D0, L, "null", adjust, **kw)
        a.update(case=key, dlogZ=a["logZ"] - z["logZ"], ESS0=z["ESS"])
        rows.append(a)
        print(
            key,
            a["n"],
            np.round(
                [a[i] for i in ("lo", "median", "hi", "p_negative", "dlogZ", "ESS")], 3
            ),
            flush=True,
        )

    # Use published Gaia angular measurements once. Re-estimate RV
    # eccentricity where the local screening test passed.
    m = d.copy()
    for h, r in o.iterrows():
        if h in m.index and r.status == "screen" and (r.summary == 1 or r.ngaia > 0):
            m.loc[h, "e"] = r.e
    if joint_only:
        use = o.index[
            (o.ngaia > 0)
            & (o.nhip > 0)
            & (o.nrv > 0)
            & (o.summary == 0)
            & (o.status == "screen")
        ]
        joint = m.loc[m.index.intersection(use).intersection(cl.columns)]
        if joint.empty:
            raise ValueError(
                "No full three-instrument fits with metadata and likelihood grids"
            )
        for k in ["split", "mass"]:
            sub = joint if k == "split" else joint.dropna(subset=["m_jup"])
            if sub.giant.nunique() < 2:
                raise ValueError(
                    "Both mass groups are needed for the requested comparison"
                )
            add("joint_" + k, sub, kind=k, conditional=True, bits=18)
        pd.DataFrame(rows).set_index("case").to_csv(output, float_format="%.7g")
        return
    m = m[m.source != "X"]
    add("primary", m, bits=18)
    add("conditional_orbits", m, bits=17, conditional=True)
    add("source_shift", m, source_term=True, bits=17)
    add("mass_source", m, source_term=True, kind="mass", bits=17)
    add("prefer_D", dai_sample(m, False))
    add("repeat", m, seed=132, bits=18)
    add("unadjusted", m, adjust=False)
    add("all_literature", d)
    add("dr4_literature", d[d.source != "X"])
    add("mass_dex", m, kind="mass", bits=18)
    add("mass_dex_all", d, kind="mass")
    add(
        "mass_legacy19",
        m.drop(["WASP-132", "TOI-1533", "TOI-756"]),
        kind="mass",
        bits=18,
    )
    add(
        "mass_drop_ambiguous",
        m.drop(["K2-284", "TOI-756", "TOI-5614"]),
        kind="mass",
        bits=17,
    )
    add("mass_repeat", m, kind="mass", bits=18, seed=132)
    add("mass_ecc_error", m, kind="mass", scatter=True, bits=15)
    add("known_mass_split", m.dropna(subset=["m_jup"]))
    add("transit_only", m.assign(multi=m.transit_multi))
    add("hot_step", m, step=True)
    add("drop_ambiguous", m.drop(["K2-284", "TOI-756", "TOI-5614"]))
    add("omit_three_WASP", m.drop(["WASP-81", "WASP-34", "WASP-67"]))
    add("no_multis", m[m.multi == 0])
    add("Dai_only", dai_sample(m))
    singles = m[(m.multi == 0) & (m.P <= 10)]
    add("short_singles", singles, bits=17)
    add("short_mass", singles, kind="mass", bits=17)
    add("conditional_mass", m, kind="mass", conditional=True, bits=17)
    for host in m.dropna(subset=["m_jup"]).index:
        add("slope_without_" + host, m.drop(host), kind="mass", bits=14)
    add("edge_on", m, edge=True)
    add("eccentricity_error", m, scatter=True, bits=14)
    for sd in (2, 10, 15):
        add("error_" + str(sd), m, sd=sd)
    for sc in (0.5, 2):
        add("prior_" + str(sc), m, scale=sc, bits=17)
    for h in m.index:
        add("omit_" + h, m.drop(h), bits=14)
    pd.DataFrame(rows).set_index("case").to_csv(output, float_format="%.7g")


def dai_sample(m, only=True):
    d = m.copy()
    for h, y, e in [
        ("Kepler-94", 19, 0.35),
        ("WASP-132", 2, 0.19),
        ("TOI-5614", 52, 0.42),
        ("TIC390586021", 3, 0.48),
        ("TOI-1260", 2, 0.52),
        ("HD50554", 1, 0.48),
    ]:
        d.loc[h, ["source", "offset_deg", "e"]] = ["D", y, e]
    return d[d.source == "D"] if only else d


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--orbits", default="orbit_screen.csv")
    p.add_argument("--curves", default="conditional.csv")
    p.add_argument("--output", default="hierarchy.csv")
    p.add_argument(
        "--joint-only",
        action="store_true",
        help="Require actual Gaia, Hip2 and RV inputs. Exclude catalogue terms.",
    )
    args = p.parse_args()
    if args.joint_only and args.output == "hierarchy.csv":
        p.error("Use a separate --output with --joint-only")
    run(**vars(args))
