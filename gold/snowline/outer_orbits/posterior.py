"""Mass, orbital extent, prior sensitivities and ensemble diagnostics for follow-up targets."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtri
from scipy.stats import rankdata

from kepler_fit import HD, INPUT, OUT, MJ, AU, DAYS, TAU, Target, axis, physical, PHYSICAL
from sample import MODES

GM_SUN = 1.3271244e20
REF = {"joint", "early", "updated"}
MASSES = {26161: (1.303, 0.066), 68988: (1.201, 0.022)}


def solve_mass(f, m):
    """Solve m2^3/(m+m2)^2=f in solar masses. Newton iterates from above."""
    # (m+x)^(2/3) <= m^(2/3) + x^(2/3), with
    # f^(1/3)*x^(2/3) <= (f + 2*x)/3. This gives a close upper bound.
    x = 3.0 * np.cbrt(f * m * m) + f
    for _ in range(16):
        r = x / (m + x)
        x -= (x * r * r - f) / (r * r * (3.0 - 2.0 * r))
    np.testing.assert_allclose(x * (x / (m + x)) ** 2, f, atol=1.0e-14, rtol=2.0e-11)
    return x


def derive(p, host):
    period, e, ci = p[:, 0], p[:, 1], p[:, 5]
    a1 = axis(p.T)
    unit = GM_SUN * (86400.0 * period / TAU) ** 2 / AU ** 3
    f = a1 ** 3 / unit
    mass = solve_mass(f, host)
    reduced = solve_mass(f * (1.0 - ci ** 2) ** 1.5, host)
    a = np.cbrt(unit * (host + mass))
    np.testing.assert_allclose(a1, a * mass / (host + mass), rtol=1.0e-10)
    return dict(
        mj=MJ * mass,
        au=a,
        periastron_au=a * (1.0 - e),
        inclination=np.rad2deg(np.arccos(ci)),
        edge_on_mj=MJ * reduced,
        period_yr=period / DAYS,
        reflex_au=a1,
    )


def read(folder, mode, hd):
    paths = sorted(folder.glob(f"{mode}_{hd}_*.npz"))
    if len(paths) < 2:
        raise ValueError("At least two independent ensembles needed for " + str((mode, hd)))
    chains, checks, seeds = [], [], []
    for path in paths:
        with np.load(path) as a:
            v = a["chain"]
            if not np.isfinite(v).all():
                raise ArithmeticError(path)
            walkers, burn, steps, thin = a["settings"]
            if v.shape[:2] != (steps // thin, walkers):
                raise ValueError("Changed sampling settings")
            seeds.append(tuple(a["seed"]))
            checks.append(
                dict(
                    ensemble=int(a["seed"][-1]),
                    walkers=walkers,
                    burn=burn,
                    steps=steps,
                    thin=thin,
                    burn_accept=a["accept"][0],
                    accept=a["accept"][1],
                    max_lp=v[:, :, -1].max(),
                )
            )
            chains.append(v)
    if len(seeds) != len(set(seeds)):
        raise ValueError("Repeated seeds")
    return np.stack(chains), checks


def quant(x, w=None):
    cuts = [0.025, 0.16, 0.5, 0.84, 0.975]
    if w is None:
        q = np.quantile(x, cuts)
    else:
        idx = np.argsort(x)
        u = w[idx]
        q = np.interp(cuts, (u.cumsum() - 0.5 * u) / u.sum(), x[idx])
    return dict(zip(["p025", "p16", "p50", "p84", "p975"], q))


def rank_rhat(x):
    # rows are split walker chains. Coupling within an ensemble makes this diagnostic only.
    a = x.transpose(0, 2, 1).reshape(-1, x.shape[1] // 2)
    n = a.shape[1]

    def one(v):
        ranks = rankdata(v, method="average")
        r = ndtri((ranks - 0.375) / (len(ranks) + 0.25)).reshape(a.shape)
        return np.sqrt(
            (n - 1.0) / n + np.var(r.mean(axis=1), ddof=1) / np.mean(r.var(axis=1, ddof=1))
        )

    return max(one(a), one(abs(a - np.median(a))))


def diagnostics(x):
    # Account for within-ensemble coupling in the batch calculation.
    chunks = 6
    k = x.shape[0]
    batches = x.reshape(k * chunks, -1).mean(axis=1)
    sd = np.std(x, ddof=1)
    mean_err = np.std(batches, ddof=1) / np.sqrt(len(batches))
    # Check the independent runs directly, including the tails.
    ranges = np.ptp(np.percentile(x, [16, 50, 84], axis=(1, 2)), axis=1) / sd
    return dict(
        batch_se=mean_err,
        batch_ess=min(x.size, (sd / mean_err) ** 2),
        median_spread_sd=ranges[1],
        max_spread_sd=ranges.max(),
        split_rhat=rank_rhat(x),
    )


def membership(values, w):
    m, a = values["mj"], values["au"]
    box = (a >= 5.0) & (a < 20.0)
    return dict(
        in_mass=np.sum(w * ((m >= 10.0) & (m < 20.0))),
        in_radius=np.sum(w * box),
        in_both=np.sum(w * box * ((m >= 10.0) & (m < 20.0))),
        in_broad=np.sum(w * box * ((m >= 5.0) & (m < 20.0))),
        above20=np.sum(w * (m >= 20.0)),
        at_least80=np.sum(w * (m >= 80.0)),
    )


def one(folder, mode, hd):
    t = Target(hd, **MODES[mode])
    x, records = read(folder, mode, hd)
    shape = x.shape[:3]
    start = dict(hd=hd, mode=mode, n_rv=len(t.rv), n_gaia=len(t.sky), n_hip=len(t.hip))
    p = physical(x[:, :, :, :-1].reshape(-1, t.n))
    h = t.h
    rng = np.random.default_rng([27122026, hd, list(MODES).index(mode)])
    z = rng.standard_normal(len(p))
    host = h.mass_c + h.mass_err_c * z
    if host.min() < 0.2:
        raise ValueError("Check primary masses")
    core = {k: p[:, i] for i, k in enumerate(PHYSICAL[: t.n])}
    if t.mode == "rv":  # isotropic posterior from a prior only, not a mass determination
        core = {k: v for k, v in core.items() if k not in ("j_gaia", "node", "cosi")}
    values = derive(p, host)
    all_vals = {**core, **values}
    samples = []
    for key, a in all_vals.items():
        samples.append(
            dict(**start, quantity=key, **quant(a), sd=np.std(a), **diagnostics(a.reshape(shape)))
        )
    for i, r in enumerate(records):
        r.update(start)
        for key in ("period", "e", "mj", "au", "inclination"):
            v = all_vals[key].reshape(shape)[i]
            r[key] = np.median(v)
    prior = []
    m = values["mj"] / MJ
    # The mass-log Jacobian d log M2 / d log K at fixed P and i.
    cases = {
        "reference": np.ones(len(p)),
        "log_mass": 1.0 / (1.0 - (2.0 / 3.0) * m / (host + m)),
        "thermal": 2.0 * p[:, 1],
        "declining_e": 2.0 * (1.0 - p[:, 1]),
        "longer": np.sqrt(p[:, 0]),
        "shorter": 1.0 / np.sqrt(p[:, 0]),
    }
    if hd in MASSES:
        cases["An_primary"] = cases["log_mass"].copy()
    for law, u in cases.items():
        a = all_vals
        if law == "An_primary":
            mean, sig = MASSES[hd]
            hm = mean + sig * z
            alt = derive(p, hm)
            a = {**core, **alt}
            mass = alt["mj"] / MJ
            u = 1.0 / (1.0 - 2.0 / 3.0 * mass / (hm + mass))
        w = u / u.sum()
        v = dict(**start, law=law, **membership(a, w), relative_ess=1.0 / (len(p) * (w @ w)))
        for key in ["period_yr", "e", "mj", "au", "inclination", "edge_on_mj"]:
            q = quant(a[key], w)
            for suffix in ["p16", "p50", "p84"]:
                v[key + "_" + suffix] = q[suffix]
        prior.append(v)
    return samples, records, prior


def write(rows, name, out=OUT):
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / (name + ".tsv"), sep="\t", index=False, float_format="%.10g")


def summarize(folder, modes, out):
    samples, records, prior = [], [], []
    for mode in modes:
        for hd in HD:
            if mode.endswith("no_activity") and hd != 68988:
                continue
            if mode.startswith("broad_") and hd != 26161:
                continue
            x, y, z = one(folder, mode, hd)
            samples.extend(x)
            records.extend(y)
            prior.extend(z)
            print(
                mode,
                hd,
                "worst Rhat, lowest batch ESS, largest median difference",
                max(r["split_rhat"] for r in x),
                min(r["batch_ess"] for r in x),
                max(r["median_spread_sd"] for r in x),
                flush=True,
            )
    write(samples, "parameters", out)
    write(records, "ensembles", out)
    write(prior, "membership", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=INPUT / "chains")
    p.add_argument("--modes", nargs="+", choices=list(MODES), default=["joint", "early", "updated"])
    p.add_argument("--out", type=Path, default=OUT)
    summarize(**vars(p.parse_args()))
