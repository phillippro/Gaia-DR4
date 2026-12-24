"""RV-only ephemeris stress test and an illustrative observing design.

Adapted from HD41004_Joint_Bayesian/independent.py. No astrometry, no
extrapolation of the fitted zero point or linear slope across decades.
"""
import argparse
from datetime import date
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.special import logsumexp, ndtri, gammaincinv
from scipy.stats import qmc

import binary as b


def integrate(t, v, seed, fixed, power, trend=True):
    """Integrate out RV offsets/scatter, sampling K cos(omega), K sin(omega).

    Variables are P, e, phase = (Tperi - REF_A)/P, stellar omega, K.
    Importance weights include the K^-2 Jacobian for a log-uniform K.
    """
    centered = t - b.REF_A
    design = np.column_stack([np.ones(len(t)), centered / b.YEAR])[:, : 2 if trend else 1]
    pin = np.linalg.pinv(design)
    velocity = v - np.mean(v)
    y = velocity - design @ (pin @ velocity)
    nu = len(v) - design.shape[1] - 2
    seq = qmc.Sobol(6, scramble=True, seed=seed).random_base2(power)
    result = []
    for pts in np.array_split(seq, max(1, len(seq) // 1024)):
        p = np.full(len(pts), 963.0) if fixed else 500 * 3.2 ** pts[:, 0]
        e = 0.95 * pts[:, 1]
        phase = pts[:, 2] - 0.5
        M = b.TAU * (centered[None, :] / p[:, None] - phase[:, None])
        E = b.kepler(M, e[:, None])
        c, s = np.cos(E), np.sin(E)
        ec = e[:, None]
        basis = (
            np.stack([(1 - ec ** 2) * c, -np.sqrt(1 - ec ** 2) * s], axis=2)
            / (1 - ec * c)[:, :, None]
        )
        R = basis - design @ (pin @ basis)
        RT = R.transpose(0, 2, 1)
        gram = RT @ R
        cov = np.linalg.inv(gram)
        mean = (cov @ (RT @ y)[:, :, None])[:, :, 0]
        chi2 = np.sum(((R @ mean[:, :, None])[:, :, 0] - y) ** 2, axis=1)
        z = ndtri(pts[:, 3:5])
        scale = np.sqrt(chi2 / (2 * gammaincinv(nu / 2, pts[:, 5])))
        ab = mean + (np.linalg.cholesky(cov) @ z[:, :, None])[:, :, 0] * scale[:, None]
        K = np.linalg.norm(ab, axis=1)
        omega = np.arctan2(ab[:, 1], ab[:, 0])
        logw = -nu / 2 * np.log(chi2) - 0.5 * np.log(np.linalg.det(gram)) - 2 * np.log(K)
        valid = (K >= 5) & (K <= 500)
        result.append(np.c_[p, e, phase, omega, K, logw][valid])
    samples = np.vstack(result)
    prob = np.exp(samples[:, 5] - logsumexp(samples[:, 5]))
    return samples[:, :5], prob


def forecast_rv(draws, jd):
    p, e, ph, om, K = draws.T[:, :, None]
    M = b.TAU * ((np.atleast_1d(jd)[None, :] - b.REF_A) / p - ph)
    return K * b.ellipse(M, e, om)[2]


def posterior_summary(draws, weights, seed, power):
    # Resampling here is only for numerical propagation.
    rng = np.random.default_rng(seed)
    quant = (np.arange(8192) + rng.random()) / 8192.0
    resampled = draws[np.searchsorted(np.cumsum(weights), quant)]
    qs = np.percentile(resampled[:, [0, 1, 4]], [5, 16, 50, 84, 95], axis=0)
    stats = dict(
        seed=seed,
        proposed=2 ** power,
        accepted=len(draws),
        ess=float(1 / (weights @ weights)),
        largest_weight=weights.max(),
        P_quantiles=qs[:, 0].tolist(),
        e_quantiles=qs[:, 1].tolist(),
        K_quantiles=qs[:, 2].tolist(),
        Pr_K_above_200=float(weights[draws[:, 4] > 200].sum()),
    )
    return resampled, stats


def sample_grid(data, work, out):
    import scipy

    work.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    (t, v), _, _ = b.load(data)
    info = {}
    seed_results = {}
    for name, fixed, trend, power in [
        ("fixed", True, True, 17),
        ("free", False, True, 19),
        ("no_drift", False, False, 18),
    ]:
        seed_results[name] = []
        for seed in (15, 42):
            bank, prob = integrate(t, v, seed, fixed, power, trend=trend)
            draws, stats = posterior_summary(bank, prob, seed, power)
            seed_results[name].append(stats)
            info[name + str(seed)] = draws
            print(
                name,
                seed,
                "ESS",
                round(stats["ess"]),
                "P16,50,84",
                np.round(stats["P_quantiles"][1:4], 1),
                flush=True,
            )
    np.savez(work / "draws.npz", **info)
    b.save_json(
        out / "rv_posterior.json",
        dict(
            kind="RV-only sensitivity, conditional on stated priors",
            n_A=len(t),
            numpy=np.__version__,
            scipy=scipy.__version__,
            quantiles=[0.05, 0.16, 0.5, 0.84, 0.95],
            input_sha256=b.provenance([data / b.FILES[0]]),
            models=seed_results,
        ),
    )


# A coarse visibility cut, using the pilot's field centre and La Silla.
RA, DEC = 89.95687, -48.23969
LAT, LON = -29.25, -(70 + 44 / 60)
SIGMA = 10.0


def day_number(dt):
    return 2451544.5 + (dt - date(2000, 1, 1)).days


def degrees_above_horizon(jd):
    """Geometric altitude of HD 41004 and the Sun. UTC approximates UT1."""
    import erfa

    ut = np.asarray(jd) - 2451545.0
    tt = ut + 69.184 / 86400
    earth, _ = erfa.epv00(2451545.0, tt)
    sun = -earth["p"]
    sun /= np.linalg.norm(sun, axis=-1, keepdims=True)
    rot = erfa.pnm06a(2451545.0, tt)
    lst = erfa.gst06a(2451545.0, ut, 2451545.0, tt) + np.radians(LON)
    zen = erfa.s2c(lst, np.full_like(lst, np.radians(LAT)))
    icrs = np.einsum("...ji,...j->...i", rot, zen)
    star = erfa.s2c(np.radians(RA), np.radians(DEC))
    return np.degrees(np.arcsin(icrs @ star)), np.degrees(np.arcsin(np.sum(icrs * sun, axis=-1)))


def candidates(until=2029):
    """First and 15th UTC of every month. Require a two-hour dark window."""
    dates = [
        date(y, m, d)
        for y in range(2027, until + 1)
        for m in range(1, 13)
        for d in (1, 15)
        if (y, m) <= (until, 4)
    ]
    jd = np.array([day_number(dt) for dt in dates])[:, None] + np.arange(49)[None, :] / 96.0
    star, sun = degrees_above_horizon(jd)

    def stamp(minute):
        return f"{minute//60:02d}:{minute%60:02d}"

    rows = []
    for i, dt in enumerate(dates):
        good = np.where((star[i] >= 45) & (sun[i] <= -18))[0]
        window = max(np.split(good, np.where(np.diff(good) > 1)[0] + 1), key=len)
        if len(window) < 9:
            continue
        j = window[len(window) // 2]
        rows.append(
            dict(
                date_utc=dt.isoformat(),
                start_utc=stamp(window[0] * 15),
                end_utc=stamp(window[-1] * 15),
                example_utc=stamp(j * 15),
                jd_utc=jd[i, j],
                alt_deg=star[i, j],
                sun_alt_deg=sun[i, j],
            )
        )
    return rows


def triplets(jd, end):
    # Begin the programme before the end of April 2027.
    return np.array(
        [
            (i, j, k)
            for i, j, k in combinations(range(len(jd)), 3)
            if jd[i] < day_number(date(2027, 5, 1))
            and jd[k] < day_number(end)
            and jd[j] - jd[i] >= 21
            and jd[k] - jd[j] >= 21
        ],
        dtype=int,
    )


def curvature(jd, rv, ix):
    """Contrast against a line through visits 1, 3 and unit noise scaling."""
    i, j, k = ix.T
    w = (jd[j] - jd[i]) / (jd[k] - jd[i])
    return rv[..., j] - (1 - w) * rv[..., i] - w * rv[..., k], np.sqrt(1 + w * w + (1 - w) ** 2)


def power(jd, rv, ix, sigma=SIGMA):
    """Two-sided Gaussian 3-sigma test of a straight line, for given RV curves."""
    from scipy.special import ndtr

    ans = []
    for start in range(0, len(ix), 64):
        c, s = curvature(jd, rv, ix[start : start + 64])
        d = c / (s * sigma)
        ans.append((ndtr(-3 - d) + ndtr(d - 3)).mean(axis=0))
    return np.concatenate(ans)


def branches(base):
    import csv

    with (base / "fixed.tsv").open() as stream:
        high = next(csv.DictReader(stream, delimiter="\t"))
    moderate = b.forecast_branch(base)
    if high["converged"] != "True" or float(high["e_A"]) < 0.8:
        raise ValueError("Expected a high-eccentricity fixed-period solution first")
    return np.stack([b.unpack(row) for row in (high, moderate)])


def phase_check(draws, targets):
    p, _, ph, _, _ = draws.T
    summary = []
    for jd in targets:
        fraction = ((jd - b.REF_A) / p - ph + 0.5) % 1 - 0.5
        summary.append(
            dict(
                within_30d=np.mean(np.abs(fraction) * p <= 30),
                within_60d=np.mean(np.abs(fraction) * p <= 60),
                concentration=abs(np.exp(1j * b.TAU * fraction).mean()),
            )
        )
    return summary


def alternatives(dates, jd, bank, rv_pair, ix, out):
    """Nearby observing windows and the value of one more visit."""
    from itertools import product
    from scipy.stats import chi2, ncx2, norm

    labels = np.array([r["date_utc"] for r in dates])
    neighboring = [np.where(abs(jd - t) <= 17)[0] for t in jd[ix]]
    cases = np.array(list(product(*neighboring)))
    probs = power(jd, bank["free42"], cases)
    smooth = power(jd, bank["fixed42"], cases)
    c, s = curvature(jd, rv_pair, cases)
    rows = []
    for k, (i, j, l) in enumerate(cases):
        rows.append(
            dict(
                first=labels[i],
                middle=labels[j],
                last=labels[l],
                free42=probs[k],
                fixed42=smooth[k],
                C_high_mps=c[0, k],
                C_moderate_mps=c[1, k],
                separation_sigma=abs(c[0, k] - c[1, k]) / (s[k] * SIGMA),
            )
        )
    b.write_table(out / "nearby_dates.tsv", rows)

    # The residual subspace for four RVs and two nuisance coefficients has dimension 2.
    crit = chi2.isf(2 * norm.sf(3), df=2)
    trials = []
    for k, t in enumerate(jd):
        if np.min(abs(t - jd[ix])) < 21:
            continue
        obs = np.sort(np.r_[ix, k])
        X = np.c_[np.ones(4), (jd[obs] - jd[obs[0]]) / b.YEAR]
        W = np.linalg.qr(X, mode="complete")[0][:, 2:]
        row = dict(
            add_utc=labels[k],
            separation_sigma=np.linalg.norm(np.diff(rv_pair[:, obs], axis=0) @ W) / SIGMA,
        )
        for name in ("free15", "free42", "fixed42", "no_drift42"):
            nc = np.sum((bank[name][:, obs] @ W / SIGMA) ** 2, axis=1)
            row[name] = ncx2.sf(crit, df=2, nc=nc).mean()
        trials.append(row)
    b.write_table(out / "fourth_visit.tsv", trials)


def plan(base, work, out):
    import erfa

    dates = candidates()
    b.write_table(out / "visibility.tsv", dates)
    jd = np.array([r["jd_utc"] for r in dates])
    with np.load(work / "draws.npz") as draws:
        bank = {k: forecast_rv(draws[k], jd) for k in draws}
        high, moderate = branches(base)
        tperi = [b.REF_A - x[6] * x[8] / b.TAU for x in (high, moderate)]
        # Choose the cycle around late 2028 to early 2029, regardless of angle wrap.
        tperi = [t + round((day_number(date(2029, 1, 1)) - t) / 963.0) * 963.0 for t in tperi]
        phase = {k: phase_check(draws[k], tperi) for k in draws}
    planet = np.stack([b.inner(jd, x[6:], b.REF_A)[2] for x in (high, moderate)])
    binary = np.stack([-0.4 / 1.1 * b.outer(jd, x, 1.1, 25.17)[1] for x in (high, moderate)])
    table = []
    for label, end in [("2027", date(2028, 1, 1)), ("to_Apr2029", date(2029, 5, 1))]:
        tri = triplets(jd, end)
        C, s = curvature(jd, binary + planet, tri)
        cb, _ = curvature(jd, binary, tri)
        contrast = np.abs(C[0] - C[1]) / (s * SIGMA)
        utility = power(jd, bank["free15"], tri)
        fixed = power(jd, bank["fixed15"], tri)
        for goal, score in [("free", utility), ("fixed", fixed), ("two_branches", contrast)]:
            k = int(score.argmax())
            i, j, l = tri[k]
            row = dict(
                horizon=label,
                criterion=goal,
                candidates=len(tri),
                first=dates[i]["date_utc"],
                middle=dates[j]["date_utc"],
                last=dates[l]["date_utc"],
                sigma_C_mps=s[k] * SIGMA,
                free15=utility[k],
                fixed15=fixed[k],
                C_high_mps=C[0, k],
                C_moderate_mps=C[1, k],
                outer_C_high_mps=cb[0, k],
                outer_C_moderate_mps=cb[1, k],
                separation_sigma=contrast[k],
            )
            for name in ["free42", "fixed42", "no_drift42", "no_drift15"]:
                row[name] = power(jd, bank[name], tri[k : k + 1])[0]
            for scale in (5.0, 20.0):
                row["free42_sigma" + str(int(scale))] = power(
                    jd, bank["free42"], tri[k : k + 1], scale
                )[0]
            table.append(row)
    b.write_table(out / "schedule.tsv", table)
    alternatives(dates, jd, bank, binary + planet, tri[utility.argmax()], out)
    b.save_json(
        out / "design.json",
        dict(
            ra_deg=RA,
            dec_deg=DEC,
            lat_deg=LAT,
            lon_deg=LON,
            erfa=erfa.__version__,
            sigma_mps=SIGMA,
            nominal_periastra_jd_high_then_moderate=tperi,
            phase_checks=phase,
            input_sha256=b.provenance([base / "fixed.tsv", out / "rv_posterior.json"]),
        ),
    )
    for row in table:
        print(
            row["horizon"],
            row["criterion"],
            row["first"],
            row["middle"],
            row["last"],
            "power (free, fixed), branch separation",
            *(round(row[k], 3) for k in ["free42", "fixed42", "separation_sigma"]),
        )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--data", type=Path, default=b.DEFAULT)
    cli.add_argument("--base", type=Path, default=Path("results"))
    cli.add_argument("--work", type=Path, default=Path("work/rv"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    sample_grid(args.data, args.work, args.out)
    plan(args.base, args.work, args.out)
