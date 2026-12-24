"""Compare two published period hypotheses on the same primary velocities.

The RV calculation is conditional. It uses one eccentric reflex signal and
optionally a trend and a simultaneous secondary-velocity term. It is not
an attempt to reproduce a published N-body fit. Angles refer to the star.
"""
import argparse
import numpy as np
from scipy.optimize import least_squares
from scipy.special import logsumexp, ndtri, gammaincinv
from scipy.stats import qmc

from observations import b, OUT, CACHE, velocities
from rv_design import forecast_rv

PERIODS = (821, 963)
SEEDS = (31, 79)


def dataset(tag):
    t, v, other, _, _ = velocities()
    if tag == "omit_first":
        t, v, other = t[1:], v[1:], other[1:]
    if tag == "nightly":
        _, ix, n = np.unique(np.floor(t), return_inverse=True, return_counts=True)
        t, v, other = [np.bincount(ix, weights=a) / n for a in (t, v, other)]
    y = v - v.mean()
    x = np.ones((len(t), 1))
    if tag != "constant":
        x = np.c_[x, (t - b.REF_A) / b.YEAR]
    if tag == "secondary":
        x = np.c_[x, (other - other.mean()) / 1000]
    return t, y, x, v.mean()


def basis(t, p, e, f):
    """Coefficients are K cos(omega), K sin(omega)."""
    M = b.TAU * ((t[None, :] - b.REF_A) / p[:, None] - f[:, None])
    E = b.kepler(M, e[:, None])
    e = e[:, None]
    c, s = np.cos(E), np.sin(E)
    return np.stack(((1 - e ** 2) * c, -np.sqrt(1 - e ** 2) * s), axis=2) / (1 - e * c)[:, :, None]


def integrate(t, y, X, period, seed, power):
    """Importance sample the exact linear Student proposal, adapting rv_design.py.

    Log evidence is only defined up to a constant common to all periods
    on *the same sample with the same nuisance design*. K has log-flat
    density on 5--500 m/s, transformed to two Cartesian coefficients.
    """
    pin = np.linalg.pinv(X)
    z = y - X @ (pin @ y)
    nu = len(t) - X.shape[1] - 2
    seq = qmc.Sobol(6, seed=seed, scramble=True).random_base2(power)
    bank = []
    for pts in np.array_split(seq, max(1, len(seq) // 1024)):
        P = 500 * 3.2 ** pts[:, 0] if period == 0 else np.full(len(pts), period)
        e = 0.95 * pts[:, 1]
        phase = pts[:, 2] - 0.5
        A = basis(t, P, e, phase)
        R = A - X @ (pin @ A)
        RT = R.transpose(0, 2, 1)
        gram = RT @ R
        cov = np.linalg.inv(gram)
        mu = (cov @ (RT @ z)[:, :, None])[:, :, 0]
        rss = np.sum(((R @ mu[:, :, None])[:, :, 0] - z) ** 2, axis=1)
        sd = np.sqrt(rss / (2 * gammaincinv(nu / 2, pts[:, 5])))
        ab = mu + (np.linalg.cholesky(cov) @ ndtri(pts[:, 3:5])[:, :, None])[:, :, 0] * sd[:, None]
        K = np.linalg.norm(ab, axis=1)
        om = np.arctan2(ab[:, 1], ab[:, 0])
        valid = (K >= 5) & (K <= 500)
        logwt = -nu / 2 * np.log(rss) - 0.5 * np.log(np.linalg.det(gram)) - 2 * np.log(K)
        bank.append(np.c_[P, e, phase, om, K, logwt][valid])
    a = np.vstack(bank)
    logZ = logsumexp(a[:, 5])
    return a[:, :5], np.exp(a[:, 5] - logZ), logZ - np.log(len(seq))


def draw(a, w, size, seed):
    rng = np.random.default_rng(seed)
    cdf = np.cumsum(w)
    cdf[-1] = 1
    vals = a[np.searchsorted(cdf, (np.arange(size) + rng.random(size)) / size)]
    return vals[rng.permutation(size)]


def profile(t, y, x, offset, period, a, weights, emax):
    """Variable projection over offsets and trend. Optimize from diverse starts."""
    pin = np.linalg.pinv(x)

    def residual(z):
        orbital = forecast_rv(np.r_[period, z][None, :], t)[0]
        dy = y - orbital
        return dy - x @ (pin @ dy)

    starts = []
    # Include prior-weighted and fixed-phase starts for eccentric local minima.
    for low in np.arange(-0.5, 0.5, 0.125):
        ind = np.flatnonzero((a[:, 2] >= low) & (a[:, 2] < low + 0.125) & (a[:, 1] < emax))
        if len(ind):
            starts.append(a[ind[np.argmax(weights[ind])], 1:])
    for e in (0.4, min(0.94, emax)):
        ph = np.arange(-0.5, 0.5, 1 / 24)
        samples = basis(t, np.full(len(ph), period), np.full(len(ph), e), ph)
        for phase, B in zip(ph, samples):
            u, v = np.linalg.lstsq(np.c_[B, x], y, rcond=None)[0][:2]
            starts.append(np.array([e, phase, np.arctan2(v, u), np.clip(np.hypot(u, v), 5, 500)]))
    best = None
    good = 0
    for start in starts:
        opt = least_squares(
            residual,
            start,
            x_scale="jac",
            max_nfev=300,
            bounds=([0, -2, -10, 5], [emax, 2, 10, 500]),
            ftol=1e-10,
            xtol=1e-10,
        )
        if opt.success:
            good += 1
            if best is None or opt.cost < best.cost:
                best = opt
    if best is None:
        raise ValueError("profile fit stalled")
    e, f, o, k = best.x
    coeff = pin @ (y - forecast_rv(np.r_[period, best.x][None, :], t)[0])
    return dict(
        emax=emax,
        converged=good,
        trials=len(starts),
        e=e,
        K_mps=k,
        omega_deg=np.degrees(o) % 360,
        T_peri_JD=b.REF_A + period * ((f + 0.5) % 1 - 0.5),
        gamma_mps=coeff[0] + offset,
        slope_mps_yr=coeff[1] if len(coeff) > 1 else 0.0,
        leakage_mps_per_kms=coeff[2] if len(coeff) > 2 else None,
        rms_mps=np.sqrt(np.mean(best.fun ** 2)),
        rss_mps2=2 * best.cost,
        deviance_profile=len(t) * np.log(2 * best.cost / len(t)),
    )


def run(power, free_power, do_profile=True):
    table = []
    fits = []
    for tag in ("trend", "constant", "secondary", "omit_first", "nightly"):
        t, y, x, gamma = dataset(tag)
        for seed in SEEDS:
            logz = {}
            for period in (*PERIODS, 0) if tag in ("trend", "constant", "secondary") else PERIODS:
                n = free_power if period == 0 else power
                A, w, z = integrate(t, y, x, period, seed, n)
                logz[period] = z
                a = draw(A, w, 16384, seed + period)
                if tag in ("trend", "constant", "secondary"):
                    np.save(CACHE / f"rv_{tag}_{period}_{seed}.npy", a)
                qs = np.percentile(a[:, [0, 1, 4]], [16, 50, 84], axis=0).T
                row = dict(
                    model=tag,
                    seed=seed,
                    period=period or "free",
                    n=len(t),
                    samples=2 ** n,
                    ess=1 / (w @ w),
                    max_fraction=w.max(),
                )
                for name, q in zip(("P", "e", "K"), qs):
                    row.update({f"{name}_{i}": v for i, v in zip([16, 50, 84], q)})
                row["lnZ_minus_821"] = z - logz[821]
                table.append(row)
                print(
                    tag,
                    seed,
                    period,
                    round(row["ess"]),
                    round(row["lnZ_minus_821"], 4),
                    np.round(qs[0], 1),
                    flush=True,
                )
                if do_profile and seed == SEEDS[0] and period:
                    for cap in (0.80, 0.95):
                        f = profile(t, y, x, gamma, period, A, w, cap)
                        fits.append(dict(model=tag, n=len(t), P_d=period, **f))
                        print(
                            "profile",
                            cap,
                            round(f["e"], 4),
                            round(f["K_mps"], 2),
                            round(f["rms_mps"], 4),
                            round(f["slope_mps_yr"], 3),
                            flush=True,
                        )
            b.write_table(OUT / "rv_quadrature.tsv", table)
            if fits:
                b.write_table(OUT / "rv_profiles.tsv", fits)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--power", type=int, default=17)
    p.add_argument("--free-power", type=int, default=19)
    p.add_argument("--skip-profiles", action="store_true")
    args = p.parse_args()
    run(args.power, args.free_power, not args.skip_profiles)
