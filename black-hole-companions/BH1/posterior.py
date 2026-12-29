from joint import *
import multiprocessing as mp


def sample(j):
    np.random.seed(443 + j)
    r = np.random.default_rng(47 + j)
    f, D, W, res, sig = fit()
    p = f.x
    P = (
        1 / np.load("search_full.npz")["freq"][np.load("search_full.npz")["best"][j]]
        if j >= 0
        else 0
    )
    lo = [np.log(180), 0.2, -1, 1, 1.0, 0, -1, 55]
    hi = [np.log(190), 0.65, 0.5, 4, 3, 4, 1, 75]
    if j >= 0:
        dw = 0.0025 * P
        lo.extend([np.log(P) - dw, 0.00001, -12, -0.99999, -12, -12, np.log(1)])
        hi.extend([np.log(P) + dw, 0.6, 12, 0.99999, 12, 12, np.log(300)])
        fits = []
        for k in range(7):
            ini = np.r_[
                p,
                np.log(P),
                0.1,
                r.uniform(-pi, pi),
                r.uniform(-0.85, 0.85),
                r.uniform(-pi, pi),
                r.uniform(-pi, pi),
                np.log(20),
            ]
            fits.append(
                least_squares(res, ini, bounds=(lo, hi), max_nfev=100, x_scale="jac")
            )
        f = min(fits, key=lambda f: f.cost)
    lo = np.array(lo)
    hi = np.array(hi)
    q = f.x

    def prob(v):
        if not (np.all(v > lo) and np.all(v < hi)):
            return -np.inf
        R = res(v)
        lp = np.log(np.sin(v[4]))
        if j >= 0:
            e = v[9]
            lp += -0.133 * np.log(e) + 2.03 * np.log(1 - e)
            if (0.93 * (np.exp(v[8]) / 365.25) ** 2) ** (1 / 3) * (
                1 - e
            ) < 1.35 / 215.032:
                return -np.inf
        return lp - 0.5 * (R @ R)

    n = 40
    std = np.clip(np.linalg.norm(np.linalg.pinv(f.jac), axis=1) * 0.12, 1e-9, 0.05)
    start = (
        np.clip(q + r.normal(size=(n, len(q))) * std, lo + 1e-8, hi - 1e-8)
        + r.normal(size=(n, len(q))) * 1e-11
    )
    if j >= 0:
        start[:, 9] = r.uniform(0.015, 0.25, n)
        start[:, 11] = r.uniform(-0.97, 0.97, n)
        start[:, 12] = r.uniform(-pi, pi, n)
        start[:, 13] = r.uniform(-pi, pi, n)
        start[:, 10] = q[10] + q[13] - start[:, 13]
        start[:, 10] = (start[:, 10] + pi) % (2 * pi) - pi
        start[:, 14] = r.uniform(np.log(4), np.log(80), n)
    sampler = emcee.EnsembleSampler(n, len(q), prob)
    sampler.run_mcmc(start, 1350, skip_initial_state_check=True)
    chain = sampler.get_chain(discard=550, thin=4)
    np.savez_compressed(
        "posterior" + str(j) + ".npz",
        chain=chain,
        map_ls=q,
        chi=2 * f.cost,
        acc=sampler.acceptance_fraction.mean(),
        logp=sampler.get_log_prob(discard=550, thin=4),
    )
    print(
        j,
        P,
        2 * f.cost,
        sampler.acceptance_fraction.mean(),
        np.percentile(np.exp(chain[:, :, -1 if j >= 0 else 0]), [16, 50, 84]),
        flush=True,
    )


if __name__ == "__main__":
    with mp.Pool(4) as pool:
        pool.map(sample, [-1, 0, 1, 2])
