"""Conditional linear injection/recovery in the projected RV amplitude channel."""

import numpy as np, pandas as pd
from scipy.stats import norm
from fit import period

rng = np.random.default_rng(441701)
N = 30000
grid = [0.1, 0.3, 0.5, 1, 2, 3, 5, 10, 30, 100]


# For the linear Gaussian likelihood only the GLS slope and its
# covariance are needed: draw the exact sufficient statistic for each trial.
def curves(j, T, n):
    h0 = pd.read_csv("audit.csv").set_index("target").loc[j, "phi"]
    d = pd.read_csv(f"rv{j}.csv").query("keep==True")
    # Marginalize a separate historic RV offset, keeping only local K information
    u = np.cos(d.phase.values)
    w = (1000 * d.err.values) ** -2
    info = ((u - np.average(u, weights=w)) ** 2 * w).sum()
    old = np.zeros(10)
    old[[1, -1]] = [1, -9.5 - T / 2]
    F = np.zeros((3, len(grid), 10, 10))
    for season in range(T):
        days = season * 365.25 + np.sort(
            rng.choice(175, n, replace=False) + rng.uniform(0, 0.18, n)
        )
        t = days / 365.25 - T / 2
        a = 2 * np.pi * (27 * 365.25 + days - 6400) / period[j] - h0
        c, s = np.cos(a), np.sin(a)
        H = np.column_stack([np.cos(2 * a), np.sin(2 * a)])
        X = np.column_stack(
            [np.ones(n), c, s, s * t, s * t * t, H, H * t[:, None], c * t]
        )
        dt = days[:, None] - days
        ac = np.cos(a[:, None] - a) * np.exp(-abs(dt) / 32)
        for l, (act, tide) in enumerate([(0, 0), (0.3, 0.5), (3, 5)]):
            C = act**2 * ac + tide**2 * (H @ H.T)
            lam, Q = np.linalg.eigh(C)
            B = Q.T @ X
            F[l] += np.einsum(
                "ki,kj,sk->sij",
                B,
                B,
                1 / (np.square(grid)[:, None] + np.maximum(lam, 0)),
            )
    F += info * np.outer(old, old)
    return np.sqrt(np.linalg.inv(F)[:, :, -1, -1])


rows = []
tests = []
limits = []
for j in period:
    D = np.load(f"draw{j}.npy")
    b = np.median(D[:, 4])
    for T in [10, 15, 20]:
        for n in [10, 20, 30, 50, 75, 100, 150]:
            E = np.array([curves(j, T, n) for _ in range(6)])
            for l, label in enumerate(["white", "quiet", "active"]):
                for k, sig in enumerate(grid):
                    err = E[:, l, k]
                    se = np.median(err)
                    noise = err[rng.integers(6, size=N)]
                    ix = rng.integers(len(D), size=N)
                    B = D[ix, 4]
                    spin = 0.7 * rng.uniform(-1, 1, N)
                    z = rng.normal(size=N)
                    fixed = b * 0.5
                    naive = np.mean(abs(z + fixed / noise) > norm.isf(0.005))
                    iso = np.mean(abs(z + B * spin / noise) > norm.isf(0.005))
                    rows.append([j, T, n, sig, label, se, naive, iso, se / b])
                    if n in (30, 100, 150) and sig in (0.1, 1, 3, 10):
                        # residual J2 / symmetry-breaking linear slope. Nulls and positives
                        # independently draw the same physical nuisance population.
                        def contaminant():
                            q = rng.integers(len(D), size=N)
                            psi = np.deg2rad(rng.rayleigh(1, N))
                            return (
                                D[q, 5]
                                * 10 ** rng.uniform(-6, -5, N)
                                * np.cos(psi)
                                * np.sin(psi)
                                * np.cos(rng.uniform(0, 2 * np.pi, N))
                            )

                        for name, fraction in [
                            ("free-scale", 1),
                            ("external-99pct", 0.01),
                        ]:

                            def null():
                                return (
                                    fraction * contaminant()
                                    + rng.normal(size=N) * noise
                                ) / noise

                            crit = np.quantile(abs(null()), 0.99)
                            null2 = null()
                            tests.append(
                                [
                                    j,
                                    T,
                                    n,
                                    sig,
                                    label,
                                    name,
                                    crit,
                                    np.mean(abs(null2) > crit),
                                    np.mean(abs(null2) > norm.isf(0.005)),
                                    np.mean(abs(null2 + fixed / noise) > crit),
                                    np.mean(abs(null2 + spin * B / noise) > crit),
                                ]
                            )
            for l, label in enumerate(["white", "quiet", "active"]):
                e = np.median(E[:, l], axis=0)
                for x in [0.25, 0.5, 1]:
                    ok = np.array(grid)[e <= b * x / (norm.isf(0.005) + norm.ppf(0.9))]
                    limits.append([j, T, n, label, x, max(ok, default=0)])
pd.DataFrame(
    rows,
    columns="bh years peryr sigma model slope_error power05 power_iso err_chi_proj".split(),
).to_csv("grid.csv", index=False, float_format="%.7g")
pd.DataFrame(
    tests,
    columns="bh years peryr sigma model prior threshold fpr naive_fpr power05 power_iso".split(),
).to_csv("quadrupole.csv", index=False, float_format="%.7g")
pd.DataFrame(
    limits, columns="bh years peryr model projection max_sigma".split()
).to_csv("limits.csv", index=False)
