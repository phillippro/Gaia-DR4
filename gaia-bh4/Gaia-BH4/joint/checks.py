from fit import *

for seed in [101, 252]:
    F = f"{num}_{seed}"
    a = np.loadtxt(F + ".csv", delimiter=",")
    if num == 4:
        for emax in [0.05, 0.10, 0.20]:
            imp = (a[:, 1] < emax) * 0.49 / (2 * pi * emax * a[:, 1])
            u = imp * a[:, -1]
            print(
                seed,
                emax,
                "BF circ/flat e",
                np.exp(-2.475 + 6.0986) / u.sum(),
                "weight ess",
                u.sum() ** 2 / (u @ u),
            )
    if num == 1:
        q = np.load(F + ".npz")["q"]
        l0 = np.concatenate([lp(v) for v in np.array_split(q, 65)])
        T[na:][V[:, 3] > 0] -= 69.184 / 86400
        l, g = [
            np.concatenate([lp(v, k, k) for v in np.array_split(q, 65)]) - l0
            for k in [0, 1]
        ]
        print(
            seed,
            "HJD shift -69.184 s lnBF",
            logsumexp(g) - logsumexp(l),
            "ess",
            np.exp(2 * logsumexp(g) - logsumexp(2 * g)),
        )
        T[na:][V[:, 3] > 0] += 69.184 / 86400
