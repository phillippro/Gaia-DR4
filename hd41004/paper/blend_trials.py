"""No planetary displacement. Identical noise realizations across reductions.

Generate AL shifts from separate-star templates with the actual Gaia scan
geometry (blend_null.py). This is a conditional stress test with synthetic
centroids. No assumption is made that Gaia uses either proxy centroid.
"""
import numpy as np
from observations import b, OUT, CACHE, read
from predict import PERIODS, SEEDS, projected, design, observed
from power import noise_models
from scan_bias import designs, acceleration

THRESHOLD = np.log(10.0)
SIZES = ("base", "harmonic3", "separation5")


def template_bank(d, p, seed, *, geometry=False):
    """Oversample small inclinations while retaining the isotropic prior.

    z=1-|cos(i)| is uniform under the prior. The proposal mixes uniform z
    equally with squared uniform z, density .5+.25/sqrt(z). For each draw
    integrate the two opposite sky nodes with equal weight.
    """
    gen = np.random.default_rng(467754 + p + 10 * seed)
    rv = np.load(CACHE / f"rv_trend_{p}_{seed}.npy")
    n = len(rv)
    z = gen.uniform(size=n)
    z[gen.random(n) < 0.5] **= 2
    ci = gen.choice([-1.0, 1.0], size=n) * (1 - z)
    node = gen.uniform(0.0, b.TAU, size=n)
    w = 1 / (0.5 + 0.25 / np.sqrt(z))
    s, _, alpha = projected(rv, ci, node, d["bjd_tcb"], d["h"])
    if geometry:
        return s, w, np.degrees(np.arccos(np.abs(ci))), alpha
    return s, w


def integrate(Y, S, w):
    """Marginal log ratio for each data vector in orthonormal residual coordinates."""
    nu = Y.shape[1]
    if nu % 2:
        raise ValueError("even degrees of freedom expected")
    norm_s = np.einsum("ij,ij->i", S, S)
    result = []
    counts = []
    for start in range(0, len(Y), 64):
        Z = Y[start : start + 64]
        z2 = np.einsum("ij,ij->i", Z, Z)[:, None]
        z = 2 * (Z @ S.T)
        k = z2 + norm_s[None, :]
        if np.any(k <= abs(z)) or not np.all(z2 > 0):
            raise ValueError("degenerate synthetic fit")
        a = w[None, :] * (z2 / (k - z)) ** (nu // 2)
        c = w[None, :] * (z2 / (k + z)) ** (nu // 2)
        total = a.sum(axis=1) + c.sum(axis=1)
        sq = np.einsum("ij,ij->i", a, a) + np.einsum("ij,ij->i", c, c)
        result.append(np.log(total / (2 * len(w))))
        counts.append(total ** 2 / sq)
    return np.concatenate(result), np.concatenate(counts)


def cases(d, n):
    r = read("blend_shifts.tsv")
    np.testing.assert_array_equal([row["transit_id"] for row in r], d["transit_id"])
    bias = {k: np.array([float(row[k]) for row in r]) for k in r[0] if k != "transit_id"}
    X = design(d)
    Q = np.linalg.qr(X, mode="complete")[0][:, X.shape[1] :]
    noise, sigma = noise_models(d, Q, n, np.random.default_rng(567456210))
    result = []
    for typ, e in noise.items():
        for model in ("zero", "central_analytic", "central_empirical", "central_corrected"):
            result.append((typ, model, e + (0 if model == "zero" else bias[model])))
    for model in ("lower_analytic", "upper_analytic", "measured_ac_analytic", "speckle_analytic"):
        result.append(("gaussian", model, noise["gaussian"] + bias[model]))
    return result, sigma


def stats(delta, z):
    return dict(
        n=len(delta),
        choose821=int(sum(delta > 0)),
        prefer821_10=int(sum(delta > THRESHOLD)),
        prefer963_10=int(sum(delta < -THRESHOLD)),
        any_vs_zero_10=int(sum(np.max(z, axis=1) > THRESHOLD)),
        prefer963_vs_both_10=int(sum((delta < -THRESHOLD) & (z[:, 1] > THRESHOLD))),
        p05=float(np.percentile(delta, 5)),
        median=float(np.median(delta)),
        p95=float(np.percentile(delta, 95)),
    )


def run(n=1024):
    d = observed()
    samples, sig = cases(d, n)
    alt = dict(designs(d))
    truth = np.stack([d["gaia"], d["empirical"]])
    Y = np.vstack([truth] + [item[2] for item in samples])
    meta = {(p, s): template_bank(d, p, s) for p in PERIODS for s in SEEDS}
    trials = []
    checks = []
    diagnostic = []
    distributions = []
    criterion = np.log(10)
    for basis in SIZES:
        X = alt[basis]
        G = d["group"]
        Q = np.linalg.qr(X, mode="complete")[0][:, X.shape[1] :]
        z_obs = Y @ Q
        acc = acceleration(X, Y.T, G)[0]
        result = []
        size = []
        for seed in SEEDS:
            pieces = [integrate(z_obs, meta[p, seed][0] @ Q, meta[p, seed][1]) for p in PERIODS]
            z, ess = [np.stack(x, axis=1) for x in zip(*pieces)]
            result.append(z)
            size.append(ess)
            print(basis, seed, np.round(z[:2], 3), flush=True)
        pooled = np.logaddexp(*result) - np.log(2.0)
        pooled_ess = 1 / sum((0.5 * np.exp(zz - pooled)) ** 2 / ee for zz, ee in zip(result, size))
        for key, j in [("released", 0), ("corrected", 1)]:
            diagnostic.append(
                dict(
                    basis=basis,
                    method=key,
                    lnR821=pooled[j, 0],
                    lnR963=pooled[j, 1],
                    delta=pooled[j, 0] - pooled[j, 1],
                    min_ess=min(pooled_ess[j]),
                )
            )
        for j, (noise, model, y) in enumerate(samples):
            ind = slice(2 + j * n, 2 + (j + 1) * n)
            head = dict(basis=basis, noise=noise, centroid=model)
            for seed, z, ess in zip((*SEEDS, "pooled"), (*result, pooled), (*size, pooled_ess)):
                z = z[ind]
                eff = ess[ind].min(axis=1)
                delta = z[:, 0] - z[:, 1]
                checks.append(
                    dict(
                        **head,
                        seed=seed,
                        **stats(delta, z),
                        ess05=float(np.percentile(eff, 5)),
                        low_ess=int(sum(eff < 50)),
                    )
                )
            dbank = np.stack([zz[ind, 0] - zz[ind, 1] for zz in result])
            a = acc[ind]
            trials.append(
                dict(
                    **head,
                    sigma_mas=sig,
                    **stats(delta, z),
                    median_acc=float(np.median(a)),
                    acc05=float(np.percentile(a, 5)),
                    acc95=float(np.percentile(a, 95)),
                    split_disagree_963=int(
                        np.sum((dbank[0] < -criterion) != (dbank[1] < -criterion))
                    ),
                    median_abs_split=float(np.median(abs(dbank[0] - dbank[1]))),
                )
            )
            if noise == "gaussian" and model in (
                "zero",
                "central_analytic",
                "central_empirical",
                "central_corrected",
            ):
                for i in range(n):
                    distributions.append(
                        dict(
                            **head,
                            trial=i,
                            lnR821=z[i, 0],
                            lnR963=z[i, 1],
                            delta=delta[i],
                            acc=a[i],
                            ess=eff[i],
                        )
                    )
                print(
                    model,
                    np.round(np.median(delta), 3),
                    int(sum(delta < -criterion)),
                    "min bank ESS p05",
                    round(float(np.percentile(eff, 5))),
                    flush=True,
                )
        b.write_table(OUT / "blend_trials.tsv", trials)
        b.write_table(OUT / "blend_trials_checks.tsv", checks)
        b.write_table(OUT / "blend_data_check.tsv", diagnostic)
        b.write_table(OUT / "blend_distributions.tsv", distributions)


if __name__ == "__main__":
    run()
