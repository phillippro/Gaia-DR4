"""Independent check with posterior predictive mixtures, not a fit to new data.

One completely unknown zero point is removed with an orthogonal transform.
The predictive likelihood sums the full set of 19,200 thinned draws per fit.
Future datasets are generated from the corresponding empirical mixtures.
"""
from forecast import load, reflex, NOISE, noise, designs, SEED, records, save, q
import numpy as np
from scipy.linalg import helmert
from scipy.special import logsumexp, expit


def simulate_campaign(t, d, R, idx, noise_model, n=2048):
    V = noise(t[idx], NOISE[noise_model])
    U = helmert(len(idx))
    white = np.linalg.solve(np.linalg.cholesky(U @ V @ U.T), U)
    # Compare to generalized least squares with an improper flat offset.
    inv = np.linalg.inv(V)
    s = inv.sum(1)
    np.testing.assert_allclose(
        white.T @ white, inv - np.outer(s, s) / s.sum(), atol=2.0e-12, rtol=0
    )
    assert np.max(abs(white @ np.ones(len(idx)))) < 1.0e-12
    model = {k: R[k][:, idx] @ white.T for k in d}
    params = {
        k: np.stack(
            [
                (d[k]["t_pass"] - 2461676.0) * 24.0,
                d[k]["mutual"],
                d[k]["libration"],
                d[k]["e_b"],
                d[k]["m_C"],
                d[k]["P_C"],
            ],
            axis=1,
        )
        for k in d
    }
    z2 = {k: np.einsum("ij,ij->i", z, z) * 0.5 for k, z in model.items()}
    rng = np.random.default_rng(SEED)
    results = {}
    # Equal design weights for H and L, unrelated to odds of either fit.
    confidence = []
    for k in "HL":
        # Stratify by periastron time to stabilize the law-of-total-variance check.
        order = np.argsort(params[k][:, 0])
        sel = order[((np.arange(n) + rng.random(n)) * len(order) / n).astype(int)]
        rng.shuffle(sel)
        X = model[k][sel] + rng.standard_normal((n, len(idx) - 1))
        avgs = []
        variances = []
        counts = []
        probs = []
        for a in range(0, n, 64):
            logits = {key: X[a : a + 64] @ model[key].T - z2[key] for key in "HL"}
            odds = logsumexp(logits["H"], axis=1) - logsumexp(logits["L"], axis=1)
            # Expected accuracy from conditional success, lower variance than classifying individual draws.
            confidence.extend(expit(abs(odds)))
            probs.extend(expit(odds))
            L = logits[k]
            L -= L.max(axis=1, keepdims=True)
            np.exp(L, out=L)
            L /= L.sum(axis=1, keepdims=True)
            counts.extend(1.0 / np.einsum("ij,ij->i", L, L))
            p = L @ params[k]
            variances.extend(L @ (params[k] ** 2) - p * p)
            avgs.extend(p)
        means = np.asarray(avgs)
        v = np.asarray(variances)
        r = dict(
            draws=n,
            effective_weight_count=q(counts),
            KL_probability=q(means[:, 2]),
            median_error_hr=float(np.sqrt(np.median(v[:, 0]))),
            model_H_prob=q(probs),
        )
        for j, u in enumerate(["T_hr", "tilt_deg", "KL", "e_b", "mass_C", "period_C_yr"]):
            var = params[k][:, j].var()
            gain = means[:, j].var()
            r[u] = dict(
                prior_sd=np.sqrt(var),
                expected_posterior_rms=np.sqrt(v[:, j].mean()),
                sd_of_posterior_mean=np.sqrt(gain),
                variance_gain=gain / var,
                variance_check=(v[:, j].mean() + gain) / var,
            )
        print(k, "total variance ratio", round(r["T_hr"]["variance_check"], 5), flush=True)
        assert 0.95 < r["T_hr"]["variance_check"] < 1.05
        results[k] = r
        print(
            k,
            "T prior",
            r["T_hr"]["prior_sd"],
            "forecast",
            r["T_hr"]["expected_posterior_rms"],
            "KL probability 16/50/84",
            r["KL_probability"][1:4],
            "neff",
            r["effective_weight_count"][2],
            flush=True,
        )
    results["equal_weight_HL_accuracy"] = float(np.mean(confidence))
    results["accuracy_mcse"] = float(np.std(confidence) / np.sqrt(len(confidence)))
    print("H vs L", results["equal_weight_HL_accuracy"], flush=True)
    return results


def main():
    rows = records("visits.csv")
    names = [r["utc"] for r in rows]
    t = np.array([float(r["bjd_tdb"]) for r in rows])
    design = designs(names)
    d = {k: load(k) for k in "HL"}
    R = {k: reflex(d[k], "b", t) + reflex(d[k], "C", t) for k in "HL"}
    out = {}
    for label, n in [("preferred4", 4096), ("two_flanks", 2048), ("five_plus_passage", 4096)]:
        print(label, flush=True)
        out[label] = simulate_campaign(t, d, R, design[label], "base", n)
    save("simulations.json", out)


if __name__ == "__main__":
    main()
