"""Measure period mistakes in synthetic pairs with a moving primary.

Test a different question from power.py. That script uses signal responses
on the observed images. Here both the shift of the baseline and the response
to the orbit are computed on synthetic images at the observed geometries.
Only the chosen positions of A are shifted. No velocities are simulated.
"""
import numpy as np
from observations import b, OUT, CACHE, read
from predict import PERIODS, observed, projected, design
from scan_bias import designs
from reduce import Q, transits
from gaia_fit import rms
from power import noise_models
from blend_null import make_shifts
from blend_trials import SIZES, THRESHOLD, template_bank, integrate

METHODS = ("analytic", "empirical", "corrected")
TRIALS = 1024
STEP = 0.4


def injections(d, p, n):
    """Use RV elements independent of the recovery bank."""
    rng = np.random.default_rng(9244000 + p)
    table = np.load(CACHE / f"rv_trend_{p}_79.npy")
    rv = table[rng.choice(len(table), n, replace=False)]
    c = rng.uniform(-1.0, 1.0, size=n)
    node = rng.uniform(0.0, b.TAU, size=n)
    return projected(rv, c, node, d["bjd_tcb"], d["h"])


def simulated_cases(d, n=TRIALS):
    w = dict(np.load(CACHE / "windows.npz"))
    templates = dict(np.load(CACHE / "templates.npz"))
    np.testing.assert_array_equal(transits(w), d["transit_id"])
    which = [np.flatnonzero(w["tid"] == t) for t in d["transit_id"]]
    idx = np.empty(len(w["tid"]), dtype=int)
    for i, j in enumerate(which):
        idx[j] = i

    def shifts(al, ac):
        u = make_shifts(w, templates, Q, move_A=np.stack([al, ac]), per_detector=True)
        return np.stack([u[k] for k in METHODS])

    def medians(v):
        return np.stack([np.median(v[..., j], axis=-1) for j in which], axis=-1)

    z = np.zeros_like(idx, dtype=float)
    h = z + STEP
    base = shifts(z, z)
    old = read("blend_shifts.tsv")
    np.testing.assert_array_equal([r["transit_id"] for r in old], d["transit_id"])
    for m, v in zip(METHODS, medians(base)):
        np.testing.assert_allclose(v, [float(r["central_" + m]) for r in old], rtol=0, atol=5e-9)
    j0 = (shifts(h, z) - shifts(-h, z)) / (2 * STEP)
    j1 = (shifts(z, h) - shifts(z, -h)) / (2 * STEP)
    print("derivatives calculated", flush=True)
    checks, predictions = [], {}
    for p in PERIODS:
        al, ac, alpha = injections(d, p, n)
        # A trial has one displacement per transit, as in the recovery model.
        # Each CCD has its own baseline and response. Take the median last.
        vals = base[:, None, :] + j0[:, None, :] * al[:, idx] + j1[:, None, :] * ac[:, idx]
        preds = medians(vals)
        order = np.argsort(alpha)
        for k in order[np.rint(np.linspace(0, n - 1, 12)).astype(int)]:
            exact = medians(shifts(al[k, idx], ac[k, idx]))
            for m, a, v in zip(METHODS, exact, preds):
                checks.append(
                    dict(
                        truth=p,
                        trial=k,
                        centroid=m,
                        alpha=alpha[k],
                        max_al=max(abs(al[k])),
                        max_ac=max(abs(ac[k])),
                        rms_linear_error=rms(v[k] - a),
                        max_error=max(abs(v[k] - a)),
                    )
                )
            print(
                "direct",
                p,
                k,
                "alpha",
                round(alpha[k], 3),
                "max RMS",
                round(max(r["rms_linear_error"] for r in checks[-len(METHODS) :]), 6),
                flush=True,
            )
        predictions[p] = dict(ideal=al, **dict(zip(METHODS, preds)))
        np.savez(CACHE / f"blend_signals_{p}.npz", **predictions[p], alpha=alpha)
    b.write_table(OUT / "blend_signal_check.tsv", checks)
    return predictions


def metrics(delta, truth):
    s = delta if truth == 821 else -delta
    return dict(
        correct=int(sum(s > 0)),
        correct10=int(sum(s > THRESHOLD)),
        wrong10=int(sum(s < -THRESHOLD)),
        median_delta=np.median(delta),
    )


def evaluate(d, cases):
    y0 = np.linalg.qr(design(d), mode="complete")[0][:, design(d).shape[1] :]
    n = len(cases[821]["ideal"])
    noise, sigma = noise_models(d, y0, n, np.random.default_rng(9244999))
    # Noise is shared between both truth periods and all reductions.
    labels = [(p, k) for p in PERIODS for k in ("ideal", *METHODS)]
    data = np.vstack([cases[p][k] + noise["gaussian"] for p, k in labels])
    banks = {p: template_bank(d, p, 31) for p in PERIODS}
    rows, scores = [], []
    for basis in SIZES:
        X = dict(designs(d))[basis]
        U = np.linalg.qr(X, mode="complete")[0][:, X.shape[1] :]
        y = data @ U
        z, ess = [], []
        for p in PERIODS:
            s, w = banks[p]
            if len(w) % 2:
                raise ValueError("two halves required")
            halves = [integrate(y, v, g) for v, g in zip(np.split(s @ U, 2), np.split(w, 2))]
            z1, z2 = halves[0][0], halves[1][0]
            pooled = np.logaddexp(z1, z2) - np.log(2.0)
            pooled_ess = 1 / sum((0.5 * np.exp(r - pooled)) ** 2 / e for r, e in halves)
            z.append(np.column_stack([z1, z2, pooled]))
            ess.append(pooled_ess)
            print("scored", basis, p, flush=True)
        delta = z[0] - z[1]
        for j, (p, m) in enumerate(labels):
            ix = slice(j * n, (j + 1) * n)
            e = np.minimum(*ess)[ix]
            a, c, t = delta[ix].T
            sign = 1 if p == 821 else -1
            info = dict(basis=basis, centroid=m, truth=p)
            entries = [metrics(v, p) for v in (a, c, t)]
            rows.append(
                dict(
                    **info,
                    n=n,
                    sigma_mas=sigma,
                    **entries[2],
                    wrong10_first=entries[0]["wrong10"],
                    wrong10_second=entries[1]["wrong10"],
                    disagreement_wrong10=sum((a * sign < -THRESHOLD) != (c * sign < -THRESHOLD)),
                    ess05=np.percentile(e, 5),
                    low_ess=sum(e < 50),
                )
            )
            scores.extend(
                dict(
                    **info,
                    trial=i,
                    lnR821=l,
                    lnR963=r,
                    delta=v,
                    delta_first=f,
                    delta_second=s,
                    ess=h,
                )
                for i, (l, r, v, f, s, h) in enumerate(zip(z[0][ix, 2], z[1][ix, 2], t, a, c, e))
            )
        print(
            basis,
            [(x["centroid"], x["truth"], x["correct"], x["wrong10"]) for x in rows[-len(labels) :]],
            flush=True,
        )
    b.write_table(OUT / "blend_signal.tsv", rows)
    b.write_table(OUT / "blend_signal_scores.tsv", scores)


if __name__ == "__main__":
    d = observed()
    evaluate(d, simulated_cases(d))
