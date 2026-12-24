"""Re-evaluate the same simulated proxy series with four times as many templates.

Hold fixed the seed-31 RV integration and draw fresh orientations. The
simulations and templates use different RV integrations. This checks
sensitivity to the orientation integral, separately from sampling noise.
"""
import numpy as np
from observations import b, OUT, CACHE, read
from predict import PERIODS, design, projected, orbits
from power import noise_models, signal, compare
from injection import Experiment


def evaluate(d, Q, period):
    base = orbits(d, "trend", period, 31, 1)[0]
    n = len(base) // 2
    prior = base[np.r_[:8192, n : n + 8192]] @ Q
    g = np.random.default_rng(626731 + period)
    rv = np.tile(np.load(CACHE / f"rv_trend_{period}_31.npy"), (2, 1))
    shape = projected(
        rv, g.uniform(-1.0, 1.0, len(rv)), g.uniform(0.0, b.TAU, len(rv)), d["bjd_tcb"], d["h"]
    )[0]
    z = shape @ Q
    return prior, np.vstack((z, -z))


def run():
    ex = Experiment()
    d = ex.real
    X = design(d)
    Q = np.linalg.qr(X, mode="complete")[0][:, X.shape[1] :]
    banks = [evaluate(d, Q, p) for p in PERIODS]
    primary = {
        (int(r["truth"]), r["noise"]): r
        for r in read("classification.tsv")
        if r["recovery"] == "pooled" and r["response"] == "proxy"
    }
    rng = np.random.default_rng(41004)
    n = 2048
    noise_models(d, Q, n, rng)  # consume the identical zero-signal experiment
    rows = []
    for truth in PERIODS:
        noises, _ = noise_models(d, Q, n, rng)
        _, proxy, _ = signal(ex, truth, n, rng)
        for noise, z in noises.items():
            visits = (z + proxy) @ Q
            trials = []
            for a, c in zip(*banks):
                la, ea = compare(visits, a)
                lb, eb = compare(visits, c)
                trials.append(((la - lb) * (1 if truth == 821 else -1), np.minimum(ea, eb)))
            (u, eu), (v, ev) = trials
            chk = primary[truth, noise]
            if sum(u > 0) != int(chk["correct"]) or sum(eu < 50) != int(chk["low_ess"]):
                raise ValueError("original classification changed")
            rows.append(
                dict(
                    truth=truth,
                    noise=noise,
                    n=n,
                    small=len(banks[0][0]),
                    large=len(banks[0][1]),
                    primary_correct=sum(u > 0),
                    larger_correct=sum(v > 0),
                    flip=sum((u > 0) != (v > 0)),
                    original_low_ess=sum(eu < 50),
                    larger_low_ess=sum(ev < 50),
                    median_change=np.median(abs(u - v)),
                    large_ess_p05=np.percentile(ev, 5),
                )
            )
            print(rows[-1], flush=True)
    b.write_table(OUT / "classification_convergence.tsv", rows)


if __name__ == "__main__":
    run()
