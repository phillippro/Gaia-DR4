"""Test one alternative velocity per exposure, never counting an exposure twice.

Choose the 148 exposures in the date interval visible in the 2025 plot.
Replace the first 85 A values with their blended Santos counterparts and
refit. Allow a separate zero point for these and optionally a term in B.
Keep the common Zucker time stamp for a given exposure. The times differ
by at most seven minutes for the long-period signal. B is observed at the
same exposure. The B covariate is a noisy proxy, not an exact correction.
"""
import numpy as np
from observations import b, OUT
from lineage import match_releases
from doppler import integrate, draw, SEEDS, PERIODS
from predict import observed, design, scores, pool, projected


def sample(version):
    s, a, other, idx, _ = match_releases()
    t, v = a[:, :2].T.copy()
    x = np.c_[np.ones(len(t)), (t - b.REF_A) / b.YEAR]
    if version != "paired":
        if version not in ("offset", "offset_B"):
            raise ValueError(version)
        m = np.zeros(len(t))
        m[idx] = 1
        v[idx] = s[:, 1]
        x = np.c_[x, m]
        if version == "offset_B":
            x = np.c_[x, m * (other[:, 1] - other[idx, 1].mean()) / 1000]
    return t[1:], v[1:] - v[1:].mean(), x[1:]


def run():
    data = observed()
    X = design(data)
    G = data["group"]
    y = data["empirical"][:, None]
    out = []
    for version in ("paired", "offset", "offset_B"):
        t, v, x = sample(version)
        for P in PERIODS:
            res = []
            values = []
            for seed in SEEDS:
                rv, w, lnz = integrate(t, v, x, P, seed, 17)
                drawset = draw(rv, w, 16384, P + seed)
                rng = np.random.default_rng(5904 + seed + P)
                phase = np.tile(drawset, (2, 1))
                al = projected(
                    phase,
                    rng.uniform(-1, 1, len(phase)),
                    rng.uniform(0, b.TAU, len(phase)),
                    data["bjd_tcb"],
                    data["h"],
                )[0]
                res.append(scores(X, np.eye(len(y)), G, y, np.vstack([al, -al])))
                values.append(
                    (lnz, 1 / (w @ w), np.median(drawset[:, 1]), np.median(drawset[:, 4]))
                )
            table, _, _ = pool(res, G, ["empirical"], dict(P=P))
            lnz, ess, e, k = np.mean(values, axis=0)
            if P == 821:
                start = np.array(values)[:, 0]
            out.append(
                dict(
                    sample=version,
                    n=len(t),
                    period=P,
                    replacements=0 if version == "paired" else 85,
                    median_e=e,
                    median_K=k,
                    mean_RV_ess=ess,
                    lnZ_minus_821=lnz - start.mean(),
                    dlnZ_seed_spread=np.ptp(np.array(values)[:, 0] - start),
                    lnR_AL=table[0]["lnR"],
                    held_AL_log_score=table[0]["sum_log_score"],
                    held_AL_RMS=table[0]["prediction_rms"],
                )
            )
            print(out[-1], flush=True)
    b.write_table(OUT / "replacement.tsv", out)


if __name__ == "__main__":
    run()
