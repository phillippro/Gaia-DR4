"""Observing design for two finite period intervals under equal class weights.

This forecasts new measurements of A with a fresh instrument offset and
local drift. It does not reuse the CORALIE velocity zero point at later dates.
"""
import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import logsumexp
from observations import OUT, CACHE, b
import rv_design as rv

PLANS = {
    "compact6": [
        "2027-01-01",
        "2027-02-15",
        "2027-12-01",
        "2028-02-15",
        "2028-10-01",
        "2029-03-15",
    ],
    "annual6": [f"{y}-02-15" for y in range(2027, 2033)],
    "staggered6": [
        "2027-01-01",
        "2028-02-15",
        "2029-03-15",
        "2030-01-01",
        "2031-02-15",
        "2032-03-15",
    ],
    "season12": sorted(
        [f"{y}-03-01" for y in range(2027, 2033)]
        + [f"{y}-10-15" for y in range(2027, 2032)]
        + ["2027-01-01"]
    ),
}


def log_density(X, A):
    out = []
    for i in range(0, len(X), 128):
        q = -0.5 * cdist(X[i : i + 128], A, "sqeuclidean")
        out.append(logsumexp(q, axis=1) - np.log(len(A)))
    return np.concatenate(out)


def subspace(jd, degree):
    X = np.vander((jd - jd.mean()) / b.YEAR, degree + 1, increasing=True)
    return np.linalg.qr(X, mode="complete")[0][:, degree + 1 :]


def draw_bands(seed, phase, width=40):
    v = np.load(CACHE / f"rv_trend_0_{seed}.npy")
    rng = np.random.default_rng(seed + 384)
    if phase == "random":
        v[:, 2] = rng.uniform(-0.5, 0.5, len(v))
    return [v[abs(v[:, 0] - p) <= width] for p in (821, 963)]


def run():
    windows = {r["date_utc"]: r for r in rv.candidates(2032)}
    dates = sorted({date for a in PLANS.values() for date in a})
    jd = np.array([windows[d]["jd_utc"] for d in dates])
    b.write_table(
        OUT / "observing_windows.tsv",
        [dict(**windows[d], plans=",".join(k for k, v in PLANS.items() if d in v)) for d in dates],
    )
    rows = []
    for phase in ("coherent", "random"):
        banks = {
            seed: [rv.forecast_rv(a, jd) for a in draw_bands(seed, phase)] for seed in (31, 79)
        }
        for tr, te in ((31, 79), (79, 31)):
            rng = np.random.default_rng(tr + 591)
            n = 1024
            # Matched realizations across schedules within each train/test split.
            test = [a[rng.choice(len(a), n, replace=True)] for a in banks[te]]
            noise = rng.normal(size=(2 * n, len(dates)))
            for tag, plan in PLANS.items():
                I = np.isin(dates, plan)
                for sigma, degree in ((10.0, 1), (20.0, 1), (10.0, 2)):
                    W = subspace(jd[I], degree)
                    y = (np.vstack(test)[:, I] / sigma + noise[:, I]) @ W
                    a, c = [log_density(y, z[:, I] @ W / sigma) for z in banks[tr]]
                    short = a[:n] > c[:n]
                    long = c[n:] > a[n:]
                    rows.append(
                        dict(
                            phase=phase,
                            train_seed=tr,
                            test_seed=te,
                            plan=tag,
                            n_visit=len(plan),
                            first=plan[0],
                            last=plan[-1],
                            noise_mps=sigma,
                            degree=degree,
                            n_per_class=n,
                            train_821=len(banks[tr][0]),
                            train_963=len(banks[tr][1]),
                            accuracy_821=short.mean(),
                            accuracy_963=long.mean(),
                            balanced=(short.mean() + long.mean()) / 2,
                            decisive_correct=np.mean(
                                np.r_[a[:n] - c[:n], c[n:] - a[n:]] > np.log(10)
                            ),
                        )
                    )
            b.write_table(OUT / "future_rv.tsv", rows)
            print(
                phase,
                tr,
                [
                    (r["plan"], round(r["balanced"], 3))
                    for r in rows
                    if r["phase"] == phase
                    and r["train_seed"] == tr
                    and r["degree"] == 1
                    and r["noise_mps"] == 10
                ],
                flush=True,
            )


if __name__ == "__main__":
    run()
