"""Test two pre-existing detection cutoffs on independent simulated noise draws.

Run python3 blind.py [path/to/companion-data]. This script reuses the release
search implementation with a fresh seed. It creates no observational data.
"""
import csv
import os
import sys
from pathlib import Path

for name in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMBA_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[name] = "1"
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
DATA = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) > 1
    else ROOT.parent / "companion-data"
)
os.chdir(DATA)
sys.path.insert(0, str(DATA))
import numpy as np
from fors_orbit import Projected
from indi_follow import visits
from indi_complete import Correlated
from indi_model import physical
from satellite import circle, Scan, HOSTS, reflex
from indi_power import inject_wave, winners
from inventory import read

SEED = 82615207
N = 4096
B = 64
MASS = np.array([0.75, 1.0, 2.0])
PERIOD = [100.0, 169.0]


def interval(k):
    z = 1.959963984540054
    p = k / N
    mid = p + 0.5 * z * z / N
    err = z * np.sqrt(p * (1 - p) / N + 0.25 * z * z / (N * N))
    return (mid - err) / (1 + z * z / N), (mid + err) / (1 + z * z / N)


def calibration(m, alt):
    # Terms added in the ordinary per-measurement error units. Match exactly
    # the season model already used in the released mass-limit stress test.
    inst = m.n.instrument.to_numpy()
    year = np.floor(m.n.year.to_numpy()).astype(int)
    naco = np.char.startswith(inst.astype(str), "NACO")
    rho = m.n.rho.to_numpy() * 1000.0
    extra = inst == "NACO new"
    zero = np.zeros(len(inst))
    cols = [np.r_[1.5 * extra, zero]]
    for y in sorted(set(year[naco])):
        a = rho * naco * (year == y)
        cols.extend([np.r_[0.001 * a, zero], np.r_[zero, np.deg2rad(0.05) * a]])
    J = np.array(cols).T / m.sigma[m.ng :, None]
    W = alt.transform
    I = np.eye(len(W))
    np.testing.assert_allclose(W @ (I + J @ J.T) @ W.T, I, atol=1.0e-9)
    return J


def main():
    extra = visits()
    optical = [r for r in read("results/fors_epochs.csv") if r["accepted"] == "True"]
    m = Projected(extra, optical)
    alt = Correlated(extra, optical)
    J = calibration(m, alt)
    grid = np.array([float(a["period"]) for a in read("results/indi_split_grid.csv")])
    assert len(grid) == 4432 and N % B == 0
    kinds = [
        "grouped",
        "gaussian",
        "extra season errors, ignored",
        "extra season errors, included in the fit",
    ]
    fits = [m.fit(), alt.fit()]
    scans = [Scan(q, f, periods=grid) for q, f in zip([m, alt], fits)]
    assert np.isclose(scans[0].span, scans[1].span)
    curves = [s.bank.reshape(-1, len(m.y)) for s in scans]
    base = physical(fits[0].p)
    data = [r for r in read("results/fors_search.csv") if r["lo"] == "10"]
    cuts = {r["noise"]: float(r["threshold"]) for r in data}
    assert len(cuts) == 2 and cuts["gaussian"] > cuts["wild"]
    for r in data:
        i = HOSTS.index(r["host"])
        np.testing.assert_allclose(np.max(scans[0].scores[i]), float(r["gain"]), rtol=1.0e-5)
    size = (len(kinds), len(HOSTS), len(PERIOD), len(MASS), N)
    scores = np.empty(size)
    ix = np.empty(size, int)
    nulls = np.empty((len(kinds), N))
    rng = np.random.default_rng(SEED)

    def project(q, v):
        return (curves[q] @ np.ascontiguousarray(v, dtype=np.float32)).reshape(-1, 4, B)

    for start in range(0, N, B):
        section = slice(start, start + B)
        angles = circle(*rng.uniform(0, 2 * np.pi, (2, B)), rng.uniform(-1, 1, B))
        dt = rng.uniform(-0.5, 0.5, (len(m.n), B)) * m.n.width_d.to_numpy()[:, None]
        off = np.vstack([np.zeros((m.ng, B)), dt, dt])
        # The same latent orbits, Gaussian realizations and extra calibration
        # shifts enter both covariance treatments.
        g = scans[0].noise(rng, B, "gaussian")
        g[m.empty] = 0.0
        w = scans[0].noise(rng, B, "wild")
        c = g.copy()
        c[m.ng :] += J @ rng.standard_normal((J.shape[1], B))
        a = c.copy()
        a[m.ng :] = alt.transform @ c[m.ng :]
        noises = [project(q, v) for q, v in zip([0, 0, 0, 1], [w, g, c, a])]
        for k, noise in enumerate(noises):
            nulls[k, section] = np.max((noise ** 2).sum(axis=1), axis=0)
        for h, host in enumerate(HOSTS):
            for j, p in enumerate(PERIOD):
                amp = reflex(p, MASS, base["mass_" + host], base["parallax"]).astype(np.float32)
                units = [
                    project(q, inject_wave(mm, host, p, angles, off))
                    for q, mm in enumerate((m, alt))
                ]
                for k, noise in enumerate(noises):
                    sig = units[int(k == 3)]
                    val, idx = winners(noise, sig, amp)
                    scores[k, h, j, :, section] = val
                    ix[k, h, j, :, section] = idx
                    if not start:
                        for i in range(len(MASS)):
                            test = ((noise[:, :, 0] + sig[:, :, 0] * amp[i]) ** 2).sum(axis=1)
                            np.testing.assert_allclose(test.max(), val[i, 0], rtol=2.0e-5)
                            np.testing.assert_allclose(test[idx[i, 0]], test.max(), rtol=2.0e-5)
        if start % (8 * B) == 0:
            print(start + B, "of", N, flush=True)
    rows = []
    for k, kind in enumerate(kinds):
        for rule, threshold in cuts.items():
            fp = int((nulls[k] > threshold).sum())
            low, high = interval(fp)
            print(kind, rule, "false alarms", fp, "of", N)
            for h, host in enumerate(HOSTS):
                for j, p in enumerate(PERIOD):
                    for i, mass in enumerate(MASS):
                        v = scores[k, h, j, i]
                        idx = ix[k, h, j, i]
                        ok = v > threshold
                        yes = (idx // len(grid)) == h
                        close = abs(1 / grid[idx % len(grid)] - 1 / p) <= 0.5 / scans[0].span
                        hits = int((ok & yes & close).sum())
                        wrong = int((ok & ~yes).sum())
                        alias = int((ok & yes & ~close).sum())
                        assert int(ok.sum()) == hits + wrong + alias
                        lo, hi = interval(hits)
                        rows.append(
                            dict(
                                noise=kind,
                                rule=rule,
                                threshold=threshold,
                                seed=SEED,
                                trials=N,
                                false_alarms=fp,
                                fp_rate=fp / N,
                                fp_low95=low,
                                fp_high95=high,
                                host=host,
                                period_d=p,
                                mass_mj=mass,
                                recovered=hits,
                                recovery=hits / N,
                                lo95=lo,
                                hi95=hi,
                                wrong_host=wrong,
                                alias=alias,
                                below=N - int(ok.sum()),
                            )
                        )
    assert len(rows) == 96
    with (ROOT / "blind_trials.csv").open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


if __name__ == "__main__":
    main()
