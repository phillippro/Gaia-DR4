"""Illustrative interacting-system test from the existing fitted osculating state.
Uses REBOUND 4.6.0 and the stellar/inner-planet relativistic correction.
There is no refit to the historical RVs. Effects at this level are indicative.
"""
import numpy as np
import rebound
from scipy.linalg import helmert
from forecast import records, load, reflex, noise, NOISE, designs, SEED, q, save, AUV
from orbits import simulate, add_pn
from secular import JD, take
from kozai import CHAINS, PER_CHAIN


def velocities(d, t, angle=None):
    if angle is not None:
        d = dict(d, node_b=np.atleast_1d(angle))
    sim = simulate(d)
    add_pn(sim)
    out = []
    for dt in (t - JD) / 365.25:
        sim.integrate(dt, exact_finish_time=1)
        out.append(sim.particles[0].vz * AUV)
    return np.array(out)


def rmsnr(delta, W):
    return np.sqrt(np.sum((delta @ W.T) ** 2, axis=1))


def run(k, t):
    d = load(k)
    rng = np.random.default_rng(SEED)
    idx = np.concatenate(
        [PER_CHAIN * i + rng.choice(PER_CHAIN, 40, replace=False) for i in range(CHAINS)]
    )
    sample = take(d, idx)
    rot = rng.uniform(0.0, 360.0, len(idx))
    ref = reflex(sample, "b", t) + reflex(sample, "C", t)
    trial = dict(sample, node_b=rot)
    np.testing.assert_array_equal(ref, reflex(trial, "b", t) + reflex(trial, "C", t))
    v = np.array([velocities(take(sample, i), t) for i in range(len(idx))])
    vinv = np.array([velocities(take(sample, i), t, o) for i, o in enumerate(rot)])
    N = noise(t, NOISE["base"])
    h = helmert(len(t))
    W = np.linalg.solve(np.linalg.cholesky(h @ N @ h.T), h)
    assert np.max(abs(W.sum(1))) < 1.0e-12
    res = dict(n=len(idx), fitted_libration_count=int(sum(sample["libration"])))
    for key, delta in [
        ("direct_minus_kepler", v - ref),
        ("direct_minus_random_node_direct", v - vinv),
    ]:
        z = rmsnr(delta, W)
        res[key] = dict(
            range_difference_mps=q(np.ptp(delta, axis=1)), snr=q(z), max_snr=float(z.max())
        )
        print(k, key, "peak to peak m/s", res[key]["range_difference_mps"], "SNR", q(z), flush=True)
    return res


if __name__ == "__main__":
    rows = records("visits.csv")
    idx = designs([r["utc"] for r in rows])["preferred4"]
    t = np.array([float(rows[i]["bjd_tdb"]) for i in idx])
    save(
        "interaction.json",
        dict(
            version=rebound.__version__,
            epoch=JD,
            seed=SEED,
            jds=t.tolist(),
            H=run("H", t),
            L=run("L", t),
        ),
    )
