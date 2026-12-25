"""Adapt ../../epsilon-indi/inject_satellite.py for variable imaging time widths."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from numba import njit
from scipy.stats import binomtest

from indi import data
from indi_model import Model, physical
from satellite import EPOCH, HOSTS, YEAR, Scan, circle, reflex, stability

FULL = (1.2, 3.0, 5.0, 10.0, 20.0, 30.0, 60.0, 100.0, 150.0, 180.0, 200.0)
MASSES = np.array(
    [0.01, 0.1, 0.3, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 13.0]
)


@njit
def winners(noise, unit, amplitudes):
    """Maximize ||noise + alpha*signal||² over every host and frequency.

    Evaluate the quadratic exactly, reusing both projections across masses.
    Arrays are (host-frequency, coefficient, trial), kept in that memory order.
    """
    trials = unit.shape[2]
    best = np.full((len(amplitudes), trials), -1.0, dtype=np.float32)
    index = np.zeros((len(amplitudes), trials), dtype=np.int32)
    aa, ab, bb = (
        np.empty(trials, np.float32),
        np.empty(trials, np.float32),
        np.empty(trials, np.float32),
    )
    for i in range(len(unit)):
        for j in range(trials):
            aa[j] = ab[j] = bb[j] = 0.0
        for k in range(4):
            for j in range(trials):
                a = noise[i, k, j]
                b = unit[i, k, j]
                aa[j] += a * a
                ab[j] += a * b
                bb[j] += b * b
        for k in range(len(amplitudes)):
            alpha = amplitudes[k]
            for j in range(trials):
                score = aa[j] + alpha * (ab[j] + ab[j] + alpha * bb[j])
                if score > best[k, j]:
                    best[k, j], index[k, j] = score, i
    return best, index


def inject_wave(m, host, period, geometry, offset):
    """Unit-amplitude truth at latent NACO times, including the Bb - Ba sign."""
    t = (m.year - EPOCH)[:, None] * YEAR
    phase = 2 * np.pi / period * (t + offset)
    c, s = np.cos(phase), np.sin(phase)
    east = c * geometry[0] + s * geometry[1]
    north = c * geometry[2] + s * geometry[3]
    y = m.u[:, None] * east + m.v[:, None] * north
    y[: m.ng] *= (m.g.host.to_numpy() == host)[:, None]
    if host == "Ba":
        y[m.ng :] *= -1
    return m.whiten(y)


def injections(scan, info, out, trials, seed, key, periods):
    m = scan.model
    rng = np.random.default_rng(seed)
    binary = info["null"]
    kinds = ("wild", "gaussian")
    nfreq = len(scan.period)
    # Accumulate detected, recovered, wrong host, alias. Common random numbers
    # across masses, periods and hosts make comparisons within a curve paired.
    stats = np.zeros((2, 2, len(periods), len(MASSES), 4), dtype=int)
    matrix = scan.bank.reshape(-1, len(m.year))

    def project(x):
        return (matrix @ np.ascontiguousarray(x, dtype=np.float32)).reshape(-1, 4, x.shape[1])

    for start in range(0, trials, 64):
        n = min(trials - start, 64)
        angles = circle(*rng.uniform(0, 2 * np.pi, (2, n)), rng.uniform(-1, 1, n))
        dt = rng.uniform(-0.5, 0.5, (len(m.n), n)) * m.n.width_d.to_numpy()[:, None]
        offset = np.vstack((np.zeros((m.ng, n)), dt, dt))
        base = [project(scan.noise(rng, n, k)) for k in kinds]
        for h, host in enumerate(HOSTS):
            for j, period in enumerate(periods):
                a = reflex(period, MASSES, binary["mass_" + host], binary["parallax"])
                unit = project(inject_wave(m, host, period, angles, offset))
                for b, kind in enumerate(kinds):
                    score, idx = winners(base[b], unit, a.astype(np.float32))
                    detect = score > info[kind]["threshold_99"]
                    correct = idx // nfreq == h
                    nearby = abs(1 / scan.period[idx % nfreq] - 1 / period) <= 0.5 / scan.span
                    masks = (
                        detect,
                        detect & correct & nearby,
                        detect & ~correct,
                        detect & correct & ~nearby,
                    )
                    for k, flag in enumerate(masks):
                        stats[b, h, j, :, k] += flag.sum(axis=1)
        print("Injection trials per cell", start + n, "of", trials, flush=True)

    rows = []
    for b, kind in enumerate(kinds):
        for h, host in enumerate(HOSTS):
            for j, period in enumerate(periods):
                for k, mass in enumerate(MASSES):
                    hit, ok, wrong, alias = stats[b, h, j, k]
                    ci = binomtest(int(ok), trials).proportion_ci(method="wilson")
                    rows.append(
                        dict(
                            noise=kind,
                            host=host,
                            period_d=period,
                            mass_mj=mass,
                            alpha_mas=reflex(
                                period, mass, binary["mass_" + host], binary["parallax"]
                            ),
                            trials=trials,
                            detections=hit,
                            recovered=ok,
                            wrong_host=wrong,
                            alias=alias,
                            recovery=ok / trials,
                            low95=ci.low,
                            high95=ci.high,
                            within_HW99=period <= info["stability"][host]["period_d"],
                            seed=seed,
                        )
                    )
    recovery = pd.DataFrame(rows)
    recovery.to_csv(out / (key + "_recovery.csv"), index=False)
    # Quote grid crossings, without assuming a continuous or monotone curve.
    # Require that every higher tested mass reaches the same completeness.
    limits = []
    for (kind, host, p), group in recovery.groupby(["noise", "host", "period_d"]):
        floor = group.recovery.iloc[::-1].cummin().iloc[::-1]
        limits.append(
            dict(
                noise=kind,
                host=host,
                period_d=p,
                within_HW99=group.within_HW99.iloc[0],
                m50_mj=group.loc[floor >= 0.50, "mass_mj"].min(),
                m90_mj=group.loc[floor >= 0.90, "mass_mj"].min(),
                at_1mj=group.loc[group.mass_mj == 1, "recovery"].item(),
                at_13mj=group.recovery.iloc[-1],
            )
        )
    pd.DataFrame(limits).to_csv(out / (key + "_limits.csv"), index=False)


def run(ninj=1024):
    epoch = pd.read_csv("results/indi_epochs.csv")
    base = json.loads(Path("results/indi_null.json").read_text())
    obs = []
    for key, keep in [("earlier", []), ("added", None)]:
        m = Model(*data(epoch, only=keep))
        f = m.fit()
        b = physical(f.p)
        span = np.ptp(m.year) * YEAR
        period = 1.0 / np.linspace(
            1 / 180.0, 1 / 10.0, int(np.ceil(6 * span * (0.1 - 1 / 180.0))) + 1
        )
        rng = np.random.default_rng(147155)
        s = Scan(m, f, periods=period)
        conf = dict(null=b, stability={h: stability(b, h) for h in HOSTS})
        for kind in ["wild", "gaussian"]:
            conf[kind], _ = s.calibrate(rng, 4095, kind)
            for i, h in enumerate(HOSTS):
                j = np.argmax(s.scores[i])
                obs.append(
                    dict(
                        dataset=key,
                        noise=kind,
                        host=h,
                        day=s.period[j],
                        score=s.scores[i, j],
                        fap=conf[kind][h]["both_hosts_fap"],
                        threshold=conf[kind]["threshold_99"],
                        nfreq=len(period),
                    )
                )
        pd.DataFrame(obs).to_csv("results/indi_10_180.csv", index=False)
        injections(
            s,
            conf,
            Path("results"),
            ninj,
            23551,
            "indi_10_180_" + key,
            (20.0, 30.0, 60.0, 100.0, 150.0, 180.0),
        )
    s = Scan(m, f, oversample=5)
    assert len(s.period) == base["grid_points"]
    conf.update({k: base[k] for k in ["wild", "gaussian"]})
    injections(s, conf, Path("results"), ninj, 23551, "indi", FULL)


if __name__ == "__main__":
    run()
