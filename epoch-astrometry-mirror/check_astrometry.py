"""Diagnostic hold-out and injection tests on two bundled public DR4 extracts."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

import astrometry as a

BASE = Path(__file__).resolve().parent / "pilot_801032"
FAINT = 4655596290893910272
NSS = 4655804854508423296


def sample(sid):
    path = BASE / (
        "sample_epoch_astrometry.parquet"
        if sid == FAINT
        else f"sample_nss_{sid}.parquet"
    )
    return pq.read_table(path, columns=a.COLS, filters=[("source_id", "=", sid)])


def mini(d):
    keys = (
        "n",
        "af",
        "span_d",
        "down",
        "removed",
        "five",
        "error",
        "wrms",
        "raw_wrms",
        "warnings",
    )
    z = {k: d[k] for k in keys}
    if d["orbit"]:
        z.update(d["orbit"])
        z["wrms_5p"] = d["wrms"]
        z["wrms_orbit"] = z.pop("wrms")
        z["peak_projected_d"] = d["projected_peaks"][0]["period_d"]
        z["peak_scalar_d"] = d["scalar_peaks"][0]["period_d"]
    return z


def holdout(table):
    cfg = a.settings({})
    return a.predictive_check(a.collapse(table, cfg), cfg)


def injection(table):
    """Simulated signal and noise, real DR4 sampling, scan angles and errors."""
    s = a.collapse(table, a.settings({}))
    period, e, phase = 223.4, 0.35, 0.9
    # Construct the orbit in its plane, then rotate and project using a separate solver.
    from scipy.optimize import brentq

    M = phase + a.TAU * s.time / period
    E = np.array([brentq(lambda x: x - e * np.sin(x) - m, m - 1, m + 1) for m in M])
    amp = 1.6
    node, inc, peri = np.radians([110.0, 62.0, 32.0])
    X = amp * (np.cos(E) - e)
    Y = amp * np.sqrt(1 - e * e) * np.sin(E)
    u, v = (
        X * np.cos(peri) - Y * np.sin(peri),
        (X * np.sin(peri) + Y * np.cos(peri)) * np.cos(inc),
    )
    north = u * np.cos(node) - v * np.sin(node)
    east = u * np.sin(node) + v * np.cos(node)
    noise = np.random.default_rng(20261222).normal(0, s.sig)
    signal = s.design() @ [0.1, -0.5, 2.0, 7.0, -1.0] + east * s.east + north * s.north
    y = signal + noise
    contaminated = y.copy()
    contaminated[[4, 17, 36]] += [7.0, -8.0, 9.0]
    configs = [
        ("clean", y, {}),
        ("no_robust_outliers", contaminated, {"method": "none"}),
        ("huber_outliers", contaminated, {}),
        ("clip_outliers", contaminated, {"method": "clip", "threshold": 4}),
    ]
    out = dict(injected=dict(P=period, e=e, a=amp, i=62.0, seed=20261222))
    for label, obs, settings in configs:
        d = a.analyze(replace(s, y=obs), a.settings(settings))
        k = d["orbit"]
        out[label] = dict(
            P=k["period_d"],
            e=k["ecc"],
            a=k["a_mas"],
            i=k["i_deg"],
            down=d["down"],
            removed=d["removed"],
        )
    return out


def main():
    faint = sample(FAINT)
    nss = sample(NSS)
    return dict(
        real={
            str(sid): dict(all_data=mini(a.run(t)), chronological=holdout(t))
            for sid, t in [(FAINT, faint), (NSS, nss)]
        },
        simulation=injection(faint),
    )


if __name__ == "__main__":
    print(json.dumps(main(), ensure_ascii=False, indent=2, allow_nan=False))
