"""Normalized component likelihoods for nearby detections and survey responses.

Raw posterior samples are on the 2–50 Mj, 100–8000 day log-flat reference.
No normalization factor is estimated from the selected companion sample.
"""
import argparse
from dataclasses import asdict
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from audit import require, write, GROUPS
from gilbert import tables
from gilbert_response import Curve
from model import A1400, BASELINES, Law, P0, SLOPES, Response, log_radius, nuisance, trend
from orbit_integrals import LOG_M, LOG_P, SUMMARY
from physical import data_frames, integrated, population_weight
from velocity_native import posteriors
from volume import N_PER_CELL, PARTS, sample
from volume_power import trials
from volume_joint import components, empty_trials, integral, VOLUME

OUTPUT = HERE / "results"
NOISE = ("synthetic", "residual")
PRIOR = ("standard", "joint", "mass_mix", "ratio_mix")
WIDTH = (0.075, 0.045, 0.12)
FAMILIES = ("period", "radius", "linear")
VARIANTS = tuple(
    (v, Law(key, trend=key, prior="joint" if v == "joint" else "standard"))
    for v in PRIOR
    for key in BASELINES
) + tuple(
    (
        v,
        Law(
            fam,
            fam,
            A1400 if fam == "period" else 2.7,
            width,
            np.inf,
            prior="joint" if v == "joint" else "standard",
        ),
    )
    for v in PRIOR
    for width in WIDTH
    for fam in FAMILIES
)
INDEX = {
    (v, law.name, law.width if law.family != "smooth" else 0.0): k
    for k, (v, law) in enumerate(VARIANTS)
}


def curves():
    params = tables()
    return {v: Curve(params, v) for v in PRIOR if v.endswith("_mix")}


def weights(h, draws, variants=VARIANTS):
    """Average pure component densities over each orbit integration separately."""
    cv = curves()
    out = np.empty((len(variants), *draws.shape[:2]))
    norms = np.stack([integral(h, law) for v, law in variants])
    for start in range(0, len(h), 32):
        sl = slice(start, start + 32)
        star = h[sl, None, None]
        p, e, m = draws[sl].astype(float).transpose(2, 0, 1, 3)
        loga = log_radius(p, star, m)
        coords = {
            k: (
                (2.0 / 3.0) * np.log10(p / P0)
                if k == "period"
                else loga - SLOPES[k] * np.log10(star)
            )
            for k in FAMILIES
        }
        prior = {
            "standard": 1.0,
            "joint": nuisance(
                m.ravel(), np.broadcast_to(star, m.shape).ravel(), e.ravel(), "joint"
            ).reshape(m.shape),
        }
        prior.update({v: c.weight(m, star, e) for v, c in cv.items()})
        for j, (v, law) in enumerate(variants):
            if law.family == "smooth":
                density = trend(p, law.trend)
            else:
                u = (coords[law.family] - np.log10(law.centre / 2.7)) / law.width
                density = np.exp(-0.5 * u * u)
            out[j, sl] = np.mean(prior[v] * density, axis=2) * (LOG_P * LOG_M / norms[j, sl, None])
    require(np.isfinite(out).all() and out.min() > 0.0, "Check posterior weights")
    return out


def schedule(noise, data, variants=VARIANTS):
    """Restore the contribution of each independent survey schedule before averaging."""
    hosts = sample().sort_values(["stratum", "star"]).reset_index(drop=True)
    key = pd.Index(hosts.star)
    np.testing.assert_array_equal(hosts.stratum, np.repeat(np.arange(PARTS), N_PER_CELL))
    x, t = [a[a.noise.eq(noise)].copy() for a in data]
    k = x.block.nunique()
    require(
        k == t.block.nunique() == 3 and len(x) + len(t) == 28 * k * len(hosts), "Missing trials"
    )
    require(key.is_unique and set(x.star) == set(key) == set(t.star), "Schedules changed")
    c = sum(np.bincount(key.get_indexer(d.star), d.control, minlength=len(key)) for d in (x, t))
    z = t[t.selected]
    binary = np.bincount(key.get_indexer(z.star), z.area / z.weight, minlength=len(key)) / (
        k * LOG_P
    )
    z = x[x.selected].copy()
    z["area"] /= z.weight
    r = Response(z, PARTS)
    loc = key.get_indexer(z.star)
    h = hosts.host_msun.to_numpy()
    np.testing.assert_array_equal(h[loc], r.host)
    modifier = {v: q.weight(r.m, r.host, r.e) for v, q in curves().items()}
    values = []
    for v, law in variants:
        w = modifier.get(v, 1.0) * r.weight(law) / integral(h, law)[loc]
        values.append(np.bincount(loc, w, minlength=len(key)) / k)
    # Individual importance estimates may exceed unity. The average for
    # each of the twelve survey cells is the modelled selection probability.
    a = np.column_stack([*values, binary, c / (28 * k)])
    return a.reshape(PARTS, N_PER_CELL, -1)


def check(h, draws, values, rates, x):
    """Recover previous smooth and finite-height likelihoods via normalized mixtures."""
    laws = []
    reconstructed = []
    for v in PRIOR[:2]:
        for key in BASELINES:
            i = INDEX[v, key, 0.0]
            laws.append(VARIANTS[i][1])
            reconstructed.append(values[i])
        for key in FAMILIES:
            j = INDEX[v, key, 0.075]
            i = INDEX[v, "flat", 0.0]
            shape = asdict(VARIANTS[j][1])
            shape["strength"] = 4.0
            laws.append(Law(**shape))
            area = 4.0 * integral(h, VARIANTS[j][1])
            frac = area / (LOG_M * LOG_P + area)
            reconstructed.append(values[i] * (1.0 - frac[:, None]) + values[j] * frac[:, None])
    np.testing.assert_allclose(reconstructed, population_weight(h, draws, laws), rtol=2.0e-10)
    use = [j for j, (v, law) in enumerate(VARIANTS) if v in PRIOR[:2]]
    shapes = [VARIANTS[j][1] for j in use]
    for q, noise in zip(rates, NOISE):
        ref = components((*x, empty_trials(VOLUME)), noise, [0, 1, 2], shapes)
        b = np.column_stack([ref.s.sum(2).T, ref.t.sum(1), ref.b.sum(1)])
        np.testing.assert_allclose(q.mean(1)[:, use + [-2, -1]], b, rtol=2.0e-10, atol=1.0e-14)


def build(path):
    d, n, k = data_frames("survey")
    sid, h, draws, meta = posteriors("survey")
    np.testing.assert_array_equal(d.source_id, sid)
    np.testing.assert_allclose(d.host_msun, h, rtol=1.0e-11)
    metrics = {s: meta[:, :, j] for j, s in enumerate(SUMMARY)}
    w = weights(h, draws)
    factors = np.stack(
        [np.column_stack([ld.T, lt, ln]) for _, (ld, lt, ln) in integrated(metrics, w)]
    )
    print("Integrated", len(sid), "detections,", len(VARIANTS), "dark components", flush=True)
    x = trials(), trials(profile="twins")
    rates = np.stack([schedule(noise, x) for noise in NOISE])
    check(h, draws, w, rates, x)
    require(n.sum() == 339385 and k.sum() == 448, "Wrong denominator")
    require(0.0 <= rates.min() and rates.mean(2).max() < 1.0, "Check response averages")
    print("Verified independent rate and orbit calculations", flush=True)
    path.parent.mkdir(exist_ok=True, parents=True)
    np.savez_compressed(
        path,
        source=sid,
        cell=d.stratum.to_numpy(),
        n=n,
        k=k,
        rate=rates,
        logs=factors,
        names=np.array([str(k) for k in INDEX]),
        noise=NOISE,
    )


def load(path):
    with np.load(path, allow_pickle=False) as z:
        np.testing.assert_array_equal(z["names"], [str(k) for k in INDEX])
        np.testing.assert_array_equal(z["noise"], NOISE)
        q = {k: z[k] for k in ("source", "cell", "n", "k", "rate", "logs")}
    require(q["rate"].shape == (2, 12, 128, 54) and q["logs"].shape == (3, 448, 54), "Changed grid")
    np.testing.assert_array_equal(np.bincount(q["cell"]), q["k"])
    return q


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    args = p.parse_args()
    build(args.cache)
    load(args.cache)
