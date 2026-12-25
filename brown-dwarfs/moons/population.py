"""Coarse sensitivity in the larger sample, conditional on host mass and noise."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from catalog import table
from physical import coefficients, injections, wilson
from search import orientations, reflex
from survey import NOISE, SEED, draw, model

MASS = np.array([0.1, 1.0, 2.0, 3.0, 3.91, 5.0, 8.0, 10.0, 13.0])
DAYS = np.array([30.0, 100.0, 250.0, 300.0])
COUNT = 256


def single(t, s, group, n, thresholds, cache):
    key = hashlib.sha256()
    for file in ("population.py", "physical.py", "epochs.py", "survey.py", "search.py"):
        key.update(Path(__file__).with_name(file).read_bytes())
    for obj in [s.t, s.sigma, s.freq, s.x, s.data.y, group[1]]:
        key.update(np.ascontiguousarray(obj).tobytes())
    sid = t.source_id
    meta = (
        n,
        sid,
        t.name,
        t.tier,
        t.mass_for_sim_mj,
        t.parallax_mas,
        group[0],
        group[2],
        thresholds,
    )
    key.update(repr(meta).encode())
    path = cache / (sid + "-" + key.hexdigest()[:16] + ".csv")
    if path.exists():
        return pd.read_csv(path, dtype={"source_id": str}, float_precision="round_trip")
    designs = orientations(np.random.default_rng([SEED, 173, int(sid)]), n)
    cap_mass = min(13.0, 0.3 * t.mass_for_sim_mj)
    cap = coefficients(s), reflex(s.period, cap_mass, t.mass_for_sim_mj, t.parallax_mas)
    # Additional check of the peak in the M8.5 companion.
    period = np.sort(np.r_[DAYS, 32.004987]) if sid == "5809399363316630912" else DAYS
    rows = []
    for kind in NOISE:
        c0, c1 = thresholds[kind]
        noise = draw(s, sid, group, kind, n, stage=171)
        for p in period:
            amplitudes = reflex(p, MASS, t.mass_for_sim_mj, t.parallax_mas)
            (v, w), (pv, pw) = injections(s, p, amplitudes, noise, designs, cap=cap)
            correct0 = (v > c0) & (abs(1 / pv - 1 / p) < 0.5 / s.span)
            correct1 = (w > c1) & (abs(1 / pw - 1 / p) < 0.5 / s.span)
            for i, m in enumerate(MASS):
                k, h = int(correct0[i].sum()), int(correct1[i].sum())
                lo, hi = wilson(h, n)
                inrange = m <= cap_mass
                rows.append(
                    dict(
                        source_id=sid,
                        name=t.name,
                        tier=t.tier,
                        noise=kind,
                        n=n,
                        period_d=p,
                        moon_mj=m,
                        host_mj=t.mass_for_sim_mj,
                        alpha_mas=amplitudes[i],
                        within_cap=inrange,
                        correct=k,
                        fraction=k / n,
                        capped_correct=h if inrange else np.nan,
                        capped_fraction=h / n if inrange else np.nan,
                        capped_lo95=lo if inrange else np.nan,
                        capped_hi95=hi if inrange else np.nan,
                    )
                )
    result = pd.DataFrame(rows)
    result.to_csv(path, index=False)
    return result


def population(meta, samples, shared, root, out, n=COUNT):
    caps = table(out, "constrained_all")
    summary = json.loads((out / "summary.json").read_text())
    cuts = {
        k: (summary["calibration"][k]["all_99"], float(caps[k + "_all_99"].iloc[0])) for k in NOISE
    }
    group = meta[meta.source_id.isin(caps.source_id)].copy()
    assert (
        len(group) == len(caps) == sum(meta.source_id.isin(samples) & meta.mass_for_sim_mj.notna())
    )
    cache = root / "coarse"
    cache.mkdir(exist_ok=True, parents=True)
    frames = []
    order = group.sort_values(["tier", "source_id"])
    for j, t in enumerate(order.itertuples(), 1):
        s = model(samples[t.source_id])
        result = single(t, s, shared[t.source_id], n, cuts, cache)
        frames.append(result)
        print(f"{j}/{len(group)} recovery {t.name}", flush=True)
    population = pd.concat(frames)
    population.to_csv(out / "population.csv", index=False, float_format="%.10g")
    chosen = population[
        (population.noise == "wild")
        & population.period_d.isin([100, 300])
        & population.moon_mj.isin([1, 5, 13])
    ]
    pivot = chosen.pivot(
        index=["source_id", "name", "tier"],
        columns=["moon_mj", "period_d"],
        values="capped_fraction",
    )
    pivot.columns = [f"mass_{int(m)}_at_{int(d)}d" for m, d in pivot.columns]
    pivot.sort_values("mass_5_at_300d", ascending=False).to_csv(
        out / "sensitivity.csv", float_format="%.10g"
    )
