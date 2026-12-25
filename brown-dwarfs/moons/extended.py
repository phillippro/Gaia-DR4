"""Exploratory long-period extension and a separate one-cycle edge test."""
import numpy as np
import pandas as pd

from physical import capped_null, clipped, coefficients
from search import Scan, dark_mass, null_design, reflex, score, tail
from survey import NOISE, draw


def longer(meta, samples, shared, catalog, out, draws=9999, filename="longer.csv", full_span=False):
    stats = {"open": {}, "capped": {}}
    rows = []
    for t in meta.loc[meta.source_id.isin(samples)].sort_values("source_id").itertuples():
        sid = t.source_id
        d, order, inner = samples[sid]
        if inner is None and sid in catalog.index:
            o = catalog.loc[sid]
            inner = (o.period, o.eccentricity, o.t_periastron)
            order = 3 if "Jerk" in o.solution_type else 2
        span = np.ptp(d.day.to_numpy())
        upper = span if full_span else min(900.0, 0.5 * span)
        s = Scan(
            d,
            null_design(d, order, inner),
            low=300.0,
            high=upper,
            oversample=40 if full_span else 20,
        )
        noise = {k: draw(s, sid, shared[sid], k, draws, stage=12) for k in NOISE}
        stats["open"][sid] = {k: s.maxima(noise[k]) for k in NOISE}
        tests = [("open", s.gain, s.alpha)]
        if np.isfinite(t.mass_for_sim_mj):
            limit = reflex(
                s.period, min(13.0, 0.3 * t.mass_for_sim_mj), t.mass_for_sim_mj, t.parallax_mas
            )
            inv = coefficients(s)
            stats["capped"][sid] = {k: capped_null(s, inv, limit, noise[k]) for k in NOISE}
            tests.append(("capped", clipped(s.gain, s.alpha, limit), np.minimum(s.alpha, limit)))
        for key, gain, size in tests:
            j = gain.argmax()
            p = s.period[j]
            rows.append(
                dict(
                    source_id=sid,
                    name=t.name,
                    tier=t.tier,
                    test=key,
                    catalog_period=inner[0] if inner else np.nan,
                    upper_d=upper,
                    n_grid=len(s.period),
                    grid_day=p,
                    score=score(gain[j] / s.chi, s.df0),
                    alpha_mas=size[j],
                    free_alpha_mas=s.alpha[j],
                    at_cap=size[j] < s.alpha[j],
                    dark_mj=dark_mass(p, size[j], t.mass_for_sim_mj, t.parallax_mas),
                    n_null=draws,
                    edge=bool(j == 0 or j == len(s.period) - 1),
                    near_annual=bool(abs(1 / p - 1 / 365.25) < 0.5 / s.span),
                    condition=s.cond[j],
                )
            )
    result = pd.DataFrame(rows)
    for k in NOISE:
        for key, samples_k in stats.items():
            idx = result.test == key
            group = result.loc[idx]
            bench = set(group.loc[group.tier == "benchmark", "source_id"])
            family = np.maximum.reduce([row[k] for row in samples_k.values()])
            top = np.maximum.reduce([samples_k[sid][k] for sid in sorted(bench)])
            result.loc[idx, k + "_fap"] = [
                tail(samples_k[row.source_id][k], row.score) for row in group.itertuples()
            ]
            result.loc[idx, k + "_all"] = [tail(family, value) for value in group.score]
            result.loc[idx, k + "_bench"] = [
                tail(top, row.score) if row.source_id in bench else np.nan
                for row in group.itertuples()
            ]
    result.sort_values(["test", "score"], ascending=[True, False]).to_csv(
        out / filename, index=False, float_format="%.10g"
    )
    print("Longer periods", len(result), "trials across", len(samples), "sources", flush=True)
