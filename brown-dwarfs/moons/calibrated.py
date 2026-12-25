"""Recompute the full grid after subtracting comparison-star residuals.

These are conditional sensitivity tests. The choice to run them followed
inspection of the original peaks. The discovery tests remain in survey.py.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from epochs import design
from followup import B16, WIDE, local
from physical import benchmarks, capped_null, coefficients
from robust import calibration_terms, fit_band, held_out
from search import Scan, dark_mass, tail
from survey import NOISE, SEED, draw


def corrected(d, shifts, key="correction"):
    a = shifts.set_index("transit_id").reindex(d.transit_id)
    keep = a[key].notna().to_numpy()
    z = d.loc[keep].copy()
    z["y"] -= a.loc[keep, key].to_numpy()
    # For a half set use a sqrt(2) error inflation as a sensitivity check.
    scale = np.sqrt(2) if key != "correction" else 1.0
    z["sigma"] = np.hypot(z.sigma, a.loc[keep, "err_mas"].to_numpy() * scale)
    return z.reset_index(drop=True), keep


def calibrated_null(root, s, t, limit, group, n, variant):
    sid = t.source_id
    sig = hashlib.sha256()
    for obj in [s.t, s.sigma, s.x, s.freq, s.data.y, limit, group[1]]:
        sig.update(np.ascontiguousarray(obj).tobytes())
    sig.update(np.array([group[0], group[2], SEED, n], np.int64).tobytes())
    for file in (
        "calibrated.py",
        "epochs.py",
        "survey.py",
        "physical.py",
        "search.py",
        "robust.py",
    ):
        sig.update(Path(__file__).with_name(file).read_bytes())
    cached = root / "field_null" / f"{sid}-{variant}-{sig.hexdigest()[:16]}.npz"
    if cached.exists():
        with np.load(cached, allow_pickle=False) as f:
            return {k: f[k] for k in NOISE}
    inv = coefficients(s)
    trial = {}
    for k in NOISE:
        noise = draw(s, sid, group, k, n, stage=965)
        trial[k] = capped_null(s, inv, limit, noise)
    cached.parent.mkdir(exist_ok=True)
    np.savez(cached, **trial)
    return trial


def check(root, out, meta, samples, shared, draws, subset=None):
    allshifts = pd.read_csv(out / "control_shifts.csv", dtype={"source_id": str, "transit_id": str})
    fitrows, splitrows, cv = [], [], []
    ids = list(benchmarks(meta).source_id) + [B16]
    trials = {}
    for sid in ids if subset is None else subset:
        t = meta.loc[meta.source_id == sid].iloc[0]
        d = samples[sid][0]
        main = allshifts[allshifts.source_id == sid]
        data, keep = corrected(d, main)
        sys, ix, nb = shared[sid]
        group = sys, ix[keep], nb
        terms = calibration_terms(data, root)
        for tag, x in [
            ("field", design(data)),
            ("field+instrument", np.column_stack([design(data), terms])),
        ]:
            s = Scan(data, x)
            limit, j, val = fit_band(s, t.mass_for_sim_mj, t.parallax_mas)
            null = calibrated_null(root, s, t, limit, group, draws, tag)
            trials[tag, sid] = null
            scale = min(limit[j], s.alpha[j])
            row = dict(
                source_id=sid,
                name=t["name"],
                variant=tag,
                n=len(data),
                peak_d=s.period[j],
                score=val,
                free_alpha_mas=s.alpha[j],
                alpha_mas=scale,
                at_cap=s.alpha[j] >= limit[j],
                dark_mj=dark_mass(s.period[j], scale, t.mass_for_sim_mj, t.parallax_mas),
                n_null=draws,
                wild_fap=tail(null["wild"], val),
                gaussian_fap=tail(null["gaussian"], val),
            )
            if sid in (WIDE, B16):
                ref = 82.26734267 if sid == WIDE else 32.00498713
                cv.extend(
                    dict(name=t["name"], source_id=sid, variant=tag, trial=ref, **r)
                    for r in held_out(data, t.mass_for_sim_mj, t.parallax_mas, ref, x)
                )
                peak = local(s, ref)
                row.update(
                    local_day=peak["day"],
                    local_alpha_mas=peak["alpha_mas"],
                    local_dark_mj=dark_mass(
                        peak["day"], peak["alpha_mas"], t.mass_for_sim_mj, t.parallax_mas
                    ),
                )
                for sub in ("correction", "correction_even", "correction_odd"):
                    corrected_d, _ = corrected(d, main, sub)
                    z = design(corrected_d)
                    if tag == "field+instrument":
                        z = np.column_stack([z, calibration_terms(corrected_d, root)])
                    subscan = Scan(corrected_d, z)
                    r = subscan.fixed(ref)
                    lim, mx, v = fit_band(subscan, t.mass_for_sim_mj, t.parallax_mas)
                    splitrows.append(
                        dict(
                            name=t["name"],
                            source_id=sid,
                            variant=tag,
                            refs=sub,
                            n=len(corrected_d),
                            **r,
                            peak_d=subscan.period[mx],
                            peak_score=v,
                        )
                    )
            fitrows.append(row)
            print(
                "Field search",
                t["name"],
                tag,
                row["peak_d"],
                row["wild_fap"],
                row["gaussian_fap"],
                flush=True,
            )
    result = pd.DataFrame(fitrows)
    if subset is None:
        for kind in NOISE:
            for variant in result.variant.unique():
                family = np.maximum.reduce(
                    [trials[variant, sid][kind] for sid in ids if sid != B16]
                )
                select = (result.variant == variant) & (result.source_id != B16)
                result.loc[select, kind + "_bench"] = [
                    tail(family, v) for v in result.loc[select, "score"]
                ]
                result.loc[select, kind + "_99"] = np.quantile(family, 0.99, method="higher")
    result.to_csv(out / "field_search.csv", index=False, float_format="%.10g")
    pd.DataFrame(cv).to_csv(out / "field_held_out.csv", index=False, float_format="%.10g")
    pd.DataFrame(splitrows).to_csv(out / "field_splits.csv", index=False, float_format="%.10g")
