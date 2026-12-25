"""Cross-check selected astrometric features with simultaneous Gaia fluxes.

Flux and astrometry can share scan-dependent systematics. These are tests
at previously selected periods, not an independent discovery sample.
"""
import json

import numpy as np
import pandas as pd

from catalog import table
from download import epochs, get
from epochs import EPOCH, YEAR, blocks
from followup import A16, B16, DENIS, EB, WIDE
from long_checks import J05, J19
from search import Scan, null_design, tail
from survey import SEED

G196 = "824017070904063488"
PHOTO = [WIDE, EB, B16, A16, DENIS, J05, J19, G196]


def files(root, offline):
    url = epochs(PHOTO).replace("EPOCH_ASTROMETRY", "EPOCH_PHOTOMETRY")
    return [get(root, "photometry0", url, offline, PHOTO)]


def periodic(d, flux, err, period, draws, seed):
    """Two sinusoidal columns at a specified frequency. Include even scan terms."""
    t = d.day.to_numpy() - EPOCH
    psi = np.arctan2(d.u.to_numpy(), d.v.to_numpy())
    x = np.column_stack([np.ones(len(t)), t / YEAR, np.sin(2 * psi), np.cos(2 * psi)])
    z = Scan(d.assign(y=flux), x, sigma=err, build=False)
    phase = 2 * np.pi * t / period
    signal = np.column_stack([np.cos(phase), np.sin(phase)])
    w = z.resid(signal / err[:, None])
    q, r = np.linalg.qr(w)
    if np.linalg.cond(r) > 1.0e6:
        raise ValueError("Unstable flux comparison")
    b = np.linalg.solve(r, q.T @ z.z)
    power = np.sum((q.T @ z.z) ** 2) / z.chi
    rng = np.random.default_rng([SEED, 127, seed])
    y = z.resid(z.noise(rng, draws, "wild"))
    trial = np.sum((q.T @ y) ** 2, axis=0) / np.sum(y * y, axis=0)
    return np.linalg.norm(b), power, tail(trial, power)


def check_photometry(root, out, meta, samples, offline, draws):
    record = files(root, offline)
    (out / "photometry_provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    tab = table(root, "photometry0")
    if tab.duplicated(["source_id", "transit_id"]).any():
        raise ValueError("Repeated photometry")
    subset = table(out, "followup_details").set_index("source_id")
    long = table(out, "long_checks").set_index("source_id")
    short = table(out, "catalog_checks").set_index("source_id").loc[DENIS]
    refs = {
        WIDE: [
            (subset.loc[WIDE, "day"], 0, 0),
            (subset.loc[WIDE, "fast_day"], 0, 0),
            (20.897782, 0, 0),
        ],
        EB: [(subset.loc[WIDE, "day"], 0, 0), (20.897782, 0, 0)],
        B16: [(subset.loc[B16, "day"], 0, 0)],
        A16: [(subset.loc[B16, "day"], 0, 0)],
        DENIS: [(short.refit_period_d, short.refit_ecc, short.refit_tp)],
        J05: [(long.loc[J05, "day"], 0, 0)],
        J19: [(long.loc[J19, "day"], 0, 0)],
        G196: [(228.46, 0, 0)],
    }
    results = []
    for sid in PHOTO:
        t = meta.loc[meta.source_id == sid].iloc[0]
        d, order, orbit = samples[sid]
        data = d.merge(
            tab[tab.source_id == sid], on=["source_id", "transit_id"], validate="one_to_one"
        )
        for band in ("g", "rp"):
            f, e = data[band + "_flux"], data[band + "_flux_error"]
            valid = (f > 0) & (e > 0) & np.isfinite(f) & np.isfinite(e)
            if band == "g":
                valid &= data.g_n_obs >= 4
            v = data.loc[valid].sort_values("day").copy()
            if len(v) < 20:
                raise ValueError(f"Insufficient measured fluxes for {sid}/{band}")
            dt = abs(v.day - v[band + "_obs_time"]) * 86400.0
            if dt.max() > 90:
                raise ValueError("Unexpected transit match")
            level = np.median(v[band + "_flux"])
            flux = v[band + "_flux"].to_numpy() / level - 1
            err = v[band + "_flux_error"].to_numpy() / level
            # Guard against spuriously small tabulated per-transit errors.
            err = np.maximum(err, 0.5 * np.median(err))
            mad = 1.4826 * np.median(abs(flux))
            extreme = abs(flux) > 5 * max(mad, np.median(err))
            x = null_design(v, order, orbit)
            s = Scan(v, x, build=False)
            # Test an offset and a fixed sky vector proportional to flux variation.
            terms = np.column_stack([flux, v.u * flux, v.v * flux])
            alt = Scan(v, np.column_stack([x, terms]), build=False)
            for p, ec, tp in refs[sid]:
                a, power, fap = periodic(v, flux, err, p, draws, int(sid))
                base = s.fixed(p, ec, tp)
                corrected = alt.fixed(p, ec, tp)
                keep = ~extreme
                cut = Scan(v.loc[keep], x[keep], build=False).fixed(p, ec, tp)
                results.append(
                    dict(
                        source_id=sid,
                        name=t["name"],
                        period_d=p,
                        band=band,
                        n=len(v),
                        groups=len(np.unique(blocks(v.day.to_numpy()))),
                        max_offset_sec=dt.max(),
                        n_extreme=extreme.sum(),
                        mad_fraction=mad,
                        median_sigma=np.median(err),
                        flux_axis_fraction=a,
                        flux_power=power,
                        n_null=draws,
                        flux_fixed_fap=fap,
                        al_score=base["score"],
                        al_alpha_mas=base["alpha_mas"],
                        flux_terms_score=corrected["score"],
                        flux_terms_alpha_mas=corrected["alpha_mas"],
                        trimmed_score=cut["score"],
                        trimmed_alpha_mas=cut["alpha_mas"],
                    )
                )
    pd.DataFrame(results).to_csv(out / "photometry.csv", index=False, float_format="%.10g")
