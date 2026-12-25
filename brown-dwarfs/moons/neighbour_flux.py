"""Check the nearest three Gaia sources around the selected J1726 anomaly.

These are conditional checks. Band fluxes are used as possible nuisance
templates. A flux correlation can itself reflect scan geometry.
"""
import json

import numpy as np
import pandas as pd

from catalog import table
from download import epochs, get
from epochs import EPOCH, YEAR, design, read_file, select
from followup import differential, matched
from j1726 import J17, PRIMARY, best, extended, gridvariant, source
from photometry import periodic
from search import wave

EAST = "4111704756647327616"
SOUTH = "4111704687953891840"
IDS = [EAST, SOUTH, PRIMARY]


def files(root, offline=True):
    ast = epochs(IDS)
    return [
        get(root, "j17field_ast", ast, offline, IDS),
        get(
            root, "j17field_phot", ast.replace("EPOCH_ASTROMETRY", "EPOCH_PHOTOMETRY"), offline, IDS
        ),
    ]


def relative(d, t, r):
    """Approximate tangent-plane displacement in arcseconds at each transit."""
    years = (d.day.to_numpy() - EPOCH) / YEAR
    east = (
        3600 * np.cos(np.deg2rad(t.dec)) * (r.ra - t.ra)
        + years * (np.nan_to_num(r.pmra) - t.pmra) / 1000
    )
    north = 3600 * (r.dec - t.dec) + years * (np.nan_to_num(r.pmdec) - t.pmdec) / 1000
    u, v = d.u.to_numpy(), d.v.to_numpy()
    return east * u + north * v, north * u - east * v


def nearby_flux(obs, phot, band):
    """Use a unique match within 90 s between the different sources' band times."""
    stamp = phot[band + "_obs_time"].to_numpy()
    val = phot[band + "_flux"].to_numpy()
    err = phot[band + "_flux_error"].to_numpy()
    ok = (val > 0) & (err > 0) & np.isfinite(val + err + stamp)
    if band == "g":
        ok &= (phot.g_n_obs >= 4).to_numpy()
    delta = (stamp[None, :] - obs.day.to_numpy()[:, None]) * 86400
    possible = (abs(delta) <= 90) & ok
    if possible.sum(axis=0).max() > 1 or possible.sum(axis=1).max() > 1:
        raise ValueError("Non-unique cross-source photometry match")
    i, j = np.where(possible)
    return i, j, val[j], err[j], delta[i, j]


def process(root, out, offline, draws):
    manifest = files(root, offline)
    ast = read_file(root / "j17field_ast.csv")[0]
    light = table(root, "j17field_phot")
    stars = table(root, "near1726").set_index("source_id", verify_integrity=True)
    if light.duplicated(["source_id", "transit_id"]).any():
        raise ValueError("Repeated photometry measurement")
    d, primary, orbit, plx = source(root)
    upper = np.ptp(d.day.to_numpy())
    peak = best(extended(d, design(d), upper))
    p = peak["day"]
    comparisons = []
    report = []
    logs = []
    for j, sid in enumerate(IDS):
        c, how = select(ast[ast.source_id == sid], 2)
        if sid == PRIMARY:
            # This source was also acquired for the independent differential fit.
            if set(c.transit_id) != set(primary.transit_id):
                raise ValueError("Different primary selections")
        al, ac = relative(d, stars.loc[J17], stars.loc[sid])
        details = d[["source_id", "transit_id", "day"]].copy()
        details["reference_id"] = sid
        details["reference_al_arcsec"] = al
        details["reference_ac_arcsec"] = ac
        other_orbit = orbit if sid == PRIMARY else None

        def check(label, v, x=None):
            if x is None:
                x = design(v)
            s = extended(v, x, upper)
            row = gridvariant(label, s, p, plx)
            row.pop("dark_for_50_mj")
            row["reference_id"] = sid
            comparisons.append(row)

        dm, reference = matched(d, c)
        base = dict(
            reference_id=sid,
            choice=how,
            visits=len(c),
            astrometric_matches=len(dm),
            min_abs_al=np.min(abs(al)),
            min_abs_ac=np.min(abs(ac)),
        )
        details["reference_observed"] = details.transit_id.isin(dm.transit_id)
        if how in ("single", "mixed"):
            x = design(c)
            if other_orbit is not None:
                x = np.column_stack([x, wave(c, *other_orbit)])
            check("neighbour alone", c, x)
            if len(dm) >= 20:
                check("target with matched visits", dm)
                check("difference", *differential(d, c, other_orbit))
        # Drop visits when the neighbour is close to either projected axis.
        # The thresholds below are geometric stress tests, not a window model.
        for scale in (0.52, 1.05, 2.10):
            for role, proj in (("AL", al), ("AC", ac)):
                keep = np.abs(proj) >= scale
                if 20 <= sum(keep) < len(d):
                    check(f"exclude {role} < {scale:.2f} arcsec", d.loc[keep])
        bands = light[light.source_id == sid].copy()
        for k, band in enumerate(["g", "rp"]):
            i, index, values, err, dt = nearby_flux(d, bands, band)
            v = d.iloc[i]
            median = np.median(values)
            flux = values / median - 1
            error = err / median
            error = np.maximum(error, 0.5 * np.median(error))
            mad = 1.4826 * np.median(abs(flux))
            ok = abs(flux) <= 5 * max(mad, np.median(error))
            for key, arr in (("flux", values), ("err", err), ("dt_s", dt), ("trimmed_in", ok)):
                details[band + "_" + key] = pd.Series(arr, index=v.index)
            details[band + "_transit"] = pd.Series(
                bands.transit_id.to_numpy()[index], index=v.index
            )
            row = dict(
                base,
                band=band,
                matched=len(i),
                median_flux=median,
                mad_fraction=mad,
                max_flux_ratio=np.max(values) / median,
                n_clipped=int(sum(~ok)),
                period=p,
                n_null=draws,
            )
            # The flux amplitude is diagnostic. Run both full and clipped versions.
            for label, mask in (("full", np.ones(len(i), bool)), ("trim", ok)):
                if sum(mask) < 20:
                    continue
                sub = v.loc[mask]
                f = flux[mask]
                a, power, prob = periodic(sub, f, error[mask], p, draws, 730 + 2 * j + k)
                row[label + "_amplitude"] = a
                row[label + "_power"] = power
                row[label + "_fap"] = prob
                if label == "full" and ok.all():
                    continue
                check(band + " " + label + " matched", sub)
                # Exact projected separation per visit, neglecting parallax and orbital motion.
                scale = al[i[mask]] * f
                check(
                    band + " " + label + " flux along separation",
                    sub,
                    np.column_stack([design(sub), scale]),
                )
                check(
                    band + " " + label + " flux free direction",
                    sub,
                    np.column_stack([design(sub), f, sub.u * f, sub.v * f]),
                )
            report.append(row)
        logs.append(details)
    for name, df in (
        ("field_flux", pd.DataFrame(report)),
        ("field_checks", pd.DataFrame(comparisons)),
        ("field_visits", pd.concat(logs, ignore_index=True)),
    ):
        df.to_csv(out / ("j1726_" + name + ".csv"), index=False, float_format="%.10g")
    (out / "neighbours_provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
