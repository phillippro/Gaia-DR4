"""Independent nearby Gaia sources as scan-law and instrumental controls."""
import json

import numpy as np
import pandas as pd

from catalog import sep, table
from download import chunks, epochs, get, tap
from epochs import design, read_file, select
from followup import B16, DENIS, WIDE
from long_checks import J05, J19
from search import Scan

# Rounded positions and G from Gaia DR4, fixed before inspecting control series.
FIELDS = {
    "1510": (WIDE, 227.697705, -28.306738, 18.824),
    "1633": (B16, 248.454394, -68.148559, 15.947),
    "2200": (DENIS, 330.009824, -30.642867, 18.437),
    "0525": (J05, 81.416918, -74.431968, 20.478),
    "1927": (J19, 291.882042, -48.566378, 20.474),
    "g203": ("1341903196662424320", 257.941703, 40.483125, 20.184),
    "g196": ("824017070904063488", 151.084945, 50.382169, 20.080),
    "beta": ("5877057330286155648", 229.339105, -58.858936, 19.453),
    "1845": ("6439125097428575360", 281.299596, -63.960227, 19.745),
    "0915": ("579379032258066432", 138.891726, 4.367939, 20.596),
}


def query(key):
    sid, ra, dec, g = FIELDS[key]
    width = 0.32 if key in ("0525", "1927") else 0.75
    minimum = 130 if width == 0.32 or key in ("g203", "g196", "beta", "1845", "0915") else 200
    return (
        f"SELECT source_id,ra,dec,phot_g_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak,"
        f"parallax,astrometric_n_good_obs_al FROM gaiadr4.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.15)) "
        f"AND phot_g_mean_mag BETWEEN {g-width:.3f} AND {g+width:.3f} "
        f"AND ruwe BETWEEN 0.7 AND 1.25 AND parallax IS NOT NULL "
        f"AND ipd_frac_multi_peak<=2 AND astrometric_n_good_obs_al>={minimum}"
    )


def controls(root, key, n=16):
    sid, ra, dec, mag = FIELDS[key]
    f = table(root, "field" + key)
    f["sep_arcsec"] = sep(f.ra, f.dec, ra, dec)
    f["colour"] = f.phot_g_mean_mag - f.phot_rp_mean_mag
    f = f[(f.sep_arcsec > 30) & (f.source_id != sid)].copy()
    # Prefer close sources, then redder objects more similar to the target.
    f["merit"] = (
        (f.sep_arcsec / 270) ** 2
        + ((f.phot_g_mean_mag - mag) / 0.75) ** 2
        + ((f.colour.fillna(0) - 1.55) / 0.65) ** 2
    )
    f["field"] = key
    return f.sort_values(["merit", "source_id"]).iloc[:n]


def field_batches(root, key):
    ids = controls(root, key).source_id.tolist()
    return {f"control{key}_{j}": group for j, group in enumerate(chunks(ids, 8))}


def field_files(root, offline):
    files = []
    for key in FIELDS:
        files.append(get(root, "field" + key, tap(query(key)), offline))
        for name, ids in field_batches(root, key).items():
            files.append(get(root, name, epochs(ids), offline, ids))
    return files


def nearest(d, control):
    """Index a different Gaia source within one minute and 0.57 deg in AL."""
    t = d.day.to_numpy()[:, None]
    delta = abs(t - control.day.to_numpy()) * 86400.0
    cos_angle = d[["u", "v"]].to_numpy() @ control[["u", "v"]].to_numpy().T
    ok = (delta <= 60.0) & (cos_angle >= 0.99995)
    if np.any(ok.sum(axis=1) > 1) or np.any(ok.sum(axis=0) > 1):
        raise ValueError("Ambiguous comparison")
    return np.where(ok)


def field_analysis(root, out, samples, offline=False):
    files = field_files(root, offline)
    (out / "field_provenance.json").write_text(json.dumps(files, indent=2) + "\n")
    peaks = table(out, "followup_details").set_index("source_id")
    follow = table(out, "long_checks").set_index("source_id")
    denis = table(out, "catalog_checks").set_index("source_id").loc[DENIS]
    ranking = table(out, "constrained").set_index("source_id")
    rows, shifts, tests = [], [], []
    all_ids = [(key, info[0]) for key, info in FIELDS.items()]
    if "0915" in FIELDS:
        all_ids.append(("0915", "579379032258351488"))
    for key, sid in all_ids:
        field = controls(root, key)
        d = samples[sid][0]
        data = pd.concat(
            [read_file(root / (path + ".csv"))[0] for path in field_batches(root, key)]
        )
        if sid == DENIS:
            orbit = (denis.refit_period_d, denis.refit_ecc, denis.refit_tp)
        elif sid in (J05, J19):
            orbit = (follow.loc[sid, "day"], 0.0, 0.0)
        elif sid in peaks.index:
            orbit = (peaks.loc[sid, "day"], 0.0, 0.0)
        else:
            orbit = (ranking.loc[sid, "grid_day"], 0.0, 0.0)
        reference = Scan(d, design(d), build=False)
        resid = reference.z * reference.sigma
        start = reference.fixed(*orbit)
        shifts_here = []
        for star in field.itertuples():
            c, status = select(data.loc[data.source_id == star.source_id].sort_values("day"), 2)
            entry = dict(
                field=key,
                source_id=star.source_id,
                target_id=sid,
                choice=status,
                n=len(c),
                g=star.phot_g_mean_mag,
                g_rp=star.colour,
                separation=star.sep_arcsec,
                plx=star.parallax,
                ruwe=star.ruwe,
                target_period=orbit[0],
            )
            if status != "single":
                rows.append(entry)
                continue
            s = Scan(c, design(c), build=False)
            fit = s.fixed(*orbit)
            i, j = nearest(d, c)
            r = s.z * s.sigma
            shift = np.full(len(d), np.nan)
            shift[i] = r[j]
            shifts_here.append(shift)
            rows.append(
                dict(
                    **entry,
                    matched=len(i),
                    score=fit["score"],
                    alpha_mas=fit["alpha_mas"],
                    rms_mas=s.rms,
                    corr=np.corrcoef(r[j], resid[i])[0, 1],
                )
            )
        a = np.array(shifts_here)
        n = np.isfinite(a).sum(axis=0)
        ok = n >= 5
        # Median and approximate standard error of a median under independent
        # normal reference noise. Refit only the common set of visits.
        if ok.sum() < 18:
            raise ValueError(f"Too few field-matched epochs for {sid}")
        b = a[:, ok]
        correction = np.nanmedian(b, axis=0)
        err = 1.2533 * 1.4826 * np.nanmedian(abs(b - correction), axis=0) / np.sqrt(n[ok])
        base = d.loc[ok].copy()
        corrected = base.assign(y=base.y - correction, sigma=np.hypot(base.sigma, err))
        common = base.assign(y=correction)
        for name, series in [
            ("original", d),
            ("matched", base),
            ("field median", common),
            ("field subtracted", corrected),
        ]:
            s = Scan(series, design(series), build=False)
            fit = s.fixed(*orbit)
            tests.append(
                dict(
                    field=key,
                    source_id=sid,
                    variant=name,
                    n=len(series),
                    n_references=len(b),
                    median_matched=np.median(n[ok]),
                    corr=np.corrcoef(correction, resid[ok])[0, 1],
                    rms_null=s.rms,
                    **fit,
                )
            )
        split = []
        for subset in (b[::2], b[1::2]):
            valid = np.isfinite(subset).any(axis=0)
            offsets = np.full(len(base), np.nan)
            offsets[valid] = np.nanmedian(subset[:, valid], axis=0)
            split.append(offsets)
        for i, t in enumerate(base.itertuples()):
            shifts.append(
                dict(
                    field=key,
                    source_id=sid,
                    transit_id=t.transit_id,
                    day=t.day,
                    n_match=n[ok][i],
                    correction=correction[i],
                    err_mas=err[i],
                    correction_even=split[0][i],
                    correction_odd=split[1][i],
                )
            )
        print(
            "Nearby controls",
            key,
            len(b),
            "stars,",
            ok.sum(),
            "epochs,",
            start["score"],
            "to",
            tests[-1]["score"],
            flush=True,
        )
    for file, data in [
        ("control_stars", rows),
        ("control_tests", tests),
        ("control_shifts", shifts),
    ]:
        pd.DataFrame(data).to_csv(out / (file + ".csv"), index=False, float_format="%.10g")
