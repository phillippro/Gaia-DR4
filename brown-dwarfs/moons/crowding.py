"""Independent imaging checks in the crowded field around J1726.

Use catalogue positions for identification and centring diagnostics only.
They cannot be treated as precise measurements of the Gaia orbit.
"""
import csv
import json
from itertools import combinations
from math import atan2, cos, degrees, hypot, log10, radians

import numpy as np
from scipy.optimize import minimize_scalar

from download import get, rows, tap
from epochs import design
from j1726 import J17, PRIMARY, best, detrend, extended, source

ESO = "https://archive.eso.org/tap_cat/sync"
VISTA = {
    "v17_vhs": "SELECT TOP 100 * FROM safcat.VHS_CAT_V3 WHERE 1=CONTAINS(POINT('ICRS',RA2000,DEC2000),CIRCLE('ICRS',261.66879059,-22.63166064,0.003))",
    "v17_virac": "SELECT TOP 100 * FROM safcat.VVVX_VIRAC_V2_SOURCES WHERE 1=CONTAINS(POINT('ICRS',ra,de),CIRCLE('ICRS',261.66879059,-22.63166064,0.003))",
    "v17_reject": "SELECT TOP 100 * FROM safcat.VVVX_VIRAC_V2_REJECTED_SOURCES WHERE 1=CONTAINS(POINT('ICRS',ra,de),CIRCLE('ICRS',261.66879059,-22.63166064,0.003))",
}
PS1 = {
    "j17_ps1": "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra=261.66879059&dec=-22.63166064&radius=0.00277778",
    "j17_ps1obs": "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv?ra=261.66879059&dec=-22.63166064&radius=0.00166667",
}
REF_MJD = 51544.5 + 17.5 * 365.25


def files(root, offline=True):
    requests = {**PS1, **{name: tap(query, ESO) for name, query in VISTA.items()}}
    return [get(root, key, url, offline) for key, url in requests.items()]


def east_north(a, d, a0, d0):
    """Tangent-plane approximation in arcsec, adequate over this 10 arcsec field."""
    return (a - a0) * 3600 * cos(radians(d0)), (d - d0) * 3600


def offsets(star, ra, dec, mjd):
    # pmra already includes cos(dec). No annual parallax or orbital motion here.
    east, north = east_north(float(ra), float(dec), float(star["ra"]), float(star["dec"]))
    years = (float(mjd) - REF_MJD) / 365.25
    return east - years * float(star["pmra"]) / 1000, north - years * float(star["pmdec"]) / 1000


def ranked(star, entries, vista=False):
    candidates = []
    for row in entries:
        if vista:
            epochs = [float(row[k]) for k in ("YMJD", "JMJD", "HMJD", "KSMJD") if row[k]]
            if not epochs:
                continue
            mjd = sum(epochs) / len(epochs)
            ra, dec = row["RA2000"], row["DEC2000"]
        else:
            mjd = float(row["epochMean"])
            if mjd <= 0 or int(row["nDetections"]) == 0:
                continue
            ra, dec = row["raMean"], row["decMean"]
        x, y = offsets(star, ra, dec, mjd)
        candidates.append((hypot(x, y), row, mjd, x, y))
    ordered = sorted(candidates, key=lambda c: c[0])
    if (
        len(ordered) < 2
        or ordered[0][0] > 0.6
        or (star["source_id"] == J17 and ordered[1][0] < 1.5)
    ):
        raise ValueError("Check field identification and nearby alternatives")
    return ordered


def write(out, filename, items):
    with (out / filename).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(items[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)


def ps1_comparisons(detections, oid):
    """Compare the same two exposures for all local objects found in both."""
    target = [r for r in detections if r["objID"] == oid]
    nights = [
        (a, b)
        for a, b in combinations(target, 2)
        if abs(float(a["obsTime"]) - float(b["obsTime"])) < 1 / 24
        and {a["filterID"], b["filterID"]} == {"4", "5"}
    ]
    if len(nights) != 1:
        raise ValueError("Expected one z and y pair in these catalogues")
    z, y = sorted(nights[0], key=lambda r: r["filterID"])
    paired = []
    for obj in sorted({r["objID"] for r in detections}):
        both = [
            r
            for r in detections
            if r["objID"] == obj and r["imageID"] in (z["imageID"], y["imageID"])
        ]
        if len(both) != 2 or len({r["imageID"] for r in both}) < 2:
            continue
        a, b = sorted(both, key=lambda r: r["filterID"])
        east, north = east_north(float(b["ra"]), float(b["dec"]), float(a["ra"]), float(a["dec"]))
        paired.append(
            dict(
                ps1_id=obj,
                is_target=(obj == oid),
                z_detection=a["detectID"],
                y_detection=b["detectID"],
                minutes=(float(a["obsTime"]) - float(b["obsTime"])) * 1440,
                y_minus_z_east=east,
                y_minus_z_north=north,
                shift_arcsec=hypot(east, north),
                pa_deg=degrees(atan2(east, north)) % 360,
            )
        )
    return paired


def aligned_fit(scan, angle, period):
    """Best one-axis sinusoid along a specified sky direction, in degrees E of N."""
    theta = radians(angle)
    unit = (
        scan.data.u.to_numpy() * np.sin(theta) + scan.data.v.to_numpy() * np.cos(theta)
    ) / scan.sigma

    def fit(p):
        phase = 2 * np.pi * scan.t / p
        projected = scan.resid(unit[:, None] * np.column_stack([np.cos(phase), np.sin(phase)]))
        coeff = np.linalg.lstsq(projected, scan.z, rcond=None)[0]
        moved = projected @ coeff
        return moved @ moved, np.linalg.norm(coeff)

    gains = [fit(p)[0] for p in scan.period]
    pick = int(np.argmax(gains))
    lo = scan.period[min(len(gains) - 1, pick + 1)]
    hi = scan.period[max(0, pick - 1)]
    opt = minimize_scalar(lambda p: -fit(p)[0], method="bounded", bounds=(lo, hi))
    peak = max((opt.x, scan.period[pick], period), key=lambda p: fit(p)[0])
    gain, axis = fit(peak)
    return dict(
        aligned_day=peak, aligned_gain=gain, aligned_axis_mas=axis, gain_at_free_day=fit(period)[0]
    )


def directions(root, field, displacement):
    """Compare simple, static lines of photocentre motion against the free ellipse."""
    d, _, _, plx = source(root)
    t = field[J17]
    sky = []
    for sid, row in field.items():
        if sid == J17:
            continue
        dx, dy = east_north(float(row["ra"]), float(row["dec"]), float(t["ra"]), float(t["dec"]))
        sky.append((hypot(dx, dy), sid, degrees(atan2(dx, dy)) % 360))
    refs = [("neighbour", sid, a, distance) for distance, sid, a in sorted(sky)[:3]]
    refs.append(("PS1 y minus z", "", displacement, None))
    theta = np.arctan2(d.u, d.v)
    full = np.column_stack([design(d, harmonics=True), np.sin(5 * theta), np.cos(5 * theta)])
    records = []
    for label, data, x in [
        ("quadratic", d, design(d)),
        ("linear fixed parallax", *detrend(d, 1, plx)),
        ("scan 3+5", d, full),
    ]:
        scan = extended(data, x, np.ptp(d.day.to_numpy()))
        fit = best(scan)
        matrix = np.array([[fit["cos_E"], fit["sin_E"]], [fit["cos_N"], fit["sin_N"]]])
        u, axes, _ = np.linalg.svd(matrix)
        direction = degrees(atan2(u[0, 0], u[1, 0])) % 180
        for role, sid, angle, distance in refs + [("fitted axis", "", direction, None)]:
            test = aligned_fit(scan, angle, fit["day"])
            records.append(
                dict(
                    variant=label,
                    direction=role,
                    reference_id=sid,
                    sep_arcsec=distance,
                    pa_deg=angle,
                    free_pa_deg=direction,
                    delta_deg=abs((angle - direction + 90) % 180 - 90),
                    major_mas=axes[0],
                    minor_mas=axes[1],
                    free_day=fit["day"],
                    free_gain=fit["gain"],
                    **test,
                    chi_cost=fit["gain"] - test["aligned_gain"]
                )
            )
    return records


def process(root, out, offline=True):
    manifest = files(root, offline)
    load = lambda name: list(rows(root / (name + ".csv")))
    field = {r["source_id"]: r for r in load("near1726")}
    star, primary = field[J17], field[PRIMARY]
    parallax = float(
        next(
            r["parallax"]
            for r in load("xp_orbits")
            if r["source_id"] == PRIMARY and r["solution_type"] == "Orbital"
        )
    )
    vhs = load("v17_vhs")
    if len(vhs) >= 100:
        raise ValueError("VHS field may be truncated")
    estimates = []
    for ref in (star, primary):
        ordered = ranked(ref, vhs, True)
        sep, row, mjd, east, north = ordered[0]
        j, k = map(float, (row["JAPERMAG3"], row["KSAPERMAG3"]))
        estimates.append(
            dict(
                source_id=ref["source_id"],
                vhs_id=row["SOURCEID"],
                mjd=mjd,
                east_arcsec=east,
                north_arcsec=north,
                sep_arcsec=sep,
                alternative_arcsec=ordered[1][0],
                j=j,
                j_err=row["JAPERMAG3ERR"],
                ks=k,
                ks_err=row["KSAPERMAG3ERR"],
                j_minus_ks=j - k,
                mks_unextincted_assumption=k + 5 * log10(parallax / 100),
                merged_class=row["MERGEDCLASS"],
                pstar=row["PSTAR"],
                j_flags=row["JPPERRBITS"],
                ks_flags=row["KSPPERRBITS"],
            )
        )
    ps1 = ranked(star, load("j17_ps1"))
    distance, match, *_ = ps1[0]
    oid = match["objID"]
    detections = load("j17_ps1obs")
    measurements = []
    for r in sorted(detections, key=lambda r: float(r["obsTime"])):
        if r["objID"] != oid:
            continue
        x, y = offsets(star, r["ra"], r["dec"], r["obsTime"])
        measurements.append(
            dict(
                source_id=J17,
                ps1_id=oid,
                detect_id=r["detectID"],
                image_id=r["imageID"],
                mjd=r["obsTime"],
                band=" grizy"[int(r["filterID"])],
                east_arcsec=x,
                north_arcsec=y,
                sep_arcsec=hypot(x, y),
                raErr=r["raErr"],
                decErr=r["decErr"],
                psfChiSq=r["psfChiSq"],
                infoFlag=r["infoFlag"],
                infoFlag2=r["infoFlag2"],
                infoFlag3=r["infoFlag3"],
                ext_limit=bool(int(r["infoFlag"]) & 0x4000),
                on_burntool=bool(int(r["infoFlag2"]) & 0x20),
            )
        )
    if len(measurements) != int(match["nDetections"]):
        raise ValueError("Check associated PS1 detections")
    pairs = ps1_comparisons(detections, oid)
    target = next(x for x in pairs if x["is_target"])
    x, y = east_north(
        float(primary["ra"]), float(primary["dec"]), float(star["ra"]), float(star["dec"])
    )
    pa = degrees(atan2(x, y)) % 360
    summary = dict(
        source_id=J17,
        primary_id=PRIMARY,
        ps1_id=oid,
        primary_pa_deg_j2017_5=pa,
        ps1_nearest_arcsec=distance,
        ps1_next_arcsec=ps1[1][0],
        n_detections=len(measurements),
        n_ext_limit=sum(r["ext_limit"] for r in measurements),
        n_on_burntool=sum(r["on_burntool"] for r in measurements),
        ps1_z_y_minutes=target["minutes"],
        ps1_y_minus_z_pa_deg=target["pa_deg"],
        ps1_y_minus_z_arcsec=target["shift_arcsec"],
        n_comparisons=len(pairs) - 1,
        largest_reference_shift_arcsec=max(x["shift_arcsec"] for x in pairs if not x["is_target"]),
        parallax_assumption_mas=parallax,
        virac_sources=len(load("v17_virac")),
        virac_rejected=len(load("v17_reject")),
    )
    write(out, "j1726_alignment.csv", directions(root, field, target["pa_deg"]))
    write(out, "j1726_vhs.csv", estimates)
    write(out, "j1726_imaging.csv", measurements)
    write(out, "j1726_chromatic.csv", pairs)
    (out / "imaging.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out / "imaging_provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
