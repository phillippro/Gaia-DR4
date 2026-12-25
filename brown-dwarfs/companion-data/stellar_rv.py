"""Locate and test precision stellar RVs associated with both members of the pairs.

Keep reductions of the same data separate. A stellar RV fit tests the hypothesis
that the *star* produced an astrometric signal in a relative position series.
"""
import argparse
import math
from collections import defaultdict
from pathlib import Path
from urllib.parse import quote

import numpy as np

from inventory import read, save
from queries import catalog, query

VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source="
MIX = "602033301117138560"
TABLES = {
    "tal": ("J/MNRAS/484/L8", "stars", "table1", "Name", "RVcor"),
    "cls": ("J/ApJS/255/8", "table2", "table6", "CPS", "RVel"),
    "har": ("J/A%2bA/636/A74", "list", "rvbank", "Name", "DRVmlcnzp"),
    "har2": ("J/A%2bA/683/A125", "table1", "table4", "Target", "DRVmlcnzp"),
}


def viz(tab, rec, source, limit, extra="", fields="-out.all", targets=None):
    query(
        "rv_" + tab + "_" + rec,
        "vizier",
        url=VIZ + source + "&" + fields + "&-out.max=" + str(limit) + extra,
        group=targets,
        ext="tsv",
    )


def prepare():
    for tab, (cat, n, t, k, c) in TABLES.items():
        viz(tab, "ids", cat + "/" + n, {"tal": 5000, "cls": 750}.get(tab, 10000))
        viz(tab, "sample", cat + ("/" + t if tab in ("cls", "tal") else ""), 2)


def table(key):
    lines = Path("raw/rv_" + key + ".tsv").read_text(encoding="utf-8").splitlines()
    i = next(i for i, s in enumerate(lines) if s.startswith("recno\t"))
    fields = lines[i].split("\t")
    return [
        dict(zip(fields, [s.strip() for s in line.split("\t")]))
        for line in lines[i + 3 :]
        if line.strip() and line.strip()[0].isdigit()
    ]


def position(r):
    if "_RA" in r:
        return float(r["_RA"]), float(r["_DE"])
    x, y = r["RAJ2000"], r["DEJ2000"]
    if " " not in x:
        return float(x), float(y)

    def angle(u):
        a, b, c = map(float, u.split())
        return math.copysign(abs(a) + b / 60 + c / 3600, a)

    return angle(x) * 15, angle(y)


def matches():
    rows = []
    for key, (cat, n, tab, k, c) in TABLES.items():
        records = table(key + "_ids")
        valid = [r for r in records if r.get("RAJ2000") or r.get("_RA")]
        coords = np.array([position(r) for r in valid])
        for sid, s in catalog().items():
            ra, dec = float(s["ra"]), float(s["dec"])
            epoch = float(s["ref_epoch"])
            scale = np.cos(np.radians(dec))
            east = scale * 3600 * ((coords[:, 0] - ra + 180.0) % 360.0 - 180.0)
            north = 3600 * (coords[:, 1] - dec)
            now = np.hypot(east, north)
            dist = np.hypot(
                east + (epoch - 2000.0) * float(s["pmra"] or 0.0) / 1000.0,
                north + (epoch - 2000.0) * float(s["pmdec"] or 0.0) / 1000.0,
            )
            for i in np.flatnonzero(np.minimum(dist, now) < 10.0):
                r = valid[i]
                rows.append(
                    dict(
                        catalogue=key,
                        identifier=r[k],
                        source_id=sid,
                        name=s["name"],
                        role=s["role"],
                        G=s["phot_g_mean_mag"],
                        other=r.get("SName") or r.get("SimbadName"),
                        pm_in_dr4=bool(s["pmra"] and s["pmdec"]),
                        j2000_arcsec=dist[i] if s["pmra"] and s["pmdec"] else None,
                        catalogue_arcsec=now[i],
                        count=r.get("Nobs") or r.get("NRV") or r.get("Nrv"),
                        source_row=r["recno"],
                    )
                )
    return rows


def requests(rows):
    for key, (cat, n, tab, k, c) in TABLES.items():
        ids = sorted(set(r["identifier"] for r in rows if r["catalogue"] == key))
        if not ids:
            continue
        source_ids = [r["source_id"] for r in rows if r["catalogue"] == key]
        fields = (
            "-out=recno,"
            + k
            + ",BJD,"
            + c
            + ",e_"
            + c
            + (
                ",Flag,SNRDRS"
                if key.startswith("har")
                else ",Inst,ObID"
                if key == "cls"
                else ",S,H"
            )
        )
        viz(
            key,
            "times",
            cat + "/" + tab,
            25000,
            "&" + k + "=" + quote("=," + ",".join(ids), safe=",-"),
            fields,
            source_ids,
        )

    sel = sorted({r["source_id"] for r in rows})
    query(
        "rv_checkids",
        "gaia",
        "SELECT source_id,ra,dec,ref_epoch,pmra,pmdec,parallax,phot_g_mean_mag,radial_velocity FROM gaiadr3.gaia_source WHERE source_id in ("
        + ",".join(sel)
        + ")",
        group=sel,
    )


def identify(rows):
    previous = {r["source_id"]: r for r in read("raw/rv_checkids.csv")}
    lists = {k: {q["recno"]: q for q in table(k + "_ids")} for k in TABLES}
    winners = {}
    for r in rows:
        cat, sid, nm = r["catalogue"], r["source_id"], r["identifier"]
        p = previous.get(sid)
        r["use"] = False
        if not p:
            r.update(note="HIP 71898 is the primary, proximity alone is ambiguous")
            assert sid == "1669449084967779584"
            continue
        assert abs(float(p["phot_g_mean_mag"]) - float(r["G"])) < 0.2
        ra, de = position(lists[cat][r["source_row"]])
        d = float(p["ref_epoch"]) - 2000.0
        dx = 3600.0 * np.cos(np.radians(de)) * (ra - float(p["ra"])) + d * float(p["pmra"]) / 1000.0
        dy = 3600.0 * (de - float(p["dec"])) + d * float(p["pmdec"]) / 1000.0
        d0 = np.hypot(dx, dy)
        r.update(
            dr3_j2000_arcsec=d0,
            dr3_parallax=p["parallax"],
            use=True,
            note="name and DR3 position"
            if d0 < 1.0
            else "same stellar identifier in other reduction, verify coordinate epoch",
        )
        assert d0 < 1.0 or (cat == "har2" and nm == "GJ618.1"), (nm, d0)
        if sid == MIX:
            r.update(note="close binary EPIC 211432321, catalogue association only", use=False)
        assert (cat, nm) not in winners
        winners[cat, nm] = r
    save("results/stellar_matches.csv", rows)
    return winners


def exposures(ids):
    data = []
    for cat, (_, _, _, k, val) in TABLES.items():
        rows = table(cat + "_times")
        assert {x[k] for x in rows} == {n for s, n in ids if s == cat}
        for r in rows:
            obj = ids[cat, r[k]]
            day = float(r["BJD"])
            flag = int(float(r.get("Flag", "0") or "-1"))
            s = r["e_" + val]
            good = (
                flag == 0
                and bool(r[val])
                and bool(s)
                and float(s) > 0
                and np.isfinite(float(r[val]))
            )
            if cat == "tal":
                arm = "HIRES k" if day < 2453225 else "HIRES j"
            elif cat == "cls":
                arm = "APF" if r["Inst"] == "apf" else "HIRES " + r["Inst"]
            else:
                arm = "HARPS pre" if day < 2457174.5 else "HARPS post"
            data.append(
                dict(
                    source_id=obj["source_id"],
                    name=obj["name"],
                    catalogue=cat,
                    identifier=r[k],
                    record=r["recno"],
                    arm=arm,
                    single_source=obj["use"],
                    bjd=day,
                    rv_ms=r[val],
                    err_ms=s,
                    flag=flag,
                    valid=bool(good),
                )
            )
    # For each alternative reduction, count nearby times. A few pipeline
    # timestamps differ by ~70 s, so the count is a diagnostic, not a join.
    dates = defaultdict(list)
    for q in data:
        if q["valid"]:
            dates[q["source_id"], q["catalogue"], q["arm"]].append(q["bjd"])
    alt = {"har": "har2", "har2": "har", "tal": "cls", "cls": "tal"}
    from bisect import bisect_left

    for v in dates.values():
        v.sort()
    for r in data:
        t = r["bjd"]
        xs = dates.get((r["source_id"], alt[r["catalogue"]], r["arm"]), [])
        i = bisect_left(xs, t)
        ds = min((abs(x - t) * 86400 for x in xs[max(0, i - 1) : i + 1]), default=None)
        r.update(alt_distance_s=ds, alt_near=ds is not None and ds < 120.0)
    save("results/stellar_exposures.csv", data)
    return data


def nightly(data):
    from astropy.time import Time

    from orbits import JD

    dates = defaultdict(list)
    for r in data:
        if not r["valid"]:
            continue
        dates[r["source_id"], r["catalogue"], r["arm"], int(r["bjd"])].append(r)
    nights = []
    for (source, cat, arm, night), z in sorted(dates.items()):
        y = np.array([float(r["rv_ms"]) for r in z])
        s = np.array([float(r["err_ms"]) for r in z])
        mad = 1.4826 * np.median(abs(y - np.median(y)))
        # Use conservative night precision. Keep extreme nights
        # visible and explicitly separate these in the sensitivity check.
        nights.append(
            dict(
                source_id=source,
                name=z[0]["name"],
                catalogue=cat,
                arm=arm,
                identifier=z[0]["identifier"],
                single_source=source != MIX,
                night=night,
                n=len(z),
                bjd=np.median([r["bjd"] for r in z]),
                rv_ms=np.median(y),
                formal_ms=np.median(s),
                mad_ms=mad,
                span_ms=np.ptp(y),
                work_ms=max(np.median(s), mad),
            )
        )
    t = Time([r["bjd"] for r in nights], format="jd", scale="tdb").tcb.jd - JD
    series = defaultdict(list)
    for r, x in zip(nights, t):
        r["day"] = x
        series[r["source_id"], r["catalogue"], r["arm"]].append(r)
    out = []
    for (sid, cat, arm), z in series.items():
        y = np.array([r["rv_ms"] for r in z])
        spread = 1.4826 * np.median(abs(y - np.median(y)))
        for r in z:
            r.update(suspect=bool(r["span_ms"] > 500))
        rows = [r for r in data if (r["source_id"], r["catalogue"], r["arm"]) == (sid, cat, arm)]
        good = [r for r in rows if r["valid"]]
        out.append(
            dict(
                source_id=sid,
                name=z[0]["name"],
                catalogue=cat,
                arm=arm,
                single_source=sid != MIX,
                raw=len(rows),
                valid=len(good),
                alternative_near=sum(r["alt_near"] for r in good),
                nights=len(z),
                flagged=sum(r["suspect"] for r in z),
                span_yr=np.ptp([r["bjd"] for r in z]) / 365.25,
                range_ms=np.ptp(y),
                mad_ms=spread,
                median_error_ms=np.median([r["formal_ms"] for r in z]),
            )
        )
    save("results/stellar_nights.csv", nights)
    save("results/stellar_series.csv", out)
    return nights


def physical(shape, plx, t):
    from orbits import projected

    coef = np.array([float(shape[k]) for k in "AFBG"])
    period, e, phase = [float(shape[k]) for k in ("grid_day", "ecc", "phase")]
    v, K = projected(coef, t, period, e, phase, plx)
    grid = np.arange(256.0) / 256.0
    test = projected(coef, t[None, :], period, e, grid[:, None], plx)[0]
    return 1000.0 * v, 1000.0 * K, 1000.0 * test


def fit_series(sid, cat, shape, obs):
    from scipy.linalg import orth

    from orbits import nss, ordinary_rv

    t = np.array([r["day"] for r in obs])
    y = np.array([r["rv_ms"] for r in obs])
    err = np.array([r["work_ms"] for r in obs])
    good = np.array([not r["suspect"] for r in obs])
    arms = sorted({r["arm"] for r in obs})
    z = np.column_stack([[float(r["arm"] == a) for r in obs] for a in arms])
    trend = (t - np.mean(t)) / 365.25
    extra = nss(sid)
    if extra:
        q = ordinary_rv(
            t,
            float(extra["period"]),
            float(extra["eccentricity"]),
            float(extra["t_periastron"]),
            np.radians(float(extra["arg_periastron"])),
        )
        z = np.column_stack([z, q])
    plx = float(shape["parallax_mas"])
    v, K, grid = physical(shape, plx, t)
    for label, order, noise, keep in [
        ("line", 1, 100, good),
        ("large noise", 1, 300, good),
        ("quadratic", 2, 100, good),
        ("offsets", 0, 100, good),
        ("all dates", 1, 100, np.ones(len(t), bool)),
    ]:
        X = z if order == 0 else np.column_stack([z] + [trend ** i for i in range(1, order + 1)])
        w = keep / np.hypot(err, noise)
        Q = orth(w[:, None] * X)
        if sum(keep) - Q.shape[1] < 3:
            continue

        def resid(a):
            u = w * a
            return u - (u @ Q) @ Q.T

        a, b = resid(y), resid(v)
        h = b @ b
        cost = h - 2 * abs(a @ b)
        Z = resid(grid)
        losses = (Z * Z).sum(axis=1) - 2 * abs(Z @ a)
        # The chosen grid is for sensitivity to phase extrapolation only.
        em = float(a @ b / h) if h > 1.0e-12 else None
        yield dict(
            use=sid != MIX,
            source_id=shape["source_id"],
            name=shape["name"],
            reference_id=sid,
            reference=obs[0]["name"],
            catalogue=cat,
            window=shape["window"],
            model=label,
            n=sum(keep),
            dof=sum(keep) - Q.shape[1],
            arms=" | ".join(arms),
            floor_ms=noise,
            degree=order,
            nss_period_d=extra["period"] if extra else None,
            period_d=shape["grid_day"],
            ecc=shape["ecc"],
            phase=shape["phase"],
            axis_mas=shape["axis_mas"],
            relative_plx=plx,
            K_ms=K,
            vrange_ms=np.ptp(v[keep]),
            rms_ms=np.sqrt(np.mean((a[keep] / w[keep]) ** 2)),
            chi0=a @ a,
            predict_snr=math.sqrt(h),
            delta_chi=cost,
            cheaper_sign=1 if a @ b >= 0 else -1,
            multiplier=em,
            multiplier_se=1.0 / math.sqrt(h) if em is not None else None,
            phase_min_grid=min(losses),
            phase_max_grid=max(losses),
            phase_grid_count=len(losses),
            phase_fraction_gt25=np.mean(losses > 25.0),
        )


def models(nights):
    group = defaultdict(list)
    for r in nights:
        group[r["source_id"], r["catalogue"]].append(r)
    out = []
    for shape in read("input/prior_relative_shapes.csv"):
        for (sid, cat), obs in group.items():
            if shape["companion_id"] != sid:
                continue
            out.extend(fit_series(sid, cat, shape, obs))
    save("results/stellar_tests.csv", out)
    compact = []
    for r in out:
        if r["model"] != "line":
            continue
        others = {
            z["model"]: z["delta_chi"]
            for z in out
            if all(z[k] == r[k] for k in ("source_id", "catalogue", "window"))
        }
        brief = {
            k: r[k]
            for k in (
                "use",
                "source_id",
                "name",
                "reference_id",
                "reference",
                "catalogue",
                "window",
                "period_d",
                "n",
                "K_ms",
                "rms_ms",
                "delta_chi",
                "phase_min_grid",
                "phase_fraction_gt25",
            )
        }
        brief.update(
            large_noise=others.get("large noise"),
            quadratic=others.get("quadratic"),
            all_dates=others.get("all dates"),
        )
        compact.append(brief)
    save("results/stellar_summary.csv", compact)
    tests = []
    for sid in sorted(set(d["source_id"] for d in out)):
        rows = [d for d in out if d["source_id"] == sid and d["window"] == "short"]
        q = rows[0]

        def conservative(field, model=None):
            return min(x[field] for x in rows if not model or x["model"] == model)

        smallest = conservative("delta_chi")
        if not q["use"]:
            note = "Unresolved RV attribution in a close pair"
        elif q["K_ms"] < 0.01:
            note = "Template is face-on"
        elif smallest < 25.0:
            note = "Sensitive to trend model or noise"
        else:
            note = "Full fixed reflex on reference disfavoured"
        tests.append(
            dict(
                source_id=sid,
                name=q["name"],
                reference_id=q["reference_id"],
                reference=q["reference"],
                series=" | ".join(sorted(set(x["catalogue"] for x in rows))),
                period_d=q["period_d"],
                K_ms=q["K_ms"],
                nominal_min=conservative("delta_chi", "line"),
                min_tested=smallest,
                phase_min_100=conservative("phase_min_grid", "line"),
                phase_min_all=conservative("phase_min_grid"),
                ready=q["use"],
                assessment=note,
            )
        )
    save("results/stellar_screen.csv", tests)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prepare", action="store_true")
    ap.add_argument("--requests", action="store_true")
    args = ap.parse_args()
    if args.prepare:
        prepare()
        return
    rows = matches()
    if args.requests:
        requests(rows)
        return
    ids = identify(rows)
    records = exposures(ids)
    obs = nightly(records)
    models(obs)
    print(
        len(ids),
        "time series on",
        len({r["source_id"] for r in ids.values()}),
        "stars,",
        len(records),
        "rows incl. alternative reductions",
    )


if __name__ == "__main__":
    main()
