"""Pointing leads, with archive, date and instrument. Not component identifications."""
import json
import math
from collections import defaultdict
from datetime import datetime, timedelta
from pathlib import Path

from inventory import read, save
from queries import catalog

TODAY = "2026-12-24"
MJD0 = datetime(1858, 11, 17)
SEARCH_RADIUS = 30.0
NEAR = 5.0
GROUPS = ["ESO raw", "ESO reduced", "KOA", "HST", "JWST", "Gemini", "CFHT"]


def date(mjd):
    return (MJD0 + timedelta(days=float(mjd))).isoformat()[:10]


def obs(
    tag, inst, kind, name, key, mjd, ra, dec, t="", setup="", prog="", level="", release="", qa=""
):
    if not ra or not dec or not mjd:
        return None
    return (
        tag,
        str(inst),
        kind,
        (name or "").strip(),
        str(key),
        float(mjd),
        float(ra),
        float(dec),
        float(t or 0),
        str(setup or ""),
        prog,
        level,
        str(release or "")[:10],
        qa,
    )


def decode(key, r):
    if key.startswith("es_"):
        if key.endswith("_science"):
            dp = r["dp_type"].split(",")[0]
            candidate_sky = (
                r["prog_id"] == "089.C-0494(B)"
                and r["instrument"] == "NAOS+CONICA"
                and dp == "SKY"
                and float(r["exposure"]) >= 90
                and r["object"] == "2MASS_J05253876"
            )
            if not candidate_sky and dp not in [
                "OBJECT",
                "STAR",
                "OTHER",
                "SCIENCE",
                "SCIENCE_OBJECT",
                "STD",
            ]:
                return None
            flag = r["dp_tech"].upper()
            inst = r["instrument"]
            typ = (
                "image"
                if flag.startswith(("IMAGE", "POLARIMETRY", "CORONOGRAPHY"))
                else "cube"
                if "IFU" in flag
                else "fringes"
                if inst in ("GRAVITY", "PIONIER", "MATISSE", "AMBER")
                else "spectrum"
            )
            return obs(
                "ESO raw",
                inst,
                typ,
                r["object"] or r["target"],
                r["dp_id"],
                r["mjd_obs"],
                r["ra"],
                r["dec"],
                r["exposure"],
                ("SKY midpoint" if candidate_sky else (r["ins_mode"] or r["dp_tech"])),
                r["prog_id"],
                "raw",
                r["release_date"],
            )
        return obs(
            "ESO reduced",
            r["instrument_name"],
            r["dataproduct_type"],
            r["target_name"],
            r["dp_id"],
            r["t_min"],
            r["s_ra"],
            r["s_dec"],
            r["t_exptime"],
            r["obs_collection"],
            r["proposal_id"],
            "reduced",
            r["obs_release_date"],
        )
    if key.startswith("k_"):
        if r["koaimtyp"].lower() != "object":
            return None
        n = key.split("_")[1].upper()
        ext = r["koaid"].split(".")[0]
        typ = (
            "image"
            if n in ["NIRC", "NIRC2"] or ext in ["NC", "OI"]
            else "cube"
            if n in ["OSIRIS", "KCWI"]
            else "spectrum"
        )
        name = (r.get("object", "") or r.get("targname", "")).strip()
        if name.lower() in ["dark", "darks", "flat", "bias"]:
            return None
        return obs(
            "KOA",
            n,
            typ,
            name,
            r["koaid"],
            r.get("mjd_obs") or r.get("mjd"),
            r["ra"],
            r["dec"],
            r["elaptime"],
            r.get("filter", "") or r.get("obsmode", ""),
            r.get("progid", ""),
            "exposure",
        )
    if key.startswith("gem_"):
        if r["observation_type"] != "OBJECT" or not r["ut_datetime"]:
            return None
        dat = (datetime.fromisoformat(r["ut_datetime"][:19]) - MJD0).total_seconds() / 86400.0
        typ = (
            "cube"
            if "IFU" in str(r.get("types"))
            else "spectrum"
            if "SPECT" in str(r.get("types"))
            else "image"
        )
        return obs(
            "Gemini",
            r["instrument"],
            typ,
            r.get("object"),
            r["name"],
            dat,
            r["ra"],
            r["dec"],
            r["exposure_time"],
            r["filter_name"],
            r["program_id"],
            r["processing"],
            r.get("release"),
            r.get("qa_state"),
        )
    if key.startswith(("hr_", "mast_")):
        return obs(
            r["obs_collection"],
            r["instrument_name"],
            r["dataproduct_type"],
            r["target_name"],
            r["obs_id"],
            r["t_min"],
            r["s_ra"],
            r["s_dec"],
            r["t_exptime"],
            "",
            "",
            r["calib_level"],
        )
    raise ValueError(key)


def point(cat, sid, mjd, ra, dec):
    r = cat[sid]
    dt = 2000 + (mjd - 51544.5) / 365.25 - float(r["ref_epoch"])
    dra = ((ra - float(r["ra"]) + 180) % 360 - 180) * 3600 * math.cos(math.radians(float(r["dec"])))
    dde = (dec - float(r["dec"])) * 3600
    return math.hypot(
        dra - 0.001 * float(r["pmra"] or 0) * dt, dde - 0.001 * float(r["pmdec"] or 0) * dt
    )


def parse(sources, allow_partial=False):
    stats = []
    checks = defaultdict(set)
    patterns = {
        "Gemini": "gem_*.json",
        "ESO raw": "es_*_science.json",
        "ESO reduced": "es_*_reduced.json",
        "KOA": "k_*.json",
        "CFHT": "hr_*.json",
        "MAST": "mast_*.json",
    }
    # A science exposure, cube or catalogue product is counted only once for
    # each source. Overlapping requests and the same exposure near both members
    # remain traceable. Product counts from different archives are never added.
    for service, pattern in patterns.items():
        for p in sorted(Path("queries").glob(pattern)):
            m = json.loads(p.read_text())
            key = m["key"]
            path = Path(m["path"])
            if key in ("gem_007", "gem_008", "gem_007_1998", "gem_008_1998"):
                continue
            if key in ["mast_03", "mast_10"]:
                assert read("raw/check_" + key + ".csv") == [dict(total="0")]
                dataset = []
            elif not path.exists() and allow_partial:
                continue
            elif path.suffix == ".json":
                dataset = json.loads(path.read_text())
                assert isinstance(dataset, list) and len(dataset) < (
                    2000 if key.count("_") == 2 else 500
                ), key
            else:
                assert path.stat().st_size > 0
                dataset = read(path)
                assert len(dataset) < m["limit"] and all(None not in r for r in dataset), key
            queried = set(m["targets"])
            ids = set(queried)
            # Include each associated member even near the edge of a query field.
            for k in queried:
                ids.update(sources[k]["links"].split("|"))
            ids.discard("")
            used = near = 0
            for r in dataset:
                v = decode(key, r)
                if v is None:
                    continue
                tag, inst, kind, name, prod, mjd, ra, dec, t, mode, proposal, level, release, qa = v
                if not (30000 < mjd <= 63000) or not math.isfinite(ra + dec):
                    continue
                used += 1
                off = sorted((point(sources, s, mjd, ra, dec), s) for s in ids)
                if off[0][0] > SEARCH_RADIUS:
                    continue
                near += 1
                utc = date(mjd)
                for arc, sid in off:
                    if arc > SEARCH_RADIUS:
                        break
                    item = (tag, prod, inst, kind, level)
                    if item in checks[sid]:
                        continue
                    checks[sid].add(item)
                    yield dict(
                        source_id=sid,
                        archive=tag,
                        instrument=inst,
                        kind=kind,
                        date=utc,
                        object=name,
                        mode=mode,
                        program=proposal,
                        level=level,
                        key=key,
                        product=prod,
                        mjd=mjd,
                        offset=arc,
                        closest=(off[0][1] == sid),
                        within5=arc <= NEAR,
                        nearby_sources=sum(q[0] <= NEAR for q in off),
                        exposure=t,
                        public="unverified"
                        if not release
                        else ("future" if release > TODAY else "released"),
                        qa=qa,
                    )
            stats.append(
                dict(
                    query=key,
                    archive=service,
                    n_targets=len(queried),
                    records=len(dataset),
                    science=used,
                    within30=near,
                )
            )
    save("results/pointing_queries.csv", stats)


def reduce_days(allow_partial=False):
    sources = catalog()
    grouped = defaultdict(list)
    for v in parse(sources, allow_partial):
        k = tuple(
            v[s]
            for s in [
                "source_id",
                "archive",
                "instrument",
                "kind",
                "date",
                "object",
                "program",
                "public",
            ]
        )
        grouped[k].append(v)
    rows = []
    for k, g in sorted(grouped.items()):
        g.sort(key=lambda q: q["offset"])
        best = g[0]
        rows.append(
            dict(
                zip(
                    [
                        "source_id",
                        "archive",
                        "instrument",
                        "kind",
                        "date",
                        "object",
                        "program",
                        "release",
                    ],
                    k,
                ),
                name=sources[k[0]]["name"] or "Gaia DR4 " + k[0],
                closest_arcsec=round(best["offset"], 4),
                any_within5=any(v["within5"] for v in g),
                n_within5=sum(v["within5"] for v in g),
                any_closest=any(v["closest"] for v in g),
                blended_pointing=best["nearby_sources"] > 1,
                products=len(g),
                longest_s=round(max(v["exposure"] for v in g), 3),
                query=best["key"],
                example=best["product"],
                modes="|".join(sorted({str(v["mode"] or "") for v in g})),
                levels="|".join(sorted({str(v["level"] or "") for v in g})),
                qa="|".join(sorted({str(v["qa"] or "") for v in g})),
            )
        )
    save("results/pointings.csv", rows)
    print(
        "Grouped leads",
        len(rows),
        "Sources within 30 arcsec",
        len(set(r["source_id"] for r in rows)),
    )
    return rows


def keylabel(r):
    return r["archive"].replace("ESO reduced", "ESO IDP") + "/" + r["instrument"]


def group_summary(rows):
    out = []
    by = defaultdict(list)
    for r in rows:
        by[(r["source_id"], r["archive"], r["instrument"], r["kind"])].append(r)
    for (sid, arc, inst, kind), g in sorted(by.items()):
        nights = {v["date"] for v in g}
        close = [v for v in g if v["any_within5"]]
        active = [v for v in close if v["release"] != "future" and v["any_closest"]]
        out.append(
            dict(
                source_id=sid,
                name=g[0]["name"],
                archive=arc,
                instrument=inst,
                kind=kind,
                days_30=len(nights),
                days_5=len(set(v["date"] for v in close)),
                nearest_days_5=len(set(v["date"] for v in active)),
                first=min(nights),
                last=max(nights),
                products_30=sum(v["products"] for v in g),
                closest_arcsec=min(v["closest_arcsec"] for v in g),
                max_exposure_s=max(v["longest_s"] for v in g),
                names="|".join(sorted(set(v["object"] or "" for v in g)))[:600],
            )
        )
    save("results/coverage.csv", out)
    return out


if __name__ == "__main__":
    group_summary(reduce_days())
