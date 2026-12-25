"""Fetch the DR4 and UCDC input catalogues and selected epoch astrometry.

All names are relative to this project. In offline mode check the byte manifest
and never make a network request. Save the archive queries for independent audit.
"""
import argparse
import csv
import hashlib
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import parse_qsl, urlencode

import requests

ROOT = Path(__file__).resolve().parent
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
DATALINK = "https://gea.esac.esa.int/data-server/data"
GAVO = "https://dc.g-vo.org/tap/sync"
COLS = (
    "source_id,ra,ra_error,dec,dec_error,ref_epoch,parallax,parallax_error,pmra,pmra_error,"
    "pmdec,pmdec_error,phot_g_mean_mag,phot_rp_mean_mag,astrometric_n_good_obs_al,"
    "visibility_periods_used,ruwe,unreliable_astrometry,astrometric_excess_noise,"
    "ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,astrometric_params,radial_velocity,"
    "rv_used_in_astrometry,teff,b"
)
ORBIT = (
    "SELECT * FROM gaiadr4.resolved_pair_orbit WHERE mass_primary<0.080 " "OR mass_secondary<0.080"
)


def tap(q, server=GAIA):
    return server + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))


def epochs(ids):
    return (
        DATALINK + "?ID=" + ",".join(ids) + "&RELEASE=Gaia+DR4&RETRIEVAL_TYPE="
        "EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA"
    )


def grouped_epochs(ids):
    # Equivalent DataLink ordering for alternate batches.
    return (
        DATALINK
        + "?RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID="
        + ",".join(ids)
        + "&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA"
    )


def rows(path):
    with path.open(newline="") as f:
        yield from csv.DictReader(f, strict=True)


def cone(positions):
    regions = [
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x},{y},0.00555556))" for x, y in positions
    ]
    return tap(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE " + " OR ".join(regions))


def predict(row, use_dr3):
    ra, dec, ep, u, v = (float(row[x]) for x in ("ra", "dec", "epoch", "pmra", "pmdec"))
    dt = 1.5 if use_dr3 else 2017.5 - ep
    alpha = ra + dt * u / (3600000 * math.cos(math.radians(dec)))
    return f"{alpha:.8f}", f"{dec + dt*v/3600000:.8f}"


def chunks(sequence, n):
    for start in range(0, len(sequence), n):
        yield sequence[start : start + n]


def catalogs(root):
    yield "ucdc", tap("SELECT * FROM ucdc.main", GAVO)
    yield "orbits", tap(ORBIT)
    q = " ".join((ROOT / "nss.adql").read_text().split()).replace(", ", ",")
    yield "nss_quality", tap(q)
    orbs = list(rows(root / "orbits.csv"))
    oids = sorted({r[s] for r in orbs for s in ("source_id", "source_id_secondary")}, key=int)
    yield "orbit_sources", tap(
        f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN (" + ",".join(oids) + ")"
    )
    ucdc = list(rows(root / "ucdc.csv"))
    ids = sorted({r["source_id"] for r in ucdc if r["source_id"]}, key=int)
    good = set()
    for j, subset in enumerate(chunks(ids, 135)):
        query = (
            "SELECT n.dr3_source_id,n.angular_distance,n.magnitude_difference,n.probable_match,"
            + ",".join("s." + c for c in COLS.split(","))
            + " FROM gaiadr4.dr3_neighbourhood AS n JOIN gaiadr4.gaia_source AS s "
            "ON s.source_id=n.source_id WHERE n.dr3_source_id IN (" + ",".join(subset) + ")"
        )
        yield f"ucdc_match{j}", tap(query)
        good.update(
            r["dr3_source_id"]
            for r in rows(root / f"ucdc_match{j}.csv")
            if r["probable_match"] == "true"
        )
    missing = sorted(
        (r for r in ucdc if not r["source_id"]), key=lambda r: (int(r["sys_num"]), r["short_name"])
    )
    for j, batch in enumerate(chunks(missing, 29)):
        yield f"ucdc_cone{j}", cone([predict(r, False) for r in batch])
    other = sorted(
        (r for r in ucdc if r["source_id"] and r["source_id"] not in good),
        key=lambda r: r["source_id"],
    )
    if other:
        yield "ucdc_fallback", cone([predict(r, True) for r in other])

    verify = (
        "1669449084967071872,5398663566250727680,2940856402123426176,"
        "1176717792386251520,1176717792386251648,6439125097427143808,6439125097428575360"
    )
    yield "verify_cones", tap(
        f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({verify})"
    )
    groups = batches()
    selected = [
        sid
        for name, ids in groups.items()
        if name.startswith(("epoch_ucdc", "epoch_cone", "epoch_nss"))
        for sid in ids
    ]
    selected.extend([groups["epoch_orbit"][1], groups["epoch_scrpair"][1]])
    for key, name in [
        ("inner_orbits", "nss_two_body_orbit"),
        ("inner_masses", "nss_masses"),
        ("inner_multiple", "nss_multiple_orbits"),
    ]:
        yield key, tap(f"SELECT * FROM gaiadr4.{name} WHERE source_id IN ({','.join(selected)})")

    pair_ids = ",".join(selected)
    yield "resolved_ms", tap(
        "SELECT * FROM gaiadr4.nss_resolved_pair WHERE source_id IN ("
        + pair_ids
        + ",6439125097427143808,5302788969816553600) OR "
        "source_id_secondary IN (" + pair_ids + ")"
    )


def batches():
    result = {}
    for r in rows(ROOT / "inputs.csv"):
        result.setdefault(r["batch"], []).append(r["source_id"])
    flat = [sid for ids in result.values() for sid in ids]
    if len(set(flat)) != len(flat) or not all(x.isdigit() for x in flat):
        raise ValueError("Bad or duplicated ID")
    return result


def check(path, ids=None):
    if not path.stat().st_size or not path.read_bytes().endswith(b"\n"):
        raise ValueError(f"Empty or truncated input {path}")
    seen = set()
    n = 0
    for r in rows(path):
        n += 1
        id_only = set(r) == {"source_id"} and (r["source_id"] or "").isdigit()
        census = set(r) == {"n", "lo"} and (r["n"] or "").isdigit()
        published = (
            set(r) == {"source_id", "has_epoch_astrometry"}
            and (r["source_id"] or "").isdigit()
            and r["has_epoch_astrometry"] in ("true", "false")
        )
        if None in r or None in r.values() or (len(r) < 3 and not (id_only or census or published)):
            raise ValueError(f"Malformed CSV {path} row {n}")
        if ids:
            if r.get("source_id") not in ids or not r.get("transit_id", "").isdigit():
                raise ValueError(f"Unexpected ID in {path}")
            seen.add(r["source_id"])
    if ids and not seen:
        raise ValueError(f"No sources returned for {path}")
    return n, sorted(set(ids or []) - seen)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def get(root, key, url, offline, ids=None):
    path = root / (key + ".csv")
    meta = path.with_suffix(".json")
    previous = None
    if meta.exists():
        previous = json.loads(meta.read_text())
        if previous["sha256"] != digest(path) or previous["url"] != url:
            raise ValueError(f"Input or query changed for {path}. Use a fresh directory.")
    elif offline:
        raise FileNotFoundError(f"Missing manifest entry {meta}")
    if not path.exists():
        print("Downloading", key, flush=True)
        for attempt in range(4):
            try:
                if url.startswith(GAIA + "?") and len(url) > 6000:
                    response = requests.post(
                        GAIA, data=parse_qsl(url.split("?", 1)[1]), timeout=(30, 600)
                    )
                else:
                    response = requests.get(url, timeout=(30, 600))
                response.raise_for_status()
                temp = path.with_suffix(".part")
                temp.write_bytes(response.content)
                check(temp, ids)
                temp.replace(path)
                break
            except (requests.RequestException, ValueError, csv.Error):
                if attempt == 3:
                    raise
                time.sleep(5 * 2 ** attempt)
    n, missing = check(path, ids)
    # Preserve acquisition time across a copy or ZIP extraction.
    timestamp = (
        previous["utc"]
        if previous
        else datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat()
    )
    info = dict(
        name=path.name, utc=timestamp, url=url, sha256=digest(path), rows=n, missing_ids=missing
    )
    if previous is not None and info != previous:
        raise ValueError(f"Input metadata no longer matches {path}")
    if previous is None:
        meta.write_text(json.dumps(info, indent=2) + "\n")
    if missing:
        print(key, "no returned epochs for", missing)
    return info


def fetch(root, offline=False, tables_only=False):
    root.mkdir(exist_ok=True, parents=True)
    files = [get(root, key, url, offline) for key, url in catalogs(root)]
    if not tables_only:
        for key, ids in batches().items():
            files.append(get(root, key, epochs(ids), offline, ids))
    return files


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / "observed")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--tables-only", action="store_true")
    parser.add_argument(
        "--main-only",
        action="store_true",
        help="Skip the supplementary primary and control samples",
    )
    opt = parser.parse_args()
    manifest = fetch(opt.cache, opt.offline, opt.tables_only)
    if not opt.tables_only and not opt.main_only:
        from catalog import targets
        from cool import collect
        from crowding import files as imaging_files
        from fields import field_files
        from j1726 import files as j17_files
        from long_checks import HOSTS
        from nearby import select_sample
        from neighbour_flux import files as neighbour_files
        from photometry import files as photometry_files
        from references import files as reference_files

        manifest.append(get(opt.cache, "hosts_long", epochs(HOSTS), opt.offline, HOSTS))
        manifest.extend(field_files(opt.cache, opt.offline))
        manifest.extend(photometry_files(opt.cache, opt.offline))
        manifest.extend(reference_files(opt.cache, opt.offline))
        manifest.extend(j17_files(opt.cache, opt.offline))
        manifest.extend(imaging_files(opt.cache, opt.offline))
        manifest.extend(neighbour_files(opt.cache, opt.offline))
        targets_main = targets(opt.cache)
        extra = select_sample(opt.cache, targets_main, opt.offline)
        manifest.extend(extra[0])
        spectra = collect(opt.cache, targets_main, extra[4], opt.offline)
        manifest.extend(spectra[0])
        from literature import collect as literature

        known = set(targets_main.source_id) | set(extra[4].source_id) | set(spectra[4].source_id)
        sheet = literature(opt.cache, known, opt.offline)
        manifest.extend(sheet[0])
        from members import fetch as members

        manifest.extend(
            members(opt.cache, opt.offline, [targets_main, extra[4], spectra[4], sheet[2]])
        )
        from paired_astrometry import reference

        manifest.append(reference(opt.cache, opt.offline))
        from resolved import fetch as comparison_stars

        manifest.extend(comparison_stars(opt.cache, opt.offline))
        from additional import fetch as extra_pairs

        manifest.extend(extra_pairs(opt.cache, opt.offline))
    print(f"Verified {len(manifest)} responses, {sum(f['rows'] for f in manifest)} rows")
