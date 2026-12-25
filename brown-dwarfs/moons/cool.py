"""Independent selection by Gaia RP spectral temperature.

Only an extra screen for candidate hosts. ESP-UCD temperatures and quality
flags are observables from a spectral fit, not evidence for dynamical masses.
"""
import json

import numpy as np
import pandas as pd

from catalog import table
from download import chunks, get, tap
from nearby import BLOCK, COLUMNS

COUNT = "SELECT COUNT(*) AS n,MIN(teff_espucd) AS lo FROM gaiadr4.ap_xp WHERE teff_espucd < 2100"
XP = "SELECT source_id,teff_espucd,teff_espucd_uncertainty,youthindex_espucd,flags_espucd FROM gaiadr4.ap_xp"
SPECTRA = XP + " WHERE teff_espucd < 2100"


def catalog(root, offline=True):
    files = [get(root, "espcount", tap(COUNT), offline), get(root, "cold", tap(SPECTRA), offline)]
    x = table(root, "cold")
    rec = table(root, "espcount").iloc[0]
    if not (x.source_id.nunique() == len(x) == rec.n and x.teff_espucd.min() == rec.lo):
        raise ValueError("Incomplete XP table")
    stars = []
    for i, ids in enumerate(chunks(sorted(x.source_id, key=int), BLOCK)):
        q = COLUMNS + " FROM gaiadr4.gaia_source WHERE source_id IN (" + ",".join(ids) + ")"
        files.append(get(root, f"cold_s{i}", tap(q), offline))
        zone = table(root, f"cold_s{i}")
        if zone.source_id.duplicated().any() or not set(zone.source_id) <= set(ids):
            raise ValueError("Unexpected source ID")
        stars.append(zone)
    d = x.merge(
        pd.concat(stars, ignore_index=True), on="source_id", how="left", validate="one_to_one"
    )
    d["mg"] = d.phot_g_mean_mag + 5 * np.log10(d.parallax.where(d.parallax > 0)) - 10
    d["speed"] = np.hypot(d.pmra, d.pmdec)
    return files, d.sort_values("source_id").reset_index(drop=True)


def disposition(d):
    tests = [
        ("no DR4 position", d.ra.isna()),
        ("lower XP quality", d.flags_espucd > 2),
        ("parallax", ~((d.parallax >= 10) & (d.parallax >= 5 * d.parallax_error))),
        ("motion", ~(d.speed >= 30)),
        ("unreliable astrometry", ~(d.unreliable_astrometry == False)),
        ("absolute magnitude", ~(d.mg >= 15.5)),
    ]
    return np.select(
        [mask.to_numpy(bool) for _, mask in tests], [key for key, _ in tests], default="selected"
    )


def queries(d):
    absent = sorted(d.loc[d.ra.isna(), "source_id"], key=int)
    if absent:
        q = (
            "SELECT source_id,ra,dec,parallax,pmra,pmdec FROM gaiadr4.gaia_source WHERE source_id IN ("
            + ",".join(absent)
            + ")"
        )
        yield "cold_missing", tap(q), []
    a = d.loc[disposition(d) == "selected"].sort_values("source_id")
    for i, rows in enumerate(chunks(list(a.itertuples()), 40)):
        regions = [
            f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{t.ra:.8f},{t.dec:.8f},{(10*t.parallax+.01)/3600.:.9f}))"
            for t in rows
        ]
        q = (
            COLUMNS
            + " FROM gaiadr4.gaia_source WHERE ("
            + " OR ".join(regions)
            + ") AND parallax>=8 AND parallax>=5*parallax_error AND pmra*pmra+pmdec*pmdec>400 AND unreliable_astrometry='false'"
        )
        yield f"cold_field{i}", tap(q), [r.source_id for r in rows]


def fields(root, d, offline):
    files, frames = [], []
    for key, url, ids in queries(d):
        files.append(get(root, key, url, offline))
        data = table(root, key)
        # Require a positive self-match for every cone. Also check missing
        # Gaia source rows with a direct second query by identifier.
        if not ids:
            if len(data):
                raise ValueError("Inconsistent missing DR4 positions")
            continue
        if not set(ids) <= set(data.source_id) or data.source_id.duplicated().any():
            raise ValueError("Missing or duplicate self-match in " + key)
        frames.append(data)
    sky = pd.concat(frames, ignore_index=True).drop_duplicates()
    if sky.source_id.duplicated().any():
        raise ValueError("Inconsistent overlapping field entries")
    return files, sky


def match(d, sky, main, near):
    from nearby import pair_screen

    names = dict(zip(main.source_id, main.name))
    names.update(zip(near.source_id, near.name))
    ids = d.loc[disposition(d) == "selected", "source_id"]
    ledger, n = pair_screen(sky, names, ids)
    active = (ledger.status == "survey") & ledger.source_id.isin(near.source_id)
    ledger.loc[active, "status"] = "nearby"
    cols = [
        "source_id",
        "teff_espucd",
        "teff_espucd_uncertainty",
        "flags_espucd",
        "youthindex_espucd",
    ]
    ledger = ledger.merge(d[cols], on="source_id", how="left", validate="many_to_one")
    return ledger, n


def make_batches(add):
    mapping = {}
    known = set()
    for p in add.sort_values("source_id").itertuples():
        ids = [sid for sid in (p.source_id, p.companion_id) if sid not in known]
        if ids:
            mapping[f"epoch_xp{len(mapping)}"] = ids
            known.update(ids)
    return mapping


def requests_for(add):
    from download import DATALINK, epochs, grouped_epochs

    batches = make_batches(add)
    requests = {}
    for key, ids in batches.items():
        if key == "epoch_xp0":
            # The combined request repeatedly ended with an empty response.
            for i, sid in enumerate(ids):
                requests[f"xp0_single{i}"] = ([sid], epochs([sid]))
        elif key in ("epoch_xp1", "epoch_xp3"):
            ids = ids[::-1]
            url = (
                DATALINK
                + "?RELEASE=Gaia+DR4&ID="
                + ",".join(ids)
                + "&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA"
            )
            requests[key] = (ids, url)
        else:
            requests[key] = (ids, grouped_epochs(ids))
    return requests


def tables(add, main, near):
    ids = sorted(set(add.source_id) | set(add.companion_id), key=int)
    prev = sorted(set(main.source_id) | set(near.source_id), key=int)
    pred = " WHERE source_id IN (" + ",".join(ids) + ")"
    tm = (
        "SELECT n.source_id,n.dr3_source_id,n.probable_match,tm.original_ext_source_id "
        "FROM gaiadr4.dr3_neighbourhood AS n LEFT OUTER JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS tm "
        "ON n.dr3_source_id=tm.source_id WHERE n.source_id IN (" + ",".join(ids) + ")"
    )
    return {
        "xp_orbits": tap("SELECT * FROM gaiadr4.nss_two_body_orbit" + pred),
        "xp_multiple": tap("SELECT * FROM gaiadr4.nss_multiple_orbits" + pred),
        "xp_tmass": tap(tm),
        "espsample": tap(XP + " WHERE source_id IN (" + ",".join(prev) + ")"),
    }


def collect(root, main, near, offline):
    files, d = catalog(root, offline)
    field_files, sky = fields(root, d, offline)
    files.extend(field_files)
    ledger, n = match(d, sky, main, near)
    use = (ledger.status == "additional") & ledger.primary_choice
    add = ledger[use].copy()
    for key, url in tables(add, main, near).items():
        files.append(get(root, key, url, offline))
    tm = table(root, "xp_tmass")
    ident = (
        tm[tm.probable_match].set_index("source_id", verify_integrity=True).original_ext_source_id
    )
    names = sorted(set(ident.dropna()))
    q = (
        "SELECT * FROM gaiadr1.tmass_original_valid WHERE designation IN ('"
        + "','".join(names)
        + "')"
    )
    files.append(get(root, "xp_colors", tap(q), offline))
    for role in ("source", "companion"):
        ledger["tmass_" + role] = ledger[role + "_id"].map(ident)
    known = ledger.tmass_source.notna() & (ledger.status == "additional")
    ledger.loc[known, "name"] = "2MASS J" + ledger.loc[known, "tmass_source"]
    add = ledger[use].copy()
    groups = {}
    for key, (ids, url) in requests_for(add).items():
        files.append(get(root, key, url, offline, ids))
        groups[key] = ids
    return files, d, ledger, n, add, groups


def process(root, out, main, offline, draws, inject=256):
    from nearby import infrared, search_new

    near = table(out, "near_visits")
    files, d, ledger, n, add, groups = collect(root, main, near, offline)
    (out / "xp_provenance.json").write_text(json.dumps(files, indent=2) + "\n")
    sky = pd.concat([table(root, key) for key, url, ids in queries(d) if ids]).drop_duplicates(
        "source_id"
    )
    ir = infrared(root, sky, add, "xp_tmass", "xp_colors")
    ir.to_csv(out / "xp_infrared.csv", index=False, float_format="%.10g")
    d["state"] = disposition(d)
    d["paired"] = d.source_id.isin(ledger.source_id)
    d[["source_id", "state", "paired", "teff_espucd", "flags_espucd"]].to_csv(
        out / "xp_screen.csv", index=False
    )
    # Preserve missing spectra for targets already tested by other routes.
    selected = pd.concat(
        [main[["source_id", "name"]], near[["source_id", "name"]], add[["source_id", "name"]]],
        ignore_index=True,
    )
    columns = [
        "source_id",
        "teff_espucd",
        "teff_espucd_uncertainty",
        "flags_espucd",
        "youthindex_espucd",
    ]
    extra = d.loc[d.source_id.isin(add.source_id), columns]
    spectra = pd.concat([table(root, "espsample"), extra], ignore_index=True)
    rows = selected.merge(spectra, on="source_id", how="left", validate="one_to_one")
    rows.to_csv(out / "spectra.csv", index=False, float_format="%.10g")
    search_new(root, out, ledger, add, groups, len(d), n, draws, "xp", "RP spectrum", inject)
