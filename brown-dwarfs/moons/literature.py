"""Cross-check companion identities and model mass scales with UltracoolSheet v2.1.0."""
import csv
import hashlib
import json
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import requests

from catalog import sep, table
from download import ROOT, chunks, digest, epochs, get, grouped_epochs, tap
from nearby import COLUMNS

ZENODO = "https://zenodo.org/records/15802304/files/UltracoolSheet%20-%20"
TABS = {
    "Main": "171cb74c5eaf5b9dfb8d3abddbb30649",
    "FundamentalProperties": "fd038232380bd40c7405992e414ae6ca",
    "Binaries": "f9ada4267311deae9d07b8ee80a014e0",
    "Triples%2B": "494fffdc4973ae5f75c7a2bcc33c9d12",
    "References": "4c28cedbbd50079f24c24706b5b13919",
}


def archive(root, offline=True):
    """These CSVs have no final newline. Check the original Zenodo digest."""
    files = []
    for name, md5 in TABS.items():
        url = ZENODO + name + ".csv?download=1"
        path = root / ("ucs_" + name.split("%")[0].lower() + ".csv")
        if not path.exists() and not offline:
            response = requests.get(url, timeout=(30, 300))
            response.raise_for_status()
            if hashlib.md5(response.content).hexdigest() != md5:
                raise ValueError("Check archive update for " + name)
            path.write_bytes(response.content)
        if hashlib.md5(path.read_bytes()).hexdigest() != md5:
            raise ValueError("Unexpected Zenodo file for " + name)
        with path.open(newline="") as f:
            n = sum(1 for r in csv.DictReader(f, strict=True))
        # Raw bytes have a published checksum. Retain the original acquisition
        # timestamp if this copy came from the portable snapshot.
        meta = path.with_suffix(".json")
        saved = json.loads(meta.read_text()) if meta.exists() else None
        timestamp = (
            saved["utc"]
            if saved
            else datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat()
        )
        row = dict(name=path.name, utc=timestamp, url=url, sha256=digest(path), md5=md5, rows=n)
        if saved is not None and row != saved:
            raise ValueError(f"Check catalogue metadata for {path}")
        if saved is None and not offline:
            meta.write_text(json.dumps(row, indent=2) + "\n")
        files.append(row)
    return files


def main_table(root):
    a = pd.read_csv(
        root / "ucs_main.csv", dtype={"sourceID_Gaia_DR3": str, "sourceID_Gaia_DR2": str}
    )
    return a


def companions(root):
    a = main_table(root)
    t = a[a.has_higher_mass_companion != "N"].copy().reset_index(drop=True)
    if len(t) != 262 or t.name.duplicated().any():
        raise ValueError("Unexpected companion sample")
    t["ra"] = t.ra_j2000_formula + 17.5 * t.pmra_formula / 3.6e6 / np.cos(
        np.deg2rad(t.dec_j2000_formula)
    )
    t["dec"] = t.dec_j2000_formula + 17.5 * t.pmdec_formula / 3.6e6
    t["radius"] = np.minimum(1200, 1.12 * t.sep_companion + 5.0)
    return t


def cones(t):
    for i, batch in enumerate(chunks(list(t.itertuples()), 36)):
        targets = [
            f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra:.8f},{r.dec:.8f},{r.radius/3600.:.9f}))"
            for r in batch
        ]
        q = (
            COLUMNS
            + " FROM gaiadr4.gaia_source WHERE ("
            + " OR ".join(targets)
            + ") AND parallax>=2 AND pmra*pmra+pmdec*pmdec>25"
        )
        yield "ucs_field" + str(i), tap(q)


def neighbours(t):
    keys = sorted(set(t.sourceID_Gaia_DR3.dropna()), key=int)
    for i, ids in enumerate(chunks(keys, 132)):
        q = (
            "SELECT dr3_source_id,source_id,angular_distance,magnitude_difference,probable_match "
            "FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN (" + ",".join(ids) + ")"
        )
        yield "ucs_dr3_" + str(i), tap(q)


def catalogs(root, offline=True):
    manifest = archive(root, offline)
    t = companions(root)
    samples = []
    for group in (cones(t), neighbours(t)):
        frames = []
        for key, url in group:
            manifest.append(get(root, key, url, offline))
            frames.append(table(root, key))
        samples.append(pd.concat(frames, ignore_index=True).drop_duplicates())
    sky, ident = samples
    if sky.source_id.duplicated().any():
        raise ValueError("Inconsistent Gaia overlaps")
    known = ident[ident.probable_match]
    if known.dr3_source_id.duplicated().any():
        raise ValueError("Ambiguous DR4 identifications")
    t["cross_id"] = t.sourceID_Gaia_DR3.map(known.set_index("dr3_source_id").source_id)
    f = table(root, "ucs_fundamentalproperties")
    byname = f.set_index("name", verify_integrity=True)
    for col in ["mass_evo", "mass_evo_err"]:
        t[col] = t.name.map(byname[col])
    return manifest, t, sky.reset_index(drop=True)


def align(t, sky):
    """Identify candidate sightlines. P denotes a DR3 link to the primary."""
    a = sky.ra.to_numpy()
    b = sky.dec.to_numpy()
    rows = []
    for r in t.itertuples():
        distance = sep(a, b, r.ra, r.dec)
        sub = sky.iloc[np.flatnonzero(distance < r.radius)].copy()
        sub["delta"] = distance[sub.index]
        sub["mg"] = sub.phot_g_mean_mag + 5 * np.log10(sub.parallax) - 10
        host = sub.loc[sub.source_id == r.cross_id]
        base = dict(
            ucs_name=r.name,
            primary=r.has_higher_mass_companion,
            literature_sep=r.sep_companion,
            astrometry=r.astrom_Gaia,
            dr3_id=r.sourceID_Gaia_DR3,
            dr4_link=r.cross_id,
            spt_opt=r.spt_opt,
            spt_ir=r.spt_ir,
            num_type=r.sptnum_formula,
            age=r.age_category,
            youth=r.youth_evidence,
            planet=r.exoplanet,
            evolutionary_mj=r.mass_evo,
            model_error_mj=r.mass_evo_err,
            field_matches=len(sub),
        )
        if r.astrom_Gaia == "O":
            candidates = sub.loc[sub.source_id == r.cross_id]
            hosts = sub.loc[sub.source_id != r.cross_id]
            route = "own"
        elif r.astrom_Gaia == "P" and not host.empty:
            candidates = sub.loc[sub.source_id != r.cross_id]
            hosts = host
            route = "primary"
        else:
            candidates = sub.loc[sub.delta < 1.0]
            hosts = sub
            route = "cone"
        matches = []
        for z in candidates.itertuples():
            if not np.isfinite(z.phot_g_mean_mag) or z.mg < 8.0:
                continue
            for h in hosts.itertuples():
                if z.source_id == h.source_id:
                    continue
                rho = sep(z.ra, z.dec, h.ra, h.dec)
                ds = abs(rho - r.sep_companion)
                if ds > max(1.2, 0.1 * r.sep_companion):
                    continue
                if z.delta > 1.0 and not (route == "primary" and h.delta < 1.0):
                    continue
                delta_p = abs(z.parallax - h.parallax)
                sig_p = np.hypot(z.parallax_error, h.parallax_error)
                dv = 4.74047 * np.hypot(z.pmra - h.pmra, z.pmdec - h.pmdec) / z.parallax
                sig = (
                    4.74047
                    * np.hypot(
                        np.hypot(z.pmra_error, h.pmra_error), np.hypot(z.pmdec_error, h.pmdec_error)
                    )
                    / z.parallax
                )
                au = rho * 1.0e3 / z.parallax
                if au <= 0:
                    continue
                motion = np.hypot(z.pmra, z.pmdec)
                if min(z.parallax / z.parallax_error, h.parallax / h.parallax_error) < 5:
                    flag = "low precision"
                elif delta_p > 0.05 * z.parallax + 3 * sig_p:
                    flag = "parallax"
                elif au > 10000:
                    flag = "wide"
                elif dv > 42.122 * np.sqrt(2.0 / au) + 3 * sig:
                    flag = "motion"
                elif route == "primary" and z.phot_g_mean_mag < h.phot_g_mean_mag - 1:
                    flag = "brightness"
                else:
                    flag = "consistent"
                matches.append(
                    dict(
                        source_id=z.source_id,
                        companion_id=h.source_id,
                        pair_check=flag,
                        route=route,
                        delta_arcsec=z.delta,
                        delta_ref_arcsec=h.delta,
                        sep_arcsec=rho,
                        projected_au=au,
                        parallax_mas=z.parallax,
                        g=z.phot_g_mean_mag,
                        mg=z.mg,
                        g_rp=z.phot_g_mean_mag - z.phot_rp_mean_mag,
                        ra=z.ra,
                        dec=z.dec,
                        ruwe=z.ruwe,
                        n_al=z.astrometric_n_good_obs_al,
                        ipd_multi=z.ipd_frac_multi_peak,
                        unreliable=z.unreliable_astrometry,
                        visibility=z.visibility_periods_used,
                        motion=motion,
                        delta_plx=delta_p,
                        sigma_plx=sig_p,
                        delta_velocity=dv,
                        sigma_velocity=sig,
                    )
                )
        if matches:
            m = sorted(
                matches,
                key=lambda x: (
                    x["pair_check"] != "consistent",
                    x["delta_arcsec"],
                    abs(x["sep_arcsec"] - r.sep_companion),
                    x["source_id"],
                ),
            )
            n = sum(x["pair_check"] == "consistent" for x in m)
            rows.append(dict(**base, **m[0], n_consistent=n))
        else:
            rows.append(dict(**base, route=route, pair_check="no match", n_consistent=0))
    return pd.DataFrame(rows)


VB = "4293315765165489536"
BC = "6326753222355963008"
BC2 = "6326753222355962880"
PAIR2 = "4914632365579875203"


def laboratory(t, sky, existing):
    from nearby import MAIN

    ledger = align(t, sky)
    # Include an independent entry for the other close component of G 124-62.
    # The DR3 source in this entry is a system identifier, not a new cross-ID.
    match = ledger[ledger.source_id == BC].iloc[0]
    other = sky.set_index("source_id").loc[BC2]
    inpair = sep(other.ra, other.dec, match.ra, match.dec)
    if not (0.15 < inpair < 0.55 and abs(other.parallax - match.parallax_mas) < 3):
        raise ValueError("G 124-62 BC identification needs review")
    # Its large differential motion may include orbital motion. This extra
    # entry is kept in the data-quality audit alone if sampling is sparse.
    faint = t[t.name == match.ucs_name].copy()
    faint["cross_id"] = BC2
    alt = align(faint, sky)
    alt["route"] = "other BC component"
    alt["dr4_link"] = None
    alt["dr3_id"] = None
    ledger = pd.concat([ledger, alt], ignore_index=True)
    sp = ledger.num_type
    host_candidate = (
        (sp >= 10)
        | ((sp >= 9) & ledger.evolutionary_mj.isna())
        | ((sp >= 7) & (ledger.youth != "N"))
        | ledger.planet.isin(["Y", "Y?"])
    )
    ledger["status"] = np.select(
        [
            ledger.source_id.isin(MAIN),
            ledger.source_id.isin(existing),
            ledger.source_id == VB,
            ~host_candidate,
            ledger.pair_check != "consistent",
        ],
        ["previous", "survey", "control", "other type", "pair not verified"],
        default="additional",
    )
    ledger.loc[ledger.source_id == BC2, "status"] = "companion audit"
    sheet = table(ROOT, "sheet_hosts")
    # Explicit identifications and mass scales are recorded before using
    # epoch astrometry. Review changes if archive identifiers change.
    selected = ledger.status.isin(["additional", "companion audit"])
    if len(ledger[selected]) != len(sheet) or set(ledger[selected].source_id) != set(
        sheet.source_id
    ):
        raise ValueError(
            "Review literature selections "
            + str(set(ledger[selected].source_id) ^ set(sheet.source_id))
        )
    data = ledger[selected].merge(sheet, on="source_id", validate="one_to_one", how="left")
    data["mass_for_sim_mj"] = data.mass_mj
    data["tmass_source"] = data.ucs_name
    data["primary_choice"] = True
    return ledger, data


def allids(ledger):
    use = ledger.status.isin(["additional", "control"])
    items = []
    for s in ledger[use].itertuples():
        items.extend([s.source_id, s.companion_id])
    if len(set(items)) != len(items) or len(items) != 24:
        raise ValueError("Companion order changed")
    return items


def gaia_queries(ids):
    from cool import XP

    pred = " WHERE source_id IN (" + ",".join(sorted(ids, key=int)) + ")"
    for key, query in [
        ("ucs_orbits", "SELECT * FROM gaiadr4.nss_two_body_orbit"),
        ("ucs_multiple", "SELECT * FROM gaiadr4.nss_multiple_orbits"),
        ("ucs_temp", XP),
    ]:
        yield key, tap(query + pred)
    flag_ids = "(" + ",".join(sorted(ids + [BC2], key=int)) + ")"
    yield "ucs_flags", tap(
        "SELECT source_id,has_epoch_astrometry FROM gaiadr4.all_source_flags WHERE source_id IN "
        + flag_ids
    )
    all_ids = "(" + ",".join(sorted([*ids, BC2, PAIR2], key=int)) + ")"
    q = f"SELECT * FROM gaiadr4.nss_resolved_pair WHERE source_id IN {all_ids} OR source_id_secondary IN {all_ids}"
    yield "ucs_resolved", tap(q)


def vb10(root, out, draws):
    """Negative control. This low-mass star is outside the candidate survey."""
    from epochs import YEAR, blocks, design, read_file, select
    from followup import differential
    from g196 import fits, simulations
    from search import Scan, reflex, tail
    from survey import NOISE, draw

    data = read_file(root / "ucs_epoch5.csv")[0]
    v, quality = select(data[data.source_id == VB], 2)
    ref, _ = select(data[data.source_id == "4293318823182081408"], 2)
    if quality != "single":
        raise ValueError("VB 10 control visits changed")
    diff, matrix = differential(v, ref)
    records = []
    day = 0.744 * YEAR
    p = day + 0.013 * YEAR * np.linspace(-1, 1, 257)
    j0 = len(p) // 2
    for label, z, x in [
        ("quadratic", v, design(v)),
        ("scan 3", v, design(v, harmonics=True)),
        ("differential", diff, matrix),
    ]:
        s = Scan(z, x, build=False)
        bank, map0, _, size, rank = fits(s, p, 4)
        ix = rank.argmax()
        expected = reflex(day, 6.4, 0.0779 * 1047.35, 169.0451334)
        rec = dict(
            source_id=VB,
            variant=label,
            n=len(z),
            day=day,
            halfwidth=0.013 * YEAR,
            expected_mas=expected,
            observed_mas=size[j0],
            peak_day=p[ix],
            peak_score=rank[ix],
            peak_mas=size[ix],
            max_mas=size.max(),
            rms_mas=s.rms,
            n_null=draws,
        )
        labels = blocks(s.t)
        shared = (int(VB), labels, labels.max() + 1)
        for law in NOISE:
            noise = draw(s, VB, shared, law, draws, stage=414)
            sims = simulations(s, bank, map0, noise)
            rec[law + "_band_fap"] = tail(sims[1], rank[ix])
            rec[law + "_upper95_mas"] = size.max() + np.quantile(sims[3], 0.95, method="higher")
        records.append(rec)
    pd.DataFrame(records).to_csv(out / "vb10.csv", index=False, float_format="%.10g")


def requests_for(ids):
    from download import DATALINK

    def alternate(s):
        return (
            DATALINK
            + "?RELEASE=Gaia+DR4&ID="
            + ",".join(s)
            + "&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA"
        )

    items = [
        ("ucs_epoch1", ids[4:8], epochs),
        ("ucs_epoch5", ids[20:24], grouped_epochs),
        ("ucs_extra", [BC2], epochs),
        ("ucs_single8", [ids[8]], epochs),
        ("ucs_dwarfs", ids[10:20:2], lambda s: grouped_epochs(s).replace(",", "%2C")),
        ("ucs_rset3", ids[17:20:2] + ids[9:17:2], grouped_epochs),
    ]
    for i in [0, 1]:
        data = ids[2 * i : 2 * i + 2]
        items.append((f"ucs_two{i}", data, alternate))
    return [(k, v, method(v)) for k, v, method in items]


def collect(root, known, offline):
    manifest, t, sky = catalogs(root, offline)
    ledger, add = laboratory(t, sky, known)
    ids = allids(ledger)
    for k, url in gaia_queries(ids):
        manifest.append(get(root, k, url, offline))
    flags = table(root, "ucs_flags")
    if sorted(flags.source_id) != sorted(ids + [BC2]) or not flags.has_epoch_astrometry.all():
        raise ValueError("Missing published astrometry for a requested source")
    groups = {}
    for key, sources, url in requests_for(ids):
        manifest.append(get(root, key, url, offline, sources))
        groups[key] = sources
    if sorted([sid for sources in groups.values() for sid in sources]) != sorted(ids + [BC2]):
        raise ValueError("Check every intended source and reference exactly once")
    return manifest, ledger, add, groups


def model_links(root, main):
    """Only attach an object's own DR3 link to an evolutionary estimate."""
    tab = main_table(root)
    f = table(root, "ucs_fundamentalproperties").set_index("name", verify_integrity=True)
    b = table(root, "ucs_binaries")
    triples = table(root, "ucs_triples")
    refs = table(root, "ucs_references")
    ref = dict(zip(refs.code_ref, refs.ADSkey_ref))
    tab = tab[(tab.astrom_Gaia == "O") & tab.sourceID_Gaia_DR3.notna()]
    note = tab[
        [
            "name",
            "sourceID_Gaia_DR3",
            "spt_opt",
            "spt_ir",
            "ref_discovery",
            "youth_evidence",
            "age_category",
            "designation_2mass",
            "literature_flag",
        ]
    ].copy()
    for key in ("mass_evo", "mass_evo_err", "lbol_flag", "evo_model_name"):
        note[key] = note.name.map(f[key])
    note["unresolved_multiple"] = note.name.isin(set(b.name) | set(triples.name))
    note["discovery_ads"] = note.ref_discovery.map(ref)
    note = note.rename(columns={"name": "ucs_name", "sourceID_Gaia_DR3": "dr3_id"})
    known = main.loc[
        main.dr3_id.notna(), ["source_id", "name", "dr3_id", "mass_for_sim_mj", "mass_basis"]
    ]
    return known.merge(note, on="dr3_id", how="inner", validate="many_to_many")


def process(root, out, main, offline, draws, inject=256):
    from cool import collect as spectra_sample
    from nearby import search_new, select_sample

    near = select_sample(root, main, offline)[4]
    xp = spectra_sample(root, main, near, offline)[4]
    known = set(main.source_id) | set(near.source_id) | set(xp.source_id)
    files, ledger, data, groups = collect(root, known, offline)
    (out / "ucs_provenance.json").write_text(json.dumps(files, indent=2) + "\n")
    ledger.to_csv(out / "ucs_screen.csv", index=False, float_format="%.10g")
    model_links(root, main).to_csv(out / "ucs_models.csv", index=False, float_format="%.10g")
    temperature = table(root, "ucs_temp")
    data.merge(temperature, on="source_id", how="left", validate="one_to_one")[
        [
            "source_id",
            "name",
            "teff_espucd",
            "teff_espucd_uncertainty",
            "flags_espucd",
            "youthindex_espucd",
        ]
    ].to_csv(out / "ucs_spectra.csv", index=False, float_format="%.10g")
    search_new(root, out, data, data, groups, 3890, 262, draws, "ucs", "literature", inject)
    vb10(root, out, draws)
