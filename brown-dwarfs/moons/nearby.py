"""Independent, reliability-selected nearby-pair extension to the catalogue survey."""
import json

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from catalog import PREVIOUS, sep, table
from download import ROOT, chunks, epochs, get, grouped_epochs, tap
from epochs import read_file, select
from followup import differential
from physical import cap_trials, coefficients
from robust import fit_band
from search import Scan, dark_mass, tail
from survey import NOISE, calibrate, model, prepare

BLOCK = 900
BASE = " ".join((ROOT / "nearby.adql").read_text().split())
COLUMNS, FILTER = BASE.split(" FROM ")
COUNT_QUERY = "SELECT COUNT(*) AS n,MIN(parallax) AS m,MAX(parallax) AS maxplx FROM " + FILTER
ID_QUERY = "SELECT source_id FROM " + FILTER
MAIN = set(PREVIOUS) | {"5353626573563200384", "6412596012148550528"}
MASS = 50.0


def archive(root, offline):
    files = [
        get(root, "near_count", tap(COUNT_QUERY), offline),
        get(root, "near_ids", tap(ID_QUERY) + "&MAXREC=100000", offline),
    ]
    count = table(root, "near_count").iloc[0]
    ids = sorted(table(root, "near_ids").source_id.tolist(), key=int)
    if len(ids) != len(set(ids)) or len(ids) != count.n:
        raise ValueError("Incomplete nearby Gaia identifier list")
    allzones = []
    for i, group in enumerate(chunks(ids, BLOCK)):
        q = COLUMNS + " FROM gaiadr4.gaia_source WHERE source_id IN (" + ",".join(group) + ")"
        files.append(get(root, f"zone{i}", tap(q), offline))
        zone = table(root, f"zone{i}")
        if sorted(zone.source_id, key=int) != group:
            raise ValueError(f"Missing or repeated DR4 IDs in zone {i}")
        allzones.append(zone)
    d = pd.concat(allzones, ignore_index=True).sort_values("source_id").reset_index(drop=True)
    np.testing.assert_allclose(
        [d.parallax.min(), d.parallax.max()], [count.m, count.maxplx], rtol=1.0e-10
    )
    good = (
        (~d.unreliable_astrometry)
        & (d.parallax >= 28)
        & (d.parallax >= 5 * d.parallax_error)
        & (d.pmra ** 2 + d.pmdec ** 2 > 400)
    )
    if not good.all():
        raise ValueError("Release or selection changed")
    return files, d


def pair_screen(d, existing, targets=None):
    """Generous parallax/motion screen, retaining all companion choices in the audit."""
    d = d.copy().reset_index(drop=True)
    d["mg"] = d.phot_g_mean_mag + 5 * np.log10(d.parallax) - 10
    d["colour"] = d.phot_g_mean_mag - d.phot_rp_mean_mag
    d["pm"] = np.hypot(d.pmra, d.pmdec)
    a, b = np.deg2rad(d.ra.to_numpy()), np.deg2rad(d.dec.to_numpy())
    u = np.column_stack([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)])
    tree = cKDTree(u)
    cand = d[
        (d.parallax >= 100 / 3)
        & (d.mg >= 16.5)
        & ((d.colour >= 1.35) | d.colour.isna())
        & (d.pm >= 30)
    ]
    if targets is not None:
        cand = d[d.source_id.isin(targets)]
        if len(cand) != len(set(targets)):
            raise ValueError("Missing cool candidates")
    pairs = []
    for t in cand.itertuples():
        i = t.Index
        radius = 2 * np.sin(np.deg2rad(10 * t.parallax / 3600.0) / 2)
        for j in tree.query_ball_point(u[i], radius):
            if i == j:
                continue
            h = d.iloc[j]
            theta = sep(t.ra, t.dec, h.ra, h.dec)
            dp = abs(t.parallax - h.parallax)
            ep = np.hypot(t.parallax_error, h.parallax_error)
            if dp > 0.05 * t.parallax + 3 * ep:
                continue
            au = theta * 1000 / t.parallax
            dv = 4.74047 * np.hypot(t.pmra - h.pmra, t.pmdec - h.pmdec) / t.parallax
            ev = (
                4.74047
                * np.hypot(
                    np.hypot(t.pmra_error, t.pmdec_error), np.hypot(h.pmra_error, h.pmdec_error)
                )
                / t.parallax
            )
            if not (0 < au <= 10000 and dv <= 42.122 * np.sqrt(2 / au) + 3 * ev):
                continue
            sid = t.source_id
            status = "additional"
            if sid in existing:
                status = "survey"
            elif sid in MAIN or h.source_id in MAIN:
                status = "previous"
            pairs.append(
                dict(
                    source_id=sid,
                    companion_id=h.source_id,
                    status=status,
                    name=existing.get(sid, PREVIOUS.get(sid, "DR4 " + sid)),
                    ra=t.ra,
                    dec=t.dec,
                    parallax_mas=t.parallax,
                    g=t.phot_g_mean_mag,
                    mg=t.mg,
                    g_rp=t.colour,
                    teff=t.teff,
                    ruwe=t.ruwe,
                    sep_arcsec=theta,
                    projected_au=au,
                    mg_other=h.mg,
                    motion=t.pm,
                    delta_plx=dp,
                    sigma_plx=ep,
                    delta_velocity=dv,
                    sigma_velocity=ev,
                    ipd_multi=t.ipd_frac_multi_peak,
                    visibility=t.visibility_periods_used,
                    n_al=t.astrometric_n_good_obs_al,
                )
            )
    ledger = pd.DataFrame(pairs).sort_values(["source_id", "sep_arcsec", "companion_id"])
    ledger["primary_choice"] = ~ledger.duplicated("source_id")
    return ledger, len(cand)


# Split the high-visit pair into single-source requests because the archive
# can drop the larger combined response. Preserve the retrieval order.
EPOCH_GROUPS = {
    "epoch_near0": [
        "5606193224898464128",
        "5606193224901780992",
        "531859307943635200",
        "531859307943635328",
    ],
    "epoch_near1": ["1857525389328342784"],
    "epoch_near2": ["6150200345317455232", "6150200345317455872"],
    "epoch_near3": ["1857525458053641344"],
}


def requests_for(added):
    ids = {k for c in ("source_id", "companion_id") for k in added[c]}
    if sorted(sid for group in EPOCH_GROUPS.values() for sid in group) != sorted(ids):
        raise ValueError("Review nearby pair assignments")
    mapping = EPOCH_GROUPS
    both = (
        mapping["epoch_near0"]
        + mapping["epoch_near1"]
        + mapping["epoch_near3"]
        + mapping["epoch_near2"]
    )
    q = (
        "SELECT n.source_id,n.dr3_source_id,n.probable_match,n.angular_distance, tm.original_ext_source_id "
        "FROM gaiadr4.dr3_neighbourhood AS n LEFT OUTER JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS tm "
        "ON n.dr3_source_id=tm.source_id WHERE n.source_id IN (" + ",".join(both) + ")"
    )
    queries = {"near2mass": tap(q)}
    for key, cat in [
        ("near_orbits", "nss_two_body_orbit"),
        ("near_multiple", "nss_multiple_orbits"),
    ]:
        q = (
            f"SELECT * FROM gaiadr4.{cat} WHERE source_id IN ("
            + ",".join(sorted(ids, key=int))
            + ")"
        )
        queries[key] = tap(q)
    return mapping, queries


def select_sample(root, main, offline):
    manifests, d = archive(root, offline)
    ledger, n = pair_screen(d, dict(zip(main.source_id, main.name)))
    lookup = {
        "1857525389328342784": "G 210-26 B",
        "531859307943635200": "LSR J0124+6819 faint source",
        "5606193224898464128": "2MASS J07111405-3001156",
        "6150200345317455872": "HD 107692 faint companion",
    }
    for sid, label in lookup.items():
        ledger.loc[ledger.source_id == sid, "name"] = label
    add = ledger[(ledger.status == "additional") & ledger.primary_choice].copy()
    mapping, queries = requests_for(add)
    for key, url in queries.items():
        manifests.append(get(root, key, url, offline))
    match = table(root, "near2mass")
    tm = match[match.probable_match].set_index("source_id").original_ext_source_id
    keys = ",".join("'" + k + "'" for k in sorted(tm.dropna().unique()))
    manifests.append(
        get(
            root,
            "tm_colors",
            tap("SELECT * FROM gaiadr1.tmass_original_valid WHERE designation IN (" + keys + ")"),
            offline,
        )
    )
    for key in ["source", "companion"]:
        ledger["tmass_" + key] = ledger[key + "_id"].map(tm)
    for key, ids in mapping.items():
        url = epochs(ids)
        if key == "epoch_near3":
            url = grouped_epochs(ids)
        manifests.append(get(root, key, url, offline, ids))
    return manifests, d, ledger, n, add, mapping


def infrared(root, d, added, links_key="near2mass", colour_key="tm_colors"):
    """Check probable DR3/2MASS IDs at the infrared observing date.

    Propagate linear proper motion only. The residual includes parallax and
    systematic offsets. A 2MASS U flag marks a limit, not a measured colour.
    """
    links = table(root, links_key)
    # A secondary DR3 match can also appear for the same DR4 identifier.
    if links[links.probable_match].source_id.duplicated().any():
        raise ValueError("Multiple probable DR3 counterparts")
    links = (
        links.sort_values("probable_match", ascending=False)
        .drop_duplicates("source_id")
        .set_index("source_id", verify_integrity=True)
    )
    tm = table(root, colour_key).set_index("designation", verify_integrity=True)
    ids = sorted(set(added.source_id) | set(added.companion_id), key=int)
    rows = []
    for t in d.set_index("source_id").loc[ids].itertuples():
        sid = t.Index
        r = links.loc[sid]
        row = dict(
            source_id=sid,
            role="target" if sid in set(added.source_id) else "reference",
            probable_match=r.probable_match,
            dr3_source_id=r.dr3_source_id,
        )
        if r.probable_match and pd.notna(r.original_ext_source_id):
            designation = r.original_ext_source_id
            a = tm.loc[designation]
            dt = (a.j_date - 2451545.0) / 365.25 - 17.5
            ra = t.ra + dt * t.pmra / (3600000 * np.cos(np.deg2rad(t.dec)))
            dec = t.dec + dt * t.pmdec / 3600000
            delta = sep(ra, dec, a.ra, a.dec)
            row.update(
                tmass=designation,
                ph_qual=a.ph_qual,
                delta_arcsec=delta,
                j_mag=a.j_m if a.ph_qual[0] in "ABCD" else np.nan,
                ks_mag=a.ks_m,
                ks_error=a.ks_msigcom,
                absolute_ks=a.ks_m + 5 * np.log10(t.parallax) - 10,
            )
        rows.append(row)
    return pd.DataFrame(rows)


def process(root, out, main, offline, draws, inject=256):
    manifests, d, ledger, n, add, mapping = select_sample(root, main, offline)
    (out / "near_provenance.json").write_text(json.dumps(manifests, indent=2) + "\n")
    infrared(root, d, add).to_csv(out / "near_infrared.csv", index=False, float_format="%.10g")
    search_new(root, out, ledger, add, mapping, len(d), n, draws, "near", "nearby", inject)


def load_selection(root, add, mapping, prefix, tier):
    data, counts, blends = [], {}, {}
    for key, ids in mapping.items():
        a, b, c = read_file(root / (key + ".csv"))
        data.append(a)
        counts.update(b)
        blends.update(c)
        for sid in ids:
            counts.setdefault(sid, 0)
            blends.setdefault(sid, 0)
    visits = pd.concat(data, ignore_index=True).sort_values(["source_id", "day"])
    if visits.duplicated(["source_id", "transit_id"]).any():
        raise ValueError("Duplicate Gaia transit")
    tables = [table(root, prefix + "_orbits"), table(root, prefix + "_multiple")]
    catalog = pd.concat([r for r in tables if len(r)] or tables[:1])
    catalog = (
        catalog.sort_values(["source_id", "solution_type"])
        .drop_duplicates("source_id")
        .set_index("source_id")
    )
    meta = add.assign(
        tier=tier,
        pair_check=add.get("pair_check", "consistent"),
        ucdc_system=np.nan,
        mass_for_sim_mj=add.get("mass_for_sim_mj", MASS),
        nss_period=add.source_id.map(catalog.period).astype(float),
    )
    audit, samples, shared = prepare(meta, visits, counts, blends, catalog)
    return meta, visits, catalog, audit, samples, shared


def search_new(root, out, ledger, add, mapping, n_parent, n, draws, prefix, tier, inject):
    """Apply both full-grid searches, reference diagnostics and injections."""
    from population import single

    ledger.to_csv(out / (prefix + "_pairs.csv"), index=False, float_format="%.10g")
    meta, visits, catalog, audit, samples, shared = load_selection(root, add, mapping, prefix, tier)
    audit.to_csv(out / (prefix + "_visits.csv"), index=False, float_format="%.10g")
    trials = {"open": {}, "limited": {}}
    records = []
    profiles = []
    for t in meta.itertuples():
        sid = t.source_id
        if sid not in samples:
            continue
        s = model(samples[sid])
        bins = np.floor(150 * np.log10(s.period)).astype(int)
        order = np.argsort(-s.stat)
        k = np.sort(order[np.unique(bins[order], return_index=True)[1]])
        profiles.append(
            pd.DataFrame(
                dict(source_id=sid, period_d=s.period[k], score=s.stat[k], alpha_mas=s.alpha[k])
            )
        )
        mass = t.mass_for_sim_mj
        limit, limited, val = fit_band(s, mass, t.parallax_mas)
        trials["open"][sid] = calibrate(s, sid, shared[sid], draws, root / "null")
        trials["limited"][sid] = cap_trials(
            s, sid, shared[sid], limit, coefficients(s), draws, root / "capped"
        )
        for mode, j in [("open", s.stat.argmax()), ("limited", limited)]:
            axis = min(limit[j], s.alpha[j]) if mode == "limited" else s.alpha[j]
            record = dict(
                source_id=sid,
                name=t.name,
                test=mode,
                grid_day=s.period[j],
                score=s.stat[j] if mode == "open" else val,
                alpha_mas=axis,
                free_alpha_mas=s.alpha[j],
                at_cap=mode == "limited" and s.alpha[j] >= limit[j],
                parallax_mas=t.parallax_mas,
                rms0_mas=s.rms,
                assumed_host_mj=mass,
                dark_mj=dark_mass(s.period[j], axis, mass, t.parallax_mas),
                n_null=draws,
            )
            # Keep the reference and difference explicitly separate from the
            # calibrated discovery tests. A blended or sparse reference can fail.
            r = visits[visits.source_id == t.companion_id].sort_values("day")
            r, ref_select = select(r, 2)
            record["reference_selection"] = ref_select
            orbit = None
            if t.companion_id in catalog.index:
                o = catalog.loc[t.companion_id]
                if np.isfinite([o.period, o.eccentricity, o.t_periastron]).all():
                    orbit = (o.period, o.eccentricity, o.t_periastron)
                    record["ref_orbit_d"] = o.period
            try:
                if not len(r):
                    raise ValueError("no reference visits")
                z, matrix = differential(samples[sid][0], r.reset_index(drop=True), orbit)
                record["matched"] = len(z)
                if len(z) >= 20:
                    fit = Scan(z, matrix, build=False).fixed(s.period[j])
                    record.update(diff_score=fit["score"], diff_alpha_mas=fit["alpha_mas"])
            except ValueError as exc:
                record["matched"] = np.nan
                record["reference_selection"] = str(exc)
            records.append(record)
        print(tier, t.name, records[-1]["grid_day"], records[-1]["score"], flush=True)
    for r in records:
        group = trials[r["test"]]
        for k in NOISE:
            null = np.maximum.reduce([a[k] for a in group.values()])
            r[k + "_fap"] = tail(group[r["source_id"]][k], r["score"])
            r[k + "_additional"] = tail(null, r["score"])
    pd.concat(profiles).to_csv(out / (prefix + "_envelopes.csv"), index=False, float_format="%.10g")
    pd.DataFrame(records).to_csv(out / (prefix + "_search.csv"), index=False, float_format="%.10g")
    cuts = {
        k: tuple(
            float(
                np.quantile(
                    np.maximum.reduce([a[k] for a in trials[mode].values()]), 0.99, method="higher"
                )
            )
            for mode in ("open", "limited")
        )
        for k in NOISE
    }
    cache = root / "coarse"
    cache.mkdir(exist_ok=True, parents=True)
    grid = [
        single(t, model(samples[t.source_id]), shared[t.source_id], inject, cuts, cache)
        for t in meta.itertuples()
        if t.source_id in samples
    ]
    pd.concat(grid).to_csv(out / (prefix + "_population.csv"), index=False, float_format="%.10g")
    summary = dict(
        parent_sources=n_parent,
        candidate_sources=n,
        distinct_pairs=len(
            {tuple(sorted([r.source_id, r.companion_id])) for r in ledger.itertuples()}
        ),
        matched_components=ledger.source_id.nunique(),
        disposition=ledger[ledger.primary_choice].status.value_counts().to_dict(),
        n_new_series=len(samples),
        n_new_visits=sum(len(s[0]) for s in samples.values()),
        n_null=draws,
        cut_open_limited=cuts,
        n_inject=inject,
    )
    (out / (prefix + "_summary.json")).write_text(json.dumps(summary, indent=2) + "\n")
