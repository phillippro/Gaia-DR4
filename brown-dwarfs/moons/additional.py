"""Check the faint Gaia resolved pairs outside the main candidate cuts.

Keep the photometrically selected supplement and the MROnly controls distinct
from the main sample. No catalogue mass flagged MROnly is used as a known mass.
"""
import argparse
import json
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from catalog import PREVIOUS, nss, sep, table
from download import ROOT, epochs, get, grouped_epochs, rows, tap
from epochs import read_file, select
from literature import main_table
from long_sensitivity import WINDOWS, correct, measured, with_known_orbit
from orbit_limit import basis, calibrate
from resolved import contrast
from search import reflex
from survey import N_NULL, NOISE, model, prepare
from survey_shapes import jobs_for


def batches():
    groups = defaultdict(list)
    for r in rows(ROOT / "additional_ids.csv"):
        groups[r["batch"]].append(r["source_id"])
    flat = [x for ids in groups.values() for x in ids]
    if len(set(flat)) != len(flat) or not all(x.isdigit() for x in flat):
        raise ValueError("Check supplementary identifiers")
    return groups


def requests():
    groups = batches()
    keys = ",".join(x for ids in groups.values() for x in ids)
    for tag, q in [
        (
            "temperatures",
            "SELECT source_id,teff_espucd,teff_espucd_uncertainty,youthindex_espucd,flags_espucd FROM gaiadr4.ap_xp",
        ),
        ("orbits", "SELECT * FROM gaiadr4.nss_two_body_orbit"),
        ("multiple", "SELECT * FROM gaiadr4.nss_multiple_orbits"),
        ("masses", "SELECT * FROM gaiadr4.nss_masses"),
        ("catalogue", "SELECT source_id,has_epoch_astrometry FROM gaiadr4.all_source_flags"),
    ]:
        yield "more_" + tag, tap(q + " WHERE source_id IN (" + keys + ")"), None
    tm = (
        "SELECT n.source_id,n.dr3_source_id,n.probable_match,n.angular_distance,tm.original_ext_source_id "
        "FROM gaiadr4.dr3_neighbourhood AS n LEFT OUTER JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS tm "
        "ON n.dr3_source_id=tm.source_id WHERE n.source_id IN (" + keys + ")"
    )
    yield "more_dr3", tap(tm), None
    for key, ids in groups.items():
        query = grouped_epochs if key in {"more_epochs6", "more_epochs7ab"} else epochs
        # Match the successful DataLink request order recorded in the manifest.
        requested = ids[::-1] if key == "more_epochs2b" else ids
        yield key, query(requested), requested


def fetch(root, offline):
    return [get(root, key, url, offline, ids) for key, url, ids in requests()]


def relation(sid, ref, a, b, plx):
    """Pair consistency rule identical to the main survey."""
    distance = sep(a.ra, a.dec, b.ra, b.dec)
    projected = 1000.0 * distance / plx
    dp = abs(a.parallax - b.parallax)
    ep = np.hypot(a.parallax_error, b.parallax_error)
    dv = 4.74047 * np.hypot(a.pmra - b.pmra, a.pmdec - b.pmdec) / plx
    ev = (
        4.74047
        * np.sqrt(sum(t * t for t in (a.pmra_error, a.pmdec_error, b.pmra_error, b.pmdec_error)))
        / plx
    )
    if not np.isfinite([distance, projected, dp, ep, dv, ev, plx]).all() or min(distance, plx) <= 0:
        quality = "unverified"
    elif dp > 0.05 * plx + 3 * ep:
        quality = "parallax"
    elif dv > 42.122 * np.sqrt(2.0 / projected) + 3 * ev:
        quality = "motion"
    elif projected > 10000:
        quality = "very wide"
    else:
        quality = "consistent"
    return dict(
        source_id=sid,
        companion_id=ref,
        pair_check=quality,
        sep_arcsec=distance,
        projected_au=projected,
        parallax_mas=plx,
        diff_plx_mas=dp,
        dv_kms=dv,
        dv_err=ev,
        ra=a.ra,
        dec=a.dec,
        g=a.phot_g_mean_mag,
        abs_g=a.phot_g_mean_mag + 5 * np.log10(plx) - 10.0,
        g_rp=a.phot_g_mean_mag - a.phot_rp_mean_mag,
        unreliable=a.unreliable_astrometry,
        ruwe=a.ruwe,
        multi_percent=a.ipd_frac_multi_peak,
    )


def selection(root, out):
    """Derive new photometric candidates without examining epoch residuals.

    Keep all relation rows including alternatives within triple systems.
    Select a consistent reference, then the nearest one. For MROnly pairs
    screen every nominal component below 0.080 solar masses separately.
    """
    old = table(out, "companions")
    prior = set(old.source_id)
    phot, _ = nss(root)
    phot = phot[phot.consistent & ~phot.id1.isin(PREVIOUS)]
    known = set()
    stars = []
    edges = []
    for _, r in phot.iterrows():
        if not any(r["mg" + j] > 16 and r["id" + j] not in prior for j in ("1", "2")):
            continue
        known.update([r.id1, r.id2])
        edges.append((r.id1, r.id2))
        for j, k in [("1", "2"), ("2", "1")]:
            sid, ref = r["id" + j], r["id" + k]
            if sid in prior or not r["mg" + j] > 16:
                continue
            get_star = lambda which: pd.Series(
                {col[:-1]: r[col] for col in r.index if col.endswith(which)}
            )
            rec = relation(sid, ref, get_star(j), get_star(k), r.plx)
            rec.update(
                sample="photometric",
                solution=r.solution_type,
                flags=str(r["flags"]),
                nominal_only_solar=np.nan,
                catalogue_period=np.nan,
            )
            stars.append(rec)
    already = {r["source_id"] for r in stars}
    dyn = table(root, "orbits")
    ids = table(root, "orbit_sources").set_index("source_id")
    for r in dyn.itertuples():
        if r.source_id in prior or "MROnly" not in str(r.flag):
            continue
        pair = (r.source_id, r.source_id_secondary)
        known.update(pair)
        edges.append(pair)
        for sid, ref, mass in [(*pair, r.mass_primary), (*pair[::-1], r.mass_secondary)]:
            if mass >= 0.080 or sid in prior:
                continue
            if sid in already:
                for star in stars:
                    if star["source_id"] == sid and star["companion_id"] == ref:
                        star.update(nominal_only_solar=mass, catalogue_period=r.period)
                continue
            rec = relation(sid, ref, ids.loc[sid], ids.loc[ref], r.parallax)
            rec.update(
                sample="mass-ratio control",
                solution="resolved_pair_orbit",
                flags=r.flag,
                nominal_only_solar=mass,
                catalogue_period=r.period,
            )
            stars.append(rec)
    if len(known) != 82 or len(already) != 42 or known.intersection(prior | set(old.companion_id)):
        raise ValueError("Supplemental sample overlap or mismatch")
    if known != {sid for group in batches().values() for sid in group}:
        raise ValueError("Rebuild supplemental observing list")
    systems = {sid: {sid} for sid in known}
    for u, v in edges:
        joint = systems[u] | systems[v]
        for sid in joint:
            systems[sid] = joint
    tags = table(root, "more_catalogue").set_index("source_id", verify_integrity=True)
    if set(tags.index) != known or not tags.has_epoch_astrometry.all():
        raise ValueError("Check published astrometry")
    xp = table(root, "more_temperatures").set_index("source_id", verify_integrity=True)
    dr3 = table(root, "more_dr3")
    dr3 = dr3[dr3.probable_match].set_index("source_id", verify_integrity=True)
    ucs = main_table(root)
    names = ucs[(ucs.astrom_Gaia == "O") & ucs.sourceID_Gaia_DR3.isin(dr3.dr3_source_id)]
    names = names.set_index("sourceID_Gaia_DR3", verify_integrity=True)
    for r in stars:
        sid = r["source_id"]
        group = min(systems[sid], key=int)
        r.update(group_id=group, member_count=len(systems[sid]), name="DR4 " + sid)
        if sid in dr3.index:
            key = dr3.loc[sid, "dr3_source_id"]
            r.update(dr3_source_id=key, tmass_link=dr3.loc[sid, "original_ext_source_id"])
            if key in names.index:
                t = names.loc[key]
                r.update(name=t["name"], spt_opt=t.spt_opt, spt_ir=t.spt_ir)
        if sid in xp.index:
            r.update(xp.loc[sid].to_dict())
    links = pd.DataFrame(stars)
    links["consistent"] = links.pair_check == "consistent"
    links = links.sort_values(
        ["source_id", "consistent", "sep_arcsec", "companion_id"],
        ascending=[True, False, True, True],
    ).reset_index(drop=True)
    links["selected"] = ~links.source_id.duplicated()
    chosen = links[links.selected].copy().reset_index(drop=True)
    return links, chosen


def data_for(root, out, n, save=True):
    links, chosen = selection(root, out)
    if save:
        links.to_csv(out / "additional_links.csv", index=False, float_format="%.10g")
    frames = []
    counts, blends = {}, {}
    for key, ids in batches().items():
        f, raw, b = read_file(root / (key + ".csv"))
        if set(raw) != set(ids):
            raise ValueError("Missing Gaia source in " + key)
        counts.update(raw)
        blends.update(b)
        frames.append(f)
    visits = pd.concat(frames, ignore_index=True).sort_values(["source_id", "day"])
    if visits.duplicated(["source_id", "transit_id"]).any():
        raise ValueError("Repeated supplementary visits")
    tables = [table(root, "more_orbits"), table(root, "more_multiple")]
    orbits = (
        pd.concat(tables).sort_values(["source_id", "solution_type"]).drop_duplicates("source_id")
    )
    orbits = orbits[orbits.solution_type.str.contains("Orbi|AstroSpectro")].set_index("source_id")
    chosen["nss_period"] = chosen.source_id.map(orbits.period)
    # No component mass supplied by these catalogue flags is treated as reliable.
    chosen["mass_for_sim_mj"] = 50.0
    chosen["tier"] = chosen["sample"]
    chosen["ucdc_system"] = chosen.group_id
    audit, samples, groups = prepare(chosen, visits, counts, blends, orbits)
    ledger = chosen.drop(columns=["ucdc_system", "tier"]).merge(
        audit.drop(columns=["name", "tier"]), on="source_id", validate="one_to_one"
    )
    if save:
        ledger.to_csv(out / "additional_sources.csv", index=False, float_format="%.10g")
    jobs = []
    for t in chosen.sort_values("source_id").to_dict("records"):
        sid, ref = t["source_id"], t["companion_id"]
        if sid not in samples:
            continue
        source = with_known_orbit(samples[sid], sid, orbits)
        order = 1 if ref in orbits.index and orbits.loc[ref].period > 300 else 2
        orbit = None
        if ref in orbits.index:
            o = orbits.loc[ref]
            order = 3 if "Jerk" in o.solution_type else order
            orbit = (o.period, o.eccentricity, o.t_periastron)
        d, state = select(visits[visits.source_id == ref], order)
        reference = (d.reset_index(drop=True), order, orbit, state)
        jobs.append((root, t, source, groups[sid], n, reference))
    return ledger, jobs


def search_one(job):
    """Same catalogue-conditioned 3-window statistic as for the 93 primary hosts."""
    from types import SimpleNamespace

    root, t, sample, group, n, ref_data = job
    t = SimpleNamespace(**t)
    sid, ref = t.source_id, t.companion_id
    records = []
    for w in WINDOWS:
        row, sims = measured(root, t, sample, group, w, n)
        row.update(
            companion_id=ref, reference_visits=len(ref_data[0]), reference_choice=ref_data[3]
        )
        frames = {sid: sample[0], ref: ref_data[0]}
        options = {sid: sample[1:], ref: ref_data[1:3]}
        info = contrast(frames, options, sid, ref, {"selected": row["grid_day"]})
        row.update(info)
        records.append((row, sims))
    print(
        "Additional comparison",
        t.name,
        [round(float(r["score"]), 3) for r, _ in records],
        flush=True,
    )
    return records


def combined_core(root, out, meta, samples, shared, offline, n):
    """Replay the original circular maximum for the joint trial correction."""
    original = table(out, "windows")
    index = original.set_index(["source_id", "window"])
    groups = []
    for _, t, sample, group, _ in jobs_for(root, out, meta, samples, shared, offline, n):
        sid = t["source_id"]
        if len(sample[0]) != index.loc[(sid, "short"), "n"]:
            raise ValueError("Different core times")
        host = t["mass_for_sim_mj"]
        for w, over in zip(WINDOWS, [5, 20, 40]):
            r = index.loc[(sid, w)]
            # Use unrounded span, because it determines the integer frequency count.
            span = np.ptp(sample[0].day.to_numpy())
            high = {"short": 300.0, "two cycles": min(900.0, span * 0.5), "one cycle": span}[w]
            s = model(sample, low=r.low, high=high, oversample=over)
            if len(s.freq) != r.grid_count or int(r.n_null) != n:
                raise ValueError("Different core frequency grid")
            limit = reflex(s.period, min(0.3 * host, 13.0), host, t["parallax_mas"])
            matrices = calibrate(root, s, sid, group, n, limit, basis(s))
            groups.append(
                (
                    dict(
                        source_id=sid,
                        name=t["name"],
                        window=w,
                        n_null=n,
                        score=r.score,
                        grid_day=r.grid_day,
                        axis_mas=r.axis_mas,
                        at_cap=r.at_cap,
                        free_at_same_mas=r.free_at_same_mas,
                        host_mj=host,
                        cap_mj=r.cap_mj,
                        parallax_mas=t["parallax_mas"],
                        dark_mj=r.dark_mj,
                        sample="main",
                        tier=t["tier"],
                    ),
                    matrices,
                )
            )
    return groups


def reduce_runs(out, ledger, runs, base):
    records = [r for result in runs for r in result]
    summary = {}
    for kind, tag in [("mass-ratio control", "additional_controls"), ("photometric", "additional")]:
        sub = [(r, m) for r, m in records if r["tier"] == kind]
        if not sub:
            continue
        data, limits = correct(
            [r for r, _ in sub], {law: [m[law] for _, m in sub] for law in NOISE}
        )
        data.to_csv(out / (tag + ".csv"), index=False, float_format="%.10g")
        summary[tag] = limits
    expanded = base + [
        (dict(**r, sample="supplement"), m) for r, m in records if r["tier"] == "photometric"
    ]
    data, limits = correct(
        [r for r, _ in expanded], {law: [m[law] for _, m in expanded] for law in NOISE}
    )
    summary["expanded"] = limits
    previous = table(out, "windows").set_index(["source_id", "window"])
    for r in data[data["sample"] == "main"].itertuples():
        p = previous.loc[r.source_id, r.window]
        for law in NOISE:
            if abs(p[law + "_source"] - getattr(r, law + "_source")) > 1.0e-7:
                raise ArithmeticError("Changed short or long calibration")
    cols = [
        "source_id",
        "name",
        "sample",
        "tier",
        "host_mj",
        "cap_mj",
        "parallax_mas",
        "window",
        "n_null",
        "grid_day",
        "score",
        "axis_mas",
        "free_at_same_mas",
        "at_cap",
        "dark_mj",
        "winner",
    ]
    cols += [k for k in data if k.startswith(("wild_", "gaussian_"))]
    data[cols].to_csv(out / "expanded.csv", index=False, float_format="%.10g")
    for kind, g in ledger.groupby("sample"):
        use = g[g.state == "search"]
        summary[kind] = dict(
            screened=len(g),
            states=g.state.value_counts().to_dict(),
            components=len(use),
            systems=use.group_id.nunique(),
            single=int((use.choice == "single").sum()),
            visits=int(use.visits.sum()),
            ccd=int(use.ccd.sum()),
        )
    (out / "additional.json").write_text(json.dumps(summary, indent=2) + "\n")


def process(root, out, meta, samples, shared, offline, n, workers=1):
    manifest = fetch(root, offline)
    if any(r["missing_ids"] for r in manifest):
        raise ValueError("Missing epoch series")
    (out / "additional_provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
    ledger, jobs = data_for(root, out, n)
    if workers == 1:
        runs = list(map(search_one, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            runs = list(pool.map(search_one, jobs))
    base = combined_core(root, out, meta, samples, shared, offline, n)
    reduce_runs(out, ledger, runs, base)


if __name__ == "__main__":
    from catalog import orbit_table, targets
    from survey import load_visits

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    p.add_argument("--offline", action="store_true")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    meta = targets(args.cache)
    _, samples, shared = prepare(meta, *load_visits(args.cache), orbit_table(args.cache))
    process(args.cache, args.out, meta, samples, shared, args.offline, N_NULL, args.workers)
