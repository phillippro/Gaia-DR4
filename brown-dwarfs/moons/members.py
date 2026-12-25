"""Make a component-level observing list with explicit Gaia pair provenance."""
import json
from collections import Counter

import pandas as pd

from catalog import sep, table
from download import ROOT, chunks, get, tap
from explorer import keyed, read
from literature import main_table


def queries(targets, sources):
    for key, selection in [
        (
            "members_nss",
            "source_id,source_id_secondary,solution_type,parallax,parallax_error,flags FROM gaiadr4.nss_resolved_pair",
        ),
        ("members_orbits", "* FROM gaiadr4.resolved_pair_orbit"),
    ]:
        for i, ids in enumerate(chunks(sorted(targets, key=int), 68)):
            subset = "(" + ",".join(ids) + ")"
            yield key + str(i), tap(
                f"SELECT {selection} WHERE source_id IN {subset} OR source_id_secondary IN {subset}"
            )
    fields = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,ruwe,unreliable_astrometry,ipd_frac_multi_peak"
    for i, ids in enumerate(chunks(sorted(sources, key=int), 128)):
        yield f"members_g{i}", tap(
            f"SELECT {fields} FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(ids)})"
        )


def fetch(root, offline, groups):
    targets = set()
    sources = set()
    for tab in groups:
        targets.update(tab.source_id)
        sources.update(tab.companion_id)
    sources.update(targets)
    return [get(root, key, url, offline) for key, url in queries(targets, sources)]


def literature_citations(root, out):
    """Preserve attribution of discovery and classification for each UCS entry."""
    used = {r["ucs_name"] for group in ("ucs_screen", "ucs_models") for r in read(out, group)}
    raw = main_table(root)
    papers = table(root, "ucs_references")
    refs = dict(zip(papers.code_ref, papers.ADSkey_ref))
    records = []
    for r in raw.loc[raw.name.isin(used)].itertuples():
        for field in (
            "ref_discovery",
            "ref_spt_opt",
            "ref_spt_ir",
            "ref_pm_formula",
            "ref_plx_formula",
        ):
            val = getattr(r, field)
            if pd.isna(val):
                continue
            for code in str(val).replace(",", ";").split(";"):
                code = code.strip()
                if code:
                    records.append(
                        dict(
                            ucs_name=r.name,
                            field=field,
                            reference_code=code,
                            ads=refs.get(code),
                            source="UltracoolSheet v2.1.0",
                        )
                    )
    pd.DataFrame(records).to_csv(out / "ucs_citations.csv", index=False)


def specific_pairs(root, manifest, key):
    indexed = {}
    for row in manifest:
        group = row["name"][:-4]
        if group.startswith(key):
            for r in read(root, group):
                pair = tuple(sorted((r["source_id"], r["source_id_secondary"])))
                if pair in indexed and indexed[pair] != r:
                    raise ValueError(f"Conflicting Gaia solution for {pair}")
                indexed[pair] = r
    return indexed


def ledger(out):
    parts = []
    for tag, stem in [("main", ""), ("near", "near_"), ("xp", "xp_"), ("ucs", "ucs_")]:
        t = table(out, stem + "pairs" if stem else "targets")
        if tag in ("near", "xp"):
            t = t[t.primary_choice & (t.status == "additional")]
        parts.append(t)
    return parts


def build(root, out, offline):
    groups = ledger(out)
    manifest = fetch(root, offline, groups)
    (out / "members_provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
    resolved = specific_pairs(root, manifest, "members_nss")
    solutions = specific_pairs(root, manifest, "members_orbits")
    stars = {
        r["source_id"]: r
        for item in manifest
        if item["name"].startswith("members_g")
        for r in read(root, item["name"][:-4])
    }
    ids = {s for t in groups for s in (*t.source_id, *t.companion_id)}
    if set(stars) != ids:
        raise ValueError(f"Unaccounted Gaia sources: {set(stars)^ids}")
    nss = Counter(s for pair in resolved for s in pair)
    survey = keyed(out, "combined")
    long = keyed(out, "one_cycle", test="open")
    ucs = keyed(out, "ucs_models")
    specs = keyed(out, "spectra")
    specs.update(keyed(out, "ucs_spectra"))
    notes = keyed(ROOT, "targets")
    notes.update(keyed(ROOT, "sheet_hosts"))
    results = []
    for t, tag in zip(groups, ["main", "near", "xp", "ucs"]):
        prefix = tag + "_" if tag != "main" else ""
        visits = keyed(out, prefix + "visits")
        for r in t.itertuples():
            sid, ref = r.source_id, r.companion_id
            target, comp = stars[sid], stars[ref]
            pair = tuple(sorted((sid, ref)))
            joint = resolved.get(pair, {})
            orbit = solutions.get(pair, {})
            axis = "primary" if orbit.get("source_id") == sid else "secondary"
            a = visits[sid]
            obs = survey.get(sid, {})
            sp = specs[sid]
            alt = ucs.get(sid, {})
            info = notes.get(sid, {})
            separation = sep(
                float(target["ra"]), float(target["dec"]), float(comp["ra"]), float(comp["dec"])
            )
            expected = r.separation_arcsec if tag == "main" else r.sep_arcsec
            if abs(expected - separation) > 1.0e-4:
                raise ValueError(f"Separation mismatch for {sid}")
            if tag == "main" and pd.notna(r.nss_pair) and r.nss_pair != joint.get("solution_type"):
                raise ValueError(f"Check resolved-pair designations for {sid}")
            other = getattr(
                r, "companion", getattr(r, "primary", getattr(r, "tmass_companion", ""))
            )
            if tag in ("near", "xp") and pd.notna(other):
                other = "2MASS J" + str(other)
            result = dict(
                name=r.name,
                source_id=sid,
                companion=other,
                companion_id=ref,
                sample=tag,
                tier=a["tier"],
                state=a["state"],
                choice=a["choice"],
                visits=a["visits"],
                ccd=a["ccd"],
                span_d=a["span_days"],
                spt_opt=getattr(r, "spt_opt", None),
                spt_ir=getattr(r, "spt_ir", None),
                temp_k=sp["teff_espucd"],
                temp_flag=sp["flags_espucd"],
                ra_deg=target["ra"],
                dec_deg=target["dec"],
                sep_arcsec=separation,
                projected_au=r.projected_au,
                pair_check=getattr(r, "pair_check", "consistent"),
                g_mag=target["phot_g_mean_mag"],
                other_g_mag=comp["phot_g_mean_mag"],
                parallax_mas=target["parallax"],
                other_parallax_mas=comp["parallax"],
                search_parallax_mas=r.parallax_mas,
                ruwe=target["ruwe"],
                unreliable=target["unreliable_astrometry"],
                ipd_multi_pct=target["ipd_frac_multi_peak"],
                resolved_pair=joint.get("solution_type"),
                pair_parallax_mas=joint.get("parallax"),
                pair_flags=joint.get("flags"),
                n_pair_solutions=nss[sid],
                pair_orbit_period=orbit.get("period"),
                pair_mass_solar=orbit.get("mass_" + axis),
                pair_mass_flag=orbit.get("flag", "").strip(),
                host_mj=obs.get("host_mj"),
                mass_basis=obs.get("mass_basis"),
                ucs_evo_mj=alt.get("mass_evo", getattr(r, "evolutionary_mj", None)),
                ucs_evo_sigma=alt.get("mass_evo_err", getattr(r, "model_error_mj", None)),
                ucs_name=alt.get("ucs_name", getattr(r, "ucs_name", None)),
                limited_day=obs.get("limited_day"),
                limited_axis_mas=obs.get("limited_alpha_mas"),
                at_cap=obs.get("at_cap"),
                grouped_fap=obs.get("limited_wild_all"),
                gaussian_fap=obs.get("limited_gaussian_all"),
                long_day=long.get(sid, {}).get("grid_day"),
                long_axis_mas=long.get(sid, {}).get("alpha_mas"),
                long_grouped_fap=long.get(sid, {}).get("wild_all"),
                long_gaussian_fap=long.get(sid, {}).get("gaussian_all"),
                note=info.get("comment"),
                source_url=info.get("url"),
            )
            results.append(result)
    data = pd.DataFrame(results)
    if data.source_id.duplicated().any():
        raise ValueError("Source occurs in multiple target lists")
    data["clean_single"] = (data.choice == "single") & (data.unreliable == "false")
    data["formal_pair"] = data.resolved_pair.notna()
    data.to_csv(out / "companions.csv", index=False, float_format="%.10g")
    literature_citations(root, out)
    print(
        "Members", len(data), "distinct Gaia sources including references", len(stars), flush=True
    )


def subsets(root, out, main, samples, shared, offline, n):
    """Inspect formal Gaia pairs and single peaks with explicit good flags."""
    import numpy as np

    from combined import merged
    from family import paired
    from physical import cap_trials, coefficients
    from robust import fit_band
    from survey import NOISE, calibrate, model

    candidates = keyed(out, "companions")
    rows = []
    nulls = {law: [] for law in NOISE}
    for tag, meta, series, groups in merged(root, main, samples, shared, offline):
        for t in meta.sort_values("source_id").itertuples():
            sid = t.source_id
            info = candidates[sid]
            if sid not in series:
                continue
            s = model(series[sid])
            for key in ("open", "limited"):
                if key == "open":
                    j = s.stat.argmax()
                    val = s.stat[j]
                    sims = calibrate(s, sid, groups[sid], n, root / "null")
                elif np.isfinite(t.mass_for_sim_mj):
                    limit, j, val = fit_band(s, t.mass_for_sim_mj, t.parallax_mas)
                    sims = cap_trials(
                        s, sid, groups[sid], limit, coefficients(s), n, root / "capped"
                    )
                else:
                    continue
                rows.append(
                    dict(
                        source_id=sid,
                        name=t.name,
                        test=key,
                        grid_day=s.period[j],
                        score=val,
                        n_null=n,
                        formal_pair=info["formal_pair"] == "True",
                        clean_single=info["clean_single"] == "True",
                    )
                )
                for law in NOISE:
                    nulls[law].append(sims[law])
    df = pd.DataFrame(rows)
    results = []
    for cut in ("formal_pair", "clean_single"):
        for label, group in df[df[cut]].groupby("test"):
            rec = group.copy()
            rec["subset"] = cut
            rec["count"] = len(rec)
            for law in NOISE:
                matrix = np.stack([nulls[law][j] for j in group.index])
                p, adjusted, raw = paired(group.score.to_numpy(), matrix)
                rec[law + "_source"] = p
                rec[law + "_subset"] = raw
                rec[law + "_rank_subset"] = adjusted
            results.append(rec)
            print("Subset", cut, label, len(rec), flush=True)
    pd.concat(results).to_csv(out / "subsets.csv", index=False, float_format="%.10g")
