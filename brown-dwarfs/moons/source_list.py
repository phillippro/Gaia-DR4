"""One auditable row per considered Gaia source across all surveys and controls."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from download import ROOT
from explorer import keyed, read, relative_by_host


def peak_info(prefix, row, keys):
    return {prefix + k: row.get(k, "") for k in keys.split()}


def assemble(out):
    comparison = keyed(out, "expanded", winner="True")
    complete = {
        stem: keyed(out, "expanded_" + stem, winner="True")
        for stem in ["formal", "shapes", "shapes_formal", "joint", "joint_formal"]
    }
    for tag in ["joint_shapes", "joint_shapes_formal"]:
        complete[tag] = keyed(out, tag, winner="True")
    directions = relative_by_host(out)
    relative = {
        tag: keyed(out, tag, winner="True")
        for tag in ["relative", "relative_formal", "relative_shapes", "relative_shapes_formal"]
    }
    shape = keyed(out, "shapes", winner="True")
    joint = keyed(out, "resolved", winner="True")
    mass = keyed(out, "evidence_bounds", full_baseline="True")
    mass.update(keyed(out, "additional_bounds", full_baseline="True"))
    recovery = {
        (r["source_id"], r["moon_mj"], r["period_d"]): r["fraction"]
        for r in read(out, "expanded_recovery")
        if r["scope"] == "expanded"
    }
    scales = keyed(out, "scales", period_d="100", moon_mj="0.054")
    forecasts = keyed(out, "forecast", noise="correlated")
    core = keyed(out, "combined")
    trials = {}
    for stem in ("long_recovery", "combined_recovery"):
        for r in read(out, stem):
            if (
                r["noise"] != "wild"
                or r["period_d"] not in ("300", "800")
                or r["moon_mj"] not in ("1", "5")
            ):
                continue
            if r.get("within_cap") == "False":
                continue
            k = f'recovery_{r["moon_mj"]}mj_{r["period_d"]}d'
            trials[r["source_id"], k] = (
                r["fraction"] if stem == "long_recovery" else r["capped_fraction"]
            )
    subset = keyed(out, "additional", winner="True")
    controls = (
        keyed(out, "additional_controls", winner="True")
        if (out / "additional_controls.csv").exists()
        else {}
    )
    controls_in = read(out, "additional_sources")
    all_pairs = read(out, "companions") + controls_in
    mapping = {r["source_id"]: r["name"] for r in all_pairs}
    search_fields = "window grid_day axis_mas at_cap score wild_union gaussian_union wild_rank_union gaussian_rank_union"
    summary = json.loads((out / "additional.json").read_text())
    for raw in all_pairs:
        r = raw.copy()
        sid, ref = r["source_id"], r["companion_id"]
        extra = r["sample"] in ("photometric", "mass-ratio control")
        control = r["sample"] == "mass-ratio control"
        active = r["state"] == "search"
        if extra:
            r.update(
                companion=mapping.get(ref, ""),
                tier=r["sample"],
                formal_pair="True",
                resolved_pair=r["solution"],
                span_d=r["span_days"],
                g_mag=r["g"],
                ra_deg=r["ra"],
                dec_deg=r["dec"],
                ipd_multi_pct=r["multi_percent"],
                search_parallax_mas=r["parallax_mas"],
                temp_k=r.get("teff_espucd", ""),
                temp_flag=r.get("flags_espucd", ""),
                host_mj="50" if active else "",
                mass_basis="fiducial" if active else "",
                pair_mass_flag="MROnly" if r["nominal_only_solar"] else "",
                note=(
                    "Mass ratio only. Component mass unreliable. Control excluded from survey."
                    if control
                    else "Broader Gaia pair cut. Literature type may refer to blended light."
                ),
            )
        item = dict(
            name=r["name"],
            source_id=sid,
            companion=r.get("companion") or mapping.get(ref, ""),
            companion_id=ref,
            cohort="control" if control else ("supplement" if extra else "core"),
            selection=r["tier"],
            state=r["state"],
            gaia_pair=r["formal_pair"],
            solution=r.get("resolved_pair", ""),
            pair_mass_flag=r.get("pair_mass_flag", ""),
        )
        for k in (
            "ra_deg dec_deg sep_arcsec projected_au spt_opt spt_ir temp_k temp_flag g_mag "
            "search_parallax_mas visits ccd span_d choice ruwe unreliable ipd_multi_pct host_mj mass_basis"
        ).split():
            item[k] = r.get(k, "")
        item["unreliable"] = item["unreliable"].lower()
        fit = comparison.get(sid, {})
        # Exclude the mass-ratio controls and ambiguous blends from the survey correction.
        item["expanded_hosts"] = summary["expanded"]["n_sources"] if fit else ""
        item["test"] = (
            "expanded"
            if fit
            else ("open" if sid in core else ("control" if control and active else ""))
        )
        item.update(
            peak_info(
                "",
                core.get(sid, {}) if item["test"] == "open" else {},
                "open_day open_alpha_mas open_wild_all open_gaussian_all",
            )
        )
        item.update(peak_info("expanded_", fit, search_fields))
        for tag, match in complete.items():
            if "formal" in tag:
                fields = "wild_union gaussian_union"
            else:
                fields = search_fields
                if "shapes" in tag:
                    fields += " ecc phase"
                if "joint" in tag:
                    fields += " matched joint_diff_score"
            item.update(peak_info("expanded_" + tag + "_", match.get(sid, {}), fields))
        chosen = directions.get(sid, "")
        item["relative_source_id"] = chosen
        item["relative_matched"] = relative["relative"].get(chosen, {}).get("matched", "")
        for tag, match in relative.items():
            fields = "wild_union gaussian_union" if "formal" in tag else search_fields
            if tag == "relative_shapes":
                fields += " ecc phase"
            item.update(peak_info(tag + "_", match.get(chosen, {}), fields))
        item.update(peak_info("shapes_", shape.get(sid, {}), search_fields + " ecc phase"))
        item.update(peak_info("joint_", joint.get(sid, {}), search_fields + " matched"))
        item["joint_diff_score"] = joint.get(sid, {}).get("joint_diff_score", "")
        item.update(
            peak_info(
                "short_",
                core.get(sid, {}),
                "limited_day limited_alpha_mas limited_wild_all limited_gaussian_all",
            )
        )
        item.update(peak_info("supplement_", subset.get(sid, {}), "wild_union gaussian_union"))
        item.update(peak_info("control_", controls.get(sid, {}), search_fields))
        item.update(peak_info("", mass.get(sid, {}), "folded_floor_mj circular_floor_mj"))
        item.update(
            peak_info("neptune_100d_", scales.get(sid, {}), "axis_uas max_snr ideal_max_power")
        )
        item["median_visit_mas"] = scales.get(sid, {}).get("median_visit_mas", "")
        item.update(
            peak_info(
                "prediction_",
                forecasts.get(sid, {}),
                "improvement n_positive overlap individual_tail benchmark_tail",
            )
        )
        for p in (100, 300, 800):
            for m in (1, 5):
                label = f"expanded_recovery_{m}mj_{p}d"
                item[label] = recovery.get((sid, str(m), str(p)), "")
        for p in (300, 800):
            for m in (1, 5):
                label = f"recovery_{m}mj_{p}d"
                item[label] = trials.get((sid, label), "")
        item.update(
            ucs_name=r.get("ucs_name", ""),
            note=r.get("note", ""),
            source_url=r.get("source_url", ""),
        )
        yield item


def pair_catalogue(searched):
    """One row per chosen Gaia resolved pair, retaining both search directions."""
    systems = defaultdict(list)
    for row in searched:
        if row["gaia_pair"] == "True":
            systems[tuple(sorted([row["source_id"], row["companion_id"]]))].append(row)
    columns = {
        "visits": "visits",
        "test": "test",
        "choice": "choice",
        "g_mag": "g_mag",
        "spt_opt": "spt_opt",
        "spt_ir": "spt_ir",
        "host_mj": "host_mj",
        "mass_basis": "mass_basis",
        "unreliable": "unreliable",
        "period_d": "expanded_grid_day",
        "axis_mas": "expanded_axis_mas",
        "at_cap": "expanded_at_cap",
        "wild": "expanded_formal_wild_union",
        "gaussian": "expanded_formal_gaussian_union",
        "ecc_period_d": "expanded_shapes_grid_day",
        "ecc_wild": "expanded_shapes_formal_wild_union",
        "ecc_gaussian": "expanded_shapes_formal_gaussian_union",
        "joint_period_d": "expanded_joint_grid_day",
        "joint_wild": "expanded_joint_formal_wild_union",
        "joint_gaussian": "expanded_joint_formal_gaussian_union",
        "joint_ecc_period_d": "expanded_joint_shapes_grid_day",
        "joint_ecc": "expanded_joint_shapes_ecc",
        "joint_ecc_mas": "expanded_joint_shapes_axis_mas",
        "joint_ecc_at_cap": "expanded_joint_shapes_at_cap",
        "joint_ecc_wild": "expanded_joint_shapes_formal_wild_union",
        "joint_ecc_gaussian": "expanded_joint_shapes_formal_gaussian_union",
        "note": "note",
        "source_url": "source_url",
    }
    for pair in sorted(systems.values(), key=lambda pair: float(pair[0]["sep_arcsec"])):
        pair.sort(key=lambda row: (float(row["g_mag"] or "inf"), row["source_id"]))
        a = pair[0]
        b = pair[1] if len(pair) == 2 else {}
        if len(pair) > 2 or (b and b["source_id"] != a["companion_id"]):
            raise ValueError("Check paired source assignments")
        record = dict(
            name_1=a["name"],
            source_id_1=a["source_id"],
            name_2=b.get("name") or a["companion"],
            source_id_2=a["companion_id"],
            searched=len(pair),
            sep_arcsec=a["sep_arcsec"],
            projected_au=a["projected_au"],
            solution=a["solution"],
        )
        rel = next((r for r in pair if r["relative_source_id"]), {})
        for field in (
            "relative_source_id relative_matched relative_grid_day relative_formal_wild_union "
            "relative_formal_gaussian_union relative_shapes_grid_day relative_shapes_axis_mas "
            "relative_shapes_ecc relative_shapes_at_cap relative_shapes_formal_wild_union relative_shapes_formal_gaussian_union"
        ).split():
            record[field] = rel.get(field, "")
        for i, row in enumerate((a, b), 1):
            for alias, name in columns.items():
                record[f"{alias}_{i}"] = row.get(name, "")
        yield record


def build(out):
    rows = list(assemble(out))
    if len(rows) != len({r["source_id"] for r in rows}) or len(rows) != 188:
        raise ValueError("Composite source list is incomplete")
    with (out / "all_sources.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    # Keep the unconstrained controls in separate columns.
    compact = (
        "name source_id companion companion_id gaia_pair solution sep_arcsec projected_au ra_deg dec_deg "
        "search_parallax_mas g_mag visits span_d choice unreliable spt_opt spt_ir temp_k temp_flag "
        "host_mj mass_basis test expanded_grid_day expanded_axis_mas expanded_at_cap "
        "expanded_wild_union expanded_gaussian_union expanded_shapes_grid_day "
        "expanded_shapes_ecc expanded_shapes_at_cap expanded_shapes_wild_union expanded_shapes_gaussian_union expanded_joint_grid_day "
        "expanded_joint_axis_mas expanded_joint_at_cap "
        "expanded_joint_wild_union expanded_joint_gaussian_union "
        "expanded_formal_wild_union expanded_formal_gaussian_union "
        "expanded_shapes_formal_wild_union expanded_shapes_formal_gaussian_union "
        "expanded_joint_formal_wild_union expanded_joint_formal_gaussian_union "
        "expanded_joint_shapes_grid_day expanded_joint_shapes_axis_mas expanded_joint_shapes_ecc "
        "expanded_joint_shapes_at_cap expanded_joint_shapes_wild_union expanded_joint_shapes_gaussian_union "
        "expanded_joint_shapes_formal_wild_union expanded_joint_shapes_formal_gaussian_union "
        "relative_source_id relative_matched relative_grid_day relative_wild_union relative_gaussian_union "
        "relative_shapes_grid_day relative_shapes_ecc relative_shapes_axis_mas relative_shapes_at_cap "
        "relative_shapes_wild_union relative_shapes_gaussian_union relative_shapes_formal_wild_union "
        "relative_shapes_formal_gaussian_union "
        "expanded_recovery_1mj_100d expanded_recovery_1mj_300d expanded_recovery_1mj_800d "
        "expanded_recovery_5mj_100d expanded_recovery_5mj_300d expanded_recovery_5mj_800d "
        "neptune_100d_axis_uas median_visit_mas open_day open_alpha_mas open_wild_all open_gaussian_all note source_url"
    ).split()
    with (out / "searched.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=compact, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        searched = [r for r in rows if r["cohort"] != "control" and r["state"] == "search"]
        w.writerows(sorted(searched, key=lambda r: (r["gaia_pair"] != "True", r["name"])))
    pairs = list(pair_catalogue(searched))
    if len(pairs) != 45 or sum(r["searched"] for r in pairs) != 60:
        raise ValueError("Resolved pair catalogue size")
    with (out / "gaia_pairs.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pairs[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(pairs)
    print("Source list", len(rows), Counter(r["cohort"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    build(parser.parse_args().out)
