"""Build a portable, network-free view of the measured Gaia search tables."""
import csv
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(out, name):
    with (out / (name + ".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def keyed(out, name, **criteria):
    return {
        r["source_id"]: r
        for r in read(out, name)
        if all(r[k] == val for k, val in criteria.items())
    }


def relative_by_host(out):
    """Link one undirected differential result to each eligible direction."""
    directions = keyed(out, "expanded_joint", winner="True")
    records = {}
    for r in read(out, "relative_inputs"):
        sid, ref = r["source_id"], r["companion_id"]
        if r["diff_status"] != "test":
            continue
        records[sid] = sid
        if r["directions"] == "2":
            if ref in records or directions[ref]["companion_id"] != sid:
                raise ValueError("Bad reciprocal counterpart")
            records[ref] = sid
    return records


def payload(out):
    survey = keyed(out, "survey")
    limited = keyed(out, "constrained_all")
    visits = keyed(out, "visits")
    notes = keyed(ROOT, "targets")
    band = defaultdict(list)
    for row in read(out, "envelopes"):
        band[row["source_id"]].append(
            [round(float(row["period_d"]), 6), round(float(row["score"]), 4)]
        )
    grid = defaultdict(dict)
    for r in read(out, "combined_recovery"):
        if (
            r["noise"] == "wild"
            and r["moon_mj"] in ("1", "3", "5")
            and r["period_d"] in ("100", "300")
        ):
            key = "mass_" + r["moon_mj"] + "_at_" + r["period_d"] + "d"
            grid[r["source_id"]][key] = r["capped_fraction"]
    entries = []

    def subset(item, fields):
        return {key: item[key] for key in fields.split() if item.get(key)}

    for target in read(out, "targets"):
        sid = target["source_id"]
        visit = visits[sid]
        row = subset(
            target,
            "source_id name tier companion_id companion literature_name spt_opt spt_ir "
            "g separation_arcsec projected_au parallax_mas nss_period ruwe unreliable "
            "mass_for_sim_mj mass_basis selection ucdc_system",
        )
        row.update(subset(visit, "choice visits ccd blocks7 state raw_transits rms0_mas span_days"))
        row["comment"] = notes.get(sid, {}).get("comment", "")
        if sid in survey:
            row["open"] = subset(
                survey[sid], "day alpha_mas grid_score wild_all gaussian_all wild_fap gaussian_fap"
            )
            row["profile"] = sorted(band[sid])
        if sid in limited:
            row["capped"] = subset(
                limited[sid],
                "grid_day score alpha_mas scale_mj at_cap wild_all gaussian_all "
                "wild_bench gaussian_bench cap_mj free_alpha_mas",
            )

        entries.append(row)

    if len(entries) != len(visits) or sum("open" in x for x in entries) != len(survey):
        raise ValueError("Incomplete source view")
    # Each extra sample has its own search family and injection thresholds.
    for tag, tier, method in [
        ("near", "nearby", "Nearby DR4 motion and colour screen"),
        ("xp", "RP spectrum", "DR4 RP temperature and motion screen"),
        ("ucs", "literature", "UltracoolSheet companion screen"),
    ]:
        pairs = (
            keyed(out, "ucs_pairs")
            if tag == "ucs"
            else keyed(out, tag + "_pairs", status="additional", primary_choice="True")
        )
        extra = keyed(out, tag + "_visits")
        loose = keyed(out, tag + "_search", test="open")
        scales = keyed(out, tag + "_search", test="limited")
        for r in read(out, tag + "_envelopes"):
            band[r["source_id"]].append(
                [round(float(r["period_d"]), 6), round(float(r["score"]), 4)]
            )
        for sid, v in extra.items():
            if sid in visits:
                raise ValueError("Additional sample overlaps main sources")
            a = pairs[sid]
            row = subset(a, "source_id name g companion_id projected_au parallax_mas ruwe")
            row.update(subset(v, "choice visits ccd blocks7 state raw_transits span_days"))
            row.update(
                tier=tier,
                selection=method,
                separation_arcsec=a["sep_arcsec"],
                family=tag,
                size=len(loose),
                literature_name="2MASS J" + a["tmass_source"] if a.get("tmass_source") else "",
                companion="2MASS J" + a["tmass_companion"] if a.get("tmass_companion") else "",
                mass_basis="illustrative",
                comment="Supplementary sample. A common distance and motion do not establish a brown dwarf mass.",
            )
            if tag == "ucs":
                row.update(
                    subset(
                        a,
                        "spt_opt spt_ir unreliable comment mass_basis mass_for_sim_mj evolutionary_mj",
                    )
                )
                row.update(literature_name=a["ucs_name"], companion=a["primary"])
            if sid in loose:
                g, m = loose[sid], scales[sid]
                row.update(
                    profile=sorted(band[sid]),
                    rms0_mas=g["rms0_mas"],
                    mass_for_sim_mj=m["assumed_host_mj"],
                )
                row["open"] = dict(
                    day=g["grid_day"],
                    grid_score=g["score"],
                    alpha_mas=g["alpha_mas"],
                    wild_all=g["wild_additional"],
                    gaussian_all=g["gaussian_additional"],
                )
                row["capped"] = dict(
                    **subset(m, "grid_day score alpha_mas at_cap free_alpha_mas"),
                    scale_mj=m["dark_mj"],
                    cap_mj=str(min(13.0, 0.3 * float(m["assumed_host_mj"]))),
                    wild_all=m["wild_additional"],
                    gaussian_all=m["gaussian_additional"]
                )
            entries.append(row)
    spectra = keyed(out, "spectra")
    spectra.update(keyed(out, "ucs_spectra"))
    full = keyed(out, "combined")
    windows = {
        key: keyed(out, table, test=test)
        for key, table, test in [
            ("longer", "combined_longer", "open"),
            ("longLimited", "combined_longer", "capped"),
            ("oneCycle", "one_cycle", "open"),
            ("cycleLimited", "one_cycle", "capped"),
        ]
    }
    members = keyed(out, "companions")
    optimal = keyed(out, "optimal")
    residuals = keyed(out, "optimal_residuals")
    shapes = keyed(out, "shapes", winner="True") if (out / "shapes.csv").exists() else {}
    union = keyed(out, "expanded", winner="True") if (out / "expanded.csv").exists() else {}
    pooled = keyed(out, "windows", winner="True") if (out / "windows.csv").exists() else {}
    eccentric = keyed(out, "eccentric") if (out / "eccentric.csv").exists() else {}
    verified = keyed(out, "resolved", winner="True") if (out / "resolved.csv").exists() else {}
    formal = (
        keyed(out, "resolved_formal", winner="True")
        if (out / "resolved_formal.csv").exists()
        else {}
    )
    partial = keyed(out, "resolved_inputs") if (out / "resolved_inputs.csv").exists() else {}
    floors = (
        keyed(out, "evidence_bounds", full_baseline="True")
        if (out / "evidence_bounds.csv").exists()
        else {}
    )
    predictive = (
        keyed(out, "eccentric_predictive") if (out / "eccentric_predictive.csv").exists() else {}
    )
    longer = defaultdict(dict)
    if (out / "long_recovery.csv").exists():
        for trial in read(out, "long_recovery"):
            if trial["noise"] == "wild" and trial["moon_mj"] in ("1", "5"):
                longer[trial["source_id"]][trial["moon_mj"] + "_" + trial["period_d"]] = trial[
                    "fraction"
                ]
    scenarios = defaultdict(list)
    for r in read(out, "mass_scenarios"):
        if r["scenario"] == "adopted" or (
            r["scenario"] == "alternative" and r["mass_rule"] == "survey"
        ):
            continue
        scenarios[r["source_id"]].append(
            subset(
                r,
                "scenario host_mj cap_mj grid_day axis_mas at_cap wild_all gaussian_all wild_rank_pool gaussian_rank_pool",
            )
        )
    cuts = defaultdict(list)
    for r in read(out, "subsets"):
        if r["test"] == "limited":
            cuts[r["source_id"]].append(subset(r, "subset count wild_subset gaussian_subset"))
    for entry in entries:
        sid = entry["source_id"]
        member = members[sid]
        entry.update(
            subset(
                member,
                "resolved_pair pair_mass_flag other_g_mag pair_parallax_mas ucs_evo_mj ucs_evo_sigma ucs_name clean_single formal_pair pair_orbit_period pair_mass_solar other_parallax_mas search_parallax_mas",
            )
        )
        entry["unreliable"] = member["unreliable"].capitalize()
        entry["catalogue_parallax_mas"] = member["parallax_mas"]
        if "capped" in entry:
            keys = "grid_day axis_mas at_cap score wild_all gaussian_all nuisance_period subday_score_upper wild_subday_floor gaussian_subday_floor"
            entry["optimal"] = subset(optimal[sid], keys)
            entry["residual"] = subset(residuals[sid], keys)
            if sid in pooled:
                entry["pooled"] = subset(
                    pooled[sid],
                    "window grid_day axis_mas at_cap wild_union gaussian_union wild_rank_union gaussian_rank_union edge near_annual",
                )
            if sid in eccentric:
                entry["eccentric"] = subset(
                    eccentric[sid],
                    "grid_day axis_mas at_cap ecc phase wild_bench gaussian_bench wild_source gaussian_source wild_ten gaussian_ten",
                )
            if sid in shapes:
                entry["allShapes"] = subset(
                    shapes[sid],
                    "window ecc phase grid_day score axis_mas at_cap wild_union gaussian_union wild_rank_union gaussian_rank_union",
                )
            if sid in union:
                entry["expanded"] = subset(union[sid], "wild_union gaussian_union")
            if sid in predictive:
                entry["eccentricPredictive"] = subset(
                    predictive[sid], "single_tail bench_tail ten_tail n_null"
                )
            if sid in verified:
                entry["joint"] = subset(
                    verified[sid],
                    "companion_id reference_visits window grid_day axis_mas at_cap wild_union gaussian_union matched joint_diff_score diff_status free_score",
                )
                if sid in formal:
                    entry["joint"]["formal"] = subset(formal[sid], "wild_union gaussian_union")
            elif sid in partial:
                entry["jointStatus"] = partial[sid]["status"]
            if sid in longer:
                entry["long_recovery"] = longer[sid]
            entry["scenarios"] = scenarios[sid]
            entry["cuts"] = cuts[sid]
            cell = grid[entry["source_id"]]
            if len(cell) != 6:
                raise ValueError("Incomplete global sensitivity table")
            entry["sensitivity"] = cell
        if entry["source_id"] in full:
            for key, records in windows.items():
                if entry["source_id"] in records:
                    entry[key] = subset(
                        records[entry["source_id"]],
                        "grid_day alpha_mas at_cap score wild_all gaussian_all edge near_annual upper_d",
                    )
            entry["full"] = subset(
                full[entry["source_id"]],
                "open_wild_all open_gaussian_all limited_wild_all limited_gaussian_all limited_wild_rank_all limited_gaussian_rank_all open_wild_rank_all open_gaussian_rank_all",
            )
        entry.update(
            subset(spectra[entry["source_id"]], "teff_espucd teff_espucd_uncertainty flags_espucd")
        )
    if (out / "additional.json").exists():
        trials = defaultdict(list)
        cols = "window grid_day axis_mas at_cap score wild_union gaussian_union wild_source_union gaussian_source_union matched diff_status selected_diff_score winner"
        for stem in ("additional", "additional_controls"):
            if (out / (stem + ".csv")).exists():
                for r in read(out, stem):
                    trials[r["source_id"]].append(subset(r, cols))
        for r in read(out, "additional_sources"):
            item = subset(
                r,
                "source_id name companion_id sep_arcsec projected_au state sample visits raw_transits ccd choice span_days group_id pair_check solution multi_percent abs_g g g_rp unreliable ruwe parallax_mas teff_espucd teff_espucd_uncertainty flags_espucd nominal_only_solar catalogue_period spt_opt spt_ir dr3_source_id tmass_link",
            )
            sid = r["source_id"]
            item.update(
                supplement=True,
                family="broad" if r["sample"] == "photometric" else "control",
                tier=r["sample"],
            )
            item.setdefault("visits", "0")
            item["trials"] = trials.get(sid, [])
            if item["state"] == "search" and len(item["trials"]) != 3:
                raise ValueError("Missing comparison window")
            if sid in union:
                item["expanded"] = subset(union[sid], "wild_union gaussian_union")
            entries.append(item)
    scales = defaultdict(list)
    if (out / "scales.csv").exists():
        for r in read(out, "scales"):
            if r["period_d"] in ("7", "30", "100", "300", "800") and r["moon_mj"] in (
                "0.003146",
                "0.054",
                "1",
            ):
                scales[r["source_id"]].append(
                    subset(r, "period_d moon_mj axis_uas max_snr ideal_max_power median_visit_mas")
                )
    forecasts = defaultdict(dict)
    if (out / "forecast.csv").exists():
        for r in read(out, "forecast"):
            forecasts[r["source_id"]][r["noise"]] = subset(
                r, "n n_positive overlap improvement individual_tail benchmark_tail"
            )
    search_rows = defaultdict(dict)
    if (out / "expanded_trials.json").exists():
        for label, stem in (
            ("circular", "expanded"),
            ("eccentric", "expanded_shapes"),
            ("joint", "expanded_joint"),
            ("joint_eccentric", "joint_shapes"),
        ):
            all_targets = keyed(out, stem, winner="True")
            formal_pairs = keyed(out, stem + "_formal", winner="True")
            for sid, record in all_targets.items():
                obj = subset(
                    record,
                    "window grid_day axis_mas at_cap score ecc phase wild_union gaussian_union",
                )
                if sid in formal_pairs:
                    obj["formal"] = subset(formal_pairs[sid], "wild_union gaussian_union")
                search_rows[sid][label] = obj
    recovery = defaultdict(list)
    if (out / "expanded_recovery.csv").exists():
        for r in read(out, "expanded_recovery"):
            if r["period_d"] in ("100", "300", "800") and r["moon_mj"] in ("1", "5"):
                recovery[r["source_id"]].append(
                    subset(
                        r, "scope period_d moon_mj correct n reference_hits fraction within_ten_pct"
                    )
                )
    if (out / "additional_bounds.csv").exists():
        floors.update(keyed(out, "additional_bounds", full_baseline="True"))
    fit_rows = {}
    if (out / "astrometry_fits.csv").exists():
        for sid, r in keyed(out, "astrometry_fits").items():
            fit_rows[sid] = subset(r, "search window grid_day axis_mas score at_cap")
            fit_rows[sid]["points"] = []
        for r in read(out, "astrometry"):
            fit_rows[r["source_id"]]["points"].append(
                [
                    round(float(r[k]), 7)
                    for k in (
                        "tcb_days_j2010",
                        "phase",
                        "sigma_mas",
                        "null_residual_mas",
                        "projected_orbit_mas",
                        "gain",
                    )
                ]
                + [r["multipeak"] == "True", r["transit_id"]]
            )
    relative_rows = {}
    if (out / "relative.json").exists():
        directions = relative_by_host(out)
        pair_models = defaultdict(dict)
        for label, stem in [("circular", "relative"), ("eccentric", "relative_shapes")]:
            formal_pairs = keyed(out, stem + "_formal", winner="True")
            for sid, r in keyed(out, stem, winner="True").items():
                info = subset(
                    r, "window grid_day axis_mas at_cap score ecc phase wild_union gaussian_union"
                )
                if sid in formal_pairs:
                    info["formal"] = subset(formal_pairs[sid], "wild_union gaussian_union")
                pair_models[sid][label] = info
                if label == "eccentric":
                    pair_models[sid].update(
                        source_id=sid,
                        companion_id=r["companion_id"],
                        matched=r["matched"],
                        points=[],
                    )
        for r in read(out, "pair_transfer"):
            if r["origin"] == "relative" and r["view"] in ("target", "reference"):
                pair_models[r["source_id"]].setdefault("response", {})[r["view"]] = subset(
                    r, "response response_sigma free_score n"
                )
        for r in read(out, "attribution"):
            if r["order"] == "2" and r["method"] == "groups":
                pair_models[r["source_id"]].setdefault("predictions", {})[r["model"]] = subset(
                    r, "error improvement score"
                )
        for r in read(out, "relative_visits"):
            pair_models[r["source_id"]]["points"].append(
                [
                    round(float(r[k]), 7)
                    for k in (
                        "tcb_days_j2010",
                        "phase",
                        "sigma_mas",
                        "null_residual_mas",
                        "projected_orbit_mas",
                        "gain",
                    )
                ]
                + [r["any_multipeak"] == "True", r["transit_id"], r["reference_transit_id"]]
            )
        for source, chosen in directions.items():
            model = pair_models[chosen]
            if len(model["points"]) != int(model["matched"]):
                raise ValueError("Wrong number of relative visits")
            relative_rows[source] = model
    for row in entries:
        sid = row["source_id"]
        if sid in relative_rows:
            row["relative"] = relative_rows[sid]
        if sid in fit_rows:
            row["astrometry"] = fit_rows[sid]
            if len(fit_rows[sid]["points"]) != int(row["visits"]):
                raise ValueError("Wrong number of visits in explorer")
        if sid in recovery:
            row["blindRecovery"] = recovery[sid]
        if sid in floors:
            row["floor"] = subset(
                floors[sid],
                "folded_floor_mj circular_floor_mj neptune_folded_score_upper threshold max_period_d host_mj",
            )
        if sid in search_rows:
            row["complete"] = search_rows[sid]
        if sid in scales:
            row["scaleRows"] = scales[sid]
        if sid in forecasts:
            row["forecasts"] = forecasts[sid]
    if len(entries) != len({r["source_id"] for r in entries}):
        raise ValueError("Duplicate explorer source ID")
    return entries


def render(out):
    data = json.dumps(payload(out), separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    template = (ROOT / "explorer_template.html").read_text()
    summary = json.loads((out / "combined.json").read_text())
    counts = (
        json.loads((out / "additional.json").read_text())
        if (out / "additional.json").exists()
        else {}
    )
    for word, count in (
        ("NALL", summary["sources"] + counts.get("photometric", {}).get("components", 0)),
        ("NFORMAL", 27 + counts.get("photometric", {}).get("components", 0)),
        ("NBROAD", counts.get("photometric", {}).get("components", 0)),
        ("NCONTROL", counts.get("mass-ratio control", {}).get("components", 0)),
        ("NEXP", counts.get("expanded", {}).get("n_sources", 0)),
        ("NTOTALSYSTEM", summary["n_systems"] + counts.get("photometric", {}).get("systems", 0)),
        ("NSYSTEM", summary["n_systems"]),
        ("NSOURCE", summary["sources"]),
        ("NCAP", summary["counts"]["limited"]),
        ("NCHECK", len(json.loads(data))),
    ):
        template = template.replace("__" + word + "__", str(count))
    (out / "explorer.html").write_text(
        template.replace("__RECORDS__", data.replace("<", "\\u003c"))
    )


if __name__ == "__main__":
    render(ROOT / "results")
