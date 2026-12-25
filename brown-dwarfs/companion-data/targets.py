"""Crosswalk Gaia targets, their neighbours and the actual scope of the new tests."""
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from inventory import FOCUS, SUPP, read, save
from queries import catalog

# Classify evidence based on actual source attribution and reductions.
# Never promote sky coverage alone to an RV or image measurement.
CASES = {
    "6439125097428575360": (
        "SCR J1845−6357 B",
        "combined",
        "Fifteen imaging dates disfavor the fixed 149.65 d prediction. The 72.14 d peak depends on one B scan without usable A data. Four CRIRES velocities test A. No reliable RV for B.",
        "scr_repeat",
    ),
    FOCUS[0]: (
        "2M1633−6808 B",
        "spectra",
        "A and B are distinct RVS sources. The B spectra have too little information to test the 32 d signal. A has a separate long orbit.",
        "rvs_information",
    ),
    "5809399363316632064": (
        "2M1633−6808 A",
        "control",
        "Long photocentre orbit on A. Both sets of Gaia spectra were examined for the B test.",
        "rvs_pixels",
    ),
    FOCUS[1]: (
        "2M1510 B",
        "combined",
        "Three published NIRSPEC velocities and one UVES night disfavor the specific 82 d orbit. Seven ground imaging epochs check the wide drift.",
        "wide_models",
    ),
    "6212595980928732032": (
        "2M1510 AaAb",
        "control",
        "Eclipsing binary. The two Doppler components calibrate the UVES comparison with B.",
        "uves_control",
    ),
    FOCUS[2]: (
        "J1726−2237",
        "control",
        "RVs connect the 100.56 d signal to the brighter neighbour. VISTA lacks the precision to test the remaining slow motion.",
        "bright_joint",
    ),
    FOCUS[3]: (
        "J1316+5735",
        "spectra",
        "The two optical spectra are consistent with no measurable change. The primary’s Gaia transit velocities are too noisy to resolve the attribution.",
        "sdss_repeats",
    ),
    FOCUS[4]: (
        "L 347−72 B",
        "control",
        "The primary RVs disfavor putting the full differential orbit on the primary. They do not measure B.",
        "reference_tests",
    ),
    FOCUS[5]: (
        "AL 189 B",
        "combined",
        "Gaia and VISTA suggest slow motion around 2 years. Its scale favours a higher mass companion to B if orbital. No additional short period. The archival RV likely belongs to A.",
        "al_posterior",
    ),
    "5877057330286155648": (
        "β Cir B",
        "imaging",
        "VIRAC2 supplies 58 nights in Ks. These positions have too little sensitivity to the 97 d Gaia orbit.",
        "infrared_tests",
    ),
    "5863122429178232704": (
        "J1256−6202",
        "imaging",
        "VIRAC2 supplies 61 nights in Ks. Weak sensitivity to the proposed 252 d orbit.",
        "infrared_tests",
    ),
    "824017070904063488": (
        "G 196−3 B",
        "combined",
        "The proposed 228 d east–west motion does not recur at its reported size in Gaia. Keck images probe wider separations. None of the three B spectra passes all the HIRES velocity checks.",
        "g196_fixed",
    ),
    "5125415028162047488": (
        "GJ 1048 B",
        "combined",
        "Six published velocities and Gaia disfavor the specific 40 d fit. An archival UVES estimate is a separate sensitivity check. The host mass is uncertain.",
        "gj_models",
    ),
    "6450595924277607040": (
        "SIPS J2045−6332 brighter",
        "combined",
        "Two nights of separated CRIRES+ spectra give +0.03 km/s. The proposed 47.66 d fit predicts a much larger change.",
        "sips_test",
    ),
    "6450595924275742848": (
        "SIPS J2045−6332 fainter",
        "combined",
        "Two nights of separated CRIRES+ spectra give −0.13 km/s, disfavoring the fixed 148.91 d solution.",
        "sips_test",
    ),
    "4992141475709008128": (
        "Königstuhl 1 B",
        "combined",
        "Six UVES nights and one Keck HIRES epoch are consistent with a constant. The 81.5 d fit has no radial velocity signature. The two longer fixed fits predict too much motion.",
        "koe_fixed",
    ),
    "4963614887043331072": (
        "2M0219−3925 B",
        "spectra",
        "The separate CRIRES+ traces span three days. The selected Gaia orbits predict at most about 2 m/s change, too small for these spectra.",
        "j0219_test",
    ),
    "4914632365579874432": (
        "Delorme 1 (AB)b",
        "blend",
        "The slit spans the bright pair and the much fainter companion. Changes in the single-product velocities cannot establish motion of b.",
        "cr_series",
    ),
    "149629479408410240": (
        "FU Tau B",
        "imaging",
        "Published positions and many UVES pointings. Very weak continuum and accretion limit precision. No photospheric RV adopted.",
        "coverage",
    ),
    "4996141155411984128": (
        "GJ 1001 BC",
        "blend",
        "The published series is associated with an inner binary. Component-specific orbital limits would need deblending.",
        "blake_times",
    ),
    "761918578311083264": (
        "Gl 417 BC",
        "blend",
        "Known inner pair. Do not assign the blended RV to either member.",
        "blake_times",
    ),
    "602033399901490560": (
        "J0844+1208",
        "spectra",
        "The apparent catalogue shift changes sign with a direct comparison of the three SDSS spectra. No robust velocity change. The 85 d feature occurs with either of two stellar references but fails the global test.",
        "j0844_astro",
    ),
    "692611412610605440": (
        "J0858+2710",
        "spectra",
        "Two low-resolution SDSS spectra are insufficient for a precise orbit.",
        "sdss_repeats",
    ),
    "1327719286210329344": (
        "J1632+3505",
        "spectra",
        "No robust change in two optical spectra. The primary has separate Gaia RVs.",
        "sdss_repeats",
    ),
    "2042389925732130816": (
        "J1907+3015",
        "control",
        "The primary V478 Lyr has a 2.13 d orbit. Removing it eliminates the apparent support for a slower RV perturbation.",
        "control_adjusted",
    ),
    "6326753222355963008": (
        "G 124−62 BC",
        "control",
        "The reference star is RV variable. The apparent slow match weakens after accounting for its short-period signal. The BC identification is uncertain.",
        "control_adjusted",
    ),
    "2562743355583039616": (
        "J0122+0331",
        "control",
        "A long-period stellar orbit fits the primary HD 8291. The 300 d template does not improve that fit.",
        "control_adjusted",
    ),
    "6348511080000131072": (
        "2M2126−8140",
        "control",
        "The primary has large velocity excursions. Those data provide no direct orbit for the distant companion.",
        "gaia_controls",
    ),
    "6412595290592307840": (
        "ε Indi A",
        "control",
        "A has its own 83-visit astrometric fit and 27 transit velocities. The three-source fit uses a distance constraint and allows separate motion of A.",
        "india_binary",
    ),
    "6412596012147286784": (
        "ε Indi Ba",
        "combined",
        "The 20 d peak weakens after correcting NACO dates. Images disfavor the exact 54.70 d Gaia prediction. The joint fit to A, Ba, Bb and imaging gives a 99% circular bound of 1.46 Jupiter masses at 100 d.",
        "fors_search",
    ),
    "6412596012148550528": (
        "ε Indi Bb",
        "combined",
        "The same Gaia and imaging data give a 99% circular bound of 1.63 Jupiter masses on Bb at 100 d. One resolved CRIRES night cannot establish a period.",
        "fors_bounds",
    ),
    "5353626573566855040": (
        "Luhman 16 A",
        "combined",
        "Resolved spectra disfavor the exact 28.32 d prediction after removing the binary orbit. The joint 99% circular bound is 0.548 Jupiter masses at 30 d.",
        "lcr_nights",
    ),
    "5353626573563200384": (
        "Luhman 16 B",
        "combined",
        "The binary alone fits better. The 214.48 d benchmark lies just inside the nominal 99% region. The result depends on HST calibration and the spectra have little leverage.",
        "luhman_edge",
    ),
    "2885863400349980288": (
        "CD−35 2722 A",
        "control",
        "The bright star is RV variable. The published 171 d RV series belongs to B.",
        "gaia_controls",
    ),
    "2885863400350524160": (
        "CD−35 2722 B",
        "combined",
        "Published candidate outside the 132. The independent extraction uses many of the same photons. Gaia adds little evidence.",
        "cd_additional",
    ),
    "6843672087120107264": (
        "HD 206893 A",
        "control",
        "A primary-only Gaia case. The close companions are unresolved by Gaia. See the separate imaging analysis.",
        "gaia_rv",
    ),
}


def idx(rows, k="source_id"):
    return {r[k]: r for r in rows}


def main():
    cat = catalog()
    readings = {}
    for kind in ("companion_rvs", "imaging_positions"):
        counts = Counter()
        for r in read("results/" + kind + ".csv"):
            counts.update({i for i in (r["source_id"], r["minus_id"]) if i})
        readings[kind] = counts
    wise = {}
    for r in read("results/wise_quality.csv"):
        if r["which"] == "B" and r["era"] == "neo":
            wise[r["source_id"]] = dict(
                wise_pairs=0,
                wise_epochs=0,
                wise_note=(
                    "No separate NEOWISE match."
                    if int(r["near"]) == 0
                    else "All nearby B matches have halo flags."
                    if r["halo"] == r["near"]
                    else "NEOWISE sensitivity is too low to confirm the selected signals."
                ),
            )
    for r in read("results/imaging_positions.csv"):
        if r["instrument"] == "NEOWISE":
            w = wise[r["source_id"]]
            w["wise_epochs"] += 1
            w["wise_pairs"] += int(r["inputs"])
    gaia = idx(read("results/gaia_rv.csv"))
    plan = idx(read("input/prior_expanded_joint_inputs.csv"))
    search = idx(read("input/prior_searched.csv"))
    joint = idx(r for r in read("input/joint_shapes.csv") if r["window"] == "short")
    lit = read("results/rv_literature.csv")
    stellar = idx(read("results/stellar_screen.csv"))
    catalogue = {
        "tal": "Tal-Or",
        "cls": "California Legacy",
        "har": "Trifonov",
        "har2": "Perdelwitz",
    }
    series = defaultdict(list)
    for row in read("results/stellar_series.csv"):
        series[row["source_id"]].append(
            catalogue[row["catalogue"]] + " " + row["arm"] + " (" + row["nights"] + " nights)"
        )
    series["6439125097427143808"].append("VLT/CRIRES A, differential (4 nights)")
    for key, x in series.items():
        if key == "602033301117138560":
            x.append("close pair, component uncertain")
    spec = read("results/sdss.csv")
    former = read("input/wide_relative.csv")
    keys = {r["source_id"]: r["key"] for r in read("input/wide_ids.csv")}
    keys["2885863400350524160"] = "cd35"
    sources = read("input/sources.csv")
    pointing = defaultdict(list)
    for r in read("results/pointings.csv"):
        pointing[r["source_id"]].append(r)
    blake = defaultdict(list)
    for r in read("results/blake_summary.csv"):
        if float(r["jitter"]):
            continue
        for sid in r["source_ids"].split("|"):
            blake[sid].append(r)
    controls = idx(
        r
        for r in read("results/gaia_controls.csv")
        if r["selection"] == "trim" and r["jitter_kms"] == "0.5"
    )
    refchecks = defaultdict(list)
    for r in read("results/attribution_survey.csv"):
        if r["jitter_kms"] == "0.5" and r["selection"] == "trim":
            refchecks[r["target_id"]].append(r)
    aux = {}
    for src in sources:
        sid = src["source_id"]
        d = gaia[sid]
        hits = pointing[sid]
        s = [r for r in spec if r["source_id"] == sid]
        l = [r for r in lit if r["source_id"] == sid]
        summary = dict(
            gaia_status=d["status"],
            gaia_valid=int(d["valid"]),
            gaia_rv=d["radial_velocity"],
            gaia_rv_error=d["radial_velocity_error"],
            method=d["single_method"],
            stellar_orbit_d=d["rvs_orbit_d"],
            p_constant_j05=controls.get(sid, {}).get("p_const", ""),
            literature_rows=len(l),
            literature_duplicates=sum(r["duplicate_in_pair"] == "True" for r in l),
            blake_epochs=sum(int(r["n"]) for r in blake[sid]),
            blake_status=" | ".join(r["status"] for r in blake[sid]),
            sdss_records=len(s),
            sdss_isolated=sum(r["match"] == "isolated position" for r in s),
            apogee_screened=sum(r["admit"] == "True" for r in s),
            inherited_wide_positions=sum(r["key"] == keys.get(sid) for r in former),
        )
        for label, types in [("spec", {"spectrum"}), ("img", {"image"}), ("cube", {"cube"})]:
            ss = [r for r in hits if r["kind"] in types]
            close = [r for r in ss if r["any_within5"] == "True"]

            def dates(a):
                return len({r["date"] for r in a if r["date"]})

            summary.update(
                {
                    label + "_5d": dates(close),
                    label + "_30d": dates(ss),
                    label
                    + "_5d_unshared": dates([r for r in close if r["blended_pointing"] == "False"]),
                    label + "_5inst": " | ".join(sorted({r["instrument"] for r in close})),
                    label + "_30inst": " | ".join(sorted({r["instrument"] for r in ss})),
                }
            )
        summary["precision_catalogues"] = " | ".join(series[sid])
        aux[sid] = summary
    detail = []
    for r in sources:
        sid = r["source_id"]
        g = cat[sid]
        detail.append(dict(**r, ra=g["ra"], dec=g["dec"], G=g["phot_g_mean_mag"], **aux[sid]))
    save("results/components.csv", detail)
    # Counts from the component-resolved benchmark fits. For the two
    # brown dwarfs in epsilon Indi, give the immediate binary reference.
    ca = json.loads(Path("input/cd_pair.json").read_text())
    supers = {ca[k]["id"]: ca[k]["transits"] for k in ("target", "reference")}
    supers["6843672087120107264"] = len(read("input/hd206893_al.csv"))
    supers["6412595290592307840"] = len(read("results/india_transits.csv"))
    with np.load("input/luhman.npz") as d:
        for i, key in enumerate(["5353626573566855040", "5353626573563200384"]):
            supers[key] = int(np.sum(d["host"] == i))
    for tag, key in [("Ba", "6412596012147286784"), ("Bb", "6412596012148550528")]:
        supers[key] = sum(r["host"] == tag for r in read("input/indi_gaia.csv"))
    long = []
    for s, src in cat.items():
        if s not in search and s not in SUPP:
            continue
        a = aux[s]
        prior = search.get(s, {})
        ref = prior.get("companion_id", "")
        refs = [ref] if ref else src["links"].split("|") if src["links"] else []
        if s in SUPP:
            if s.startswith("64125960"):
                refs = [i for i in refs if i.startswith("64125960")]
            ref = refs[0] if len(refs) == 1 else ""
        route = plan.get(s, {})
        refdata = aux.get(ref, {})
        j = joint.get(s, {})
        status = route.get("status", "outside this test")
        if s in SUPP:
            status = (
                "three-source fit"
                if s.startswith("641259")
                else "primary only"
                if not refs
                else "pair fit"
            )
        label, group, comment, table = CASES.get(s, (src["name"], "", "", ""))
        sr = stellar.get(s, {})
        if sr and not group:
            comment = sr["assessment"] + ". These velocities pertain to the primary."
            table = "stellar_screen"
            group = "control"
        if s == "1669449084967779584":
            comment = "HIRES measures G 239−25 A (HIP 71898). A 45.69 d reflex of the full fitted size on A is disfavoured. NIRSPEC on B spans one night."
        if not group:
            if blake[s]:
                group = "blend"
                comment = "Multiple Gaia sources are plausible matches to one published RV series."
                table = "blake_summary"
            elif a["inherited_wide_positions"]:
                group = "imaging"
                comment = "A prior wide-separation measurement exists. Check the cadence and precision before fitting a short orbit."
                table = "coverage"
            elif a["sdss_records"]:
                group = "archive"
                comment = "SDSS catalogue match only. Verify source identity and uncertainties before use."
                table = "sdss"
            elif a["spec_5d"] or a["img_5d"] or a["cube_5d"]:
                group = "archive"
                comment = "Pointing nearby. Object identity, extraction and precision require verification."
                table = "coverage"
            elif refdata.get("gaia_valid", 0):
                group = "reference"
                comment = "Reference-star velocities only. No companion RV curve adopted."
                table = "gaia_rv"
            else:
                group = "inventory"
                comment = "No independent time series adopted for this component."
                table = "pointings"
        long.append(
            dict(
                source_id=s,
                name=label,
                original_name=src["name"],
                role=src["role"],
                focus=src["focus"],
                ra=src["ra"],
                dec=src["dec"],
                G=src["phot_g_mean_mag"],
                parallax_mas=src["parallax"],
                reference_id="|".join(refs),
                reference_name=" | ".join([cat[x]["name"] or "Gaia DR4 " + x for x in refs]),
                sep_arcsec=prior.get("sep_arcsec", ""),
                mass_scale_mj=prior.get("host_mj", ""),
                mass_basis=prior.get("mass_basis", ""),
                external_mass_note="0.060–0.075 solar masses in the orbit sampling"
                if s == FOCUS[5]
                else "",
                visits=prior.get("visits", supers.get(s, "")),
                ref_visits=route.get(
                    "ref_visits", "|".join(str(supers[i]) for i in refs if i in supers)
                ),
                joint_status=status,
                matched=j.get("matched", ""),
                matched_status=j.get("diff_status", ""),
                prior_joint_d=j.get("grid_day", ""),
                prior_joint_mas=j.get("axis_mas", ""),
                capped=j.get("at_cap", ""),
                prior_grouped_union=j.get("wild_union", ""),
                prior_independent_union=j.get("gaussian_union", ""),
                **a,
                rv_records=readings["companion_rvs"][s],
                position_records=readings["imaging_positions"][s],
                **wise.get(s, dict(wise_pairs="", wise_epochs="", wise_note="")),
                ref_gaia_status=refdata.get("gaia_status", ""),
                ref_gaia_valid=refdata.get("gaia_valid", ""),
                ref_gaia_rv=refdata.get("gaia_rv", ""),
                ref_gaia_err=refdata.get("gaia_rv_error", ""),
                ref_spec_5d=refdata.get("spec_5d", ""),
                ref_img_5d=refdata.get("img_5d", ""),
                ref_precision_catalogues=refdata.get("precision_catalogues", ""),
                stellar_trial_d=sr.get("period_d", ""),
                stellar_screen=sr.get("assessment", ""),
                checks=" | ".join(sorted({x["use"] for x in refchecks[s]})),
                followup=group,
                assessment=comment,
                details=table + ".csv",
                prior_note=prior.get("note", ""),
                reference_url=prior.get("source_url", "")
            )
        )
    core = [r for r in long if r["role"] == "search"]
    assert len(core) == 132 and len(long) == 140
    save("results/targets.csv", core)
    save("results/targets_plus.csv", long)
    print(Counter(r["followup"] for r in core))


if __name__ == "__main__":
    main()
