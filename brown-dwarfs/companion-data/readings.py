"""Curated observational time series for reuse. No new measurements are fit here.

Retain reported times and units in the original tables. Only selected measurements
are copied. Each row points back to the local reduction and records the observable,
reference component and use. A date can involve many spectra or multiple filters.
"""
from collections import defaultdict
from datetime import date
from math import atan2, cos, degrees, hypot, radians, sin, sqrt

from inventory import FOCUS, read, save
from queries import catalog
from scr_input import A as SCR_A
from scr_input import B as SCR_B
from targets import CASES
from wise import FIELDS

LU_A, LU_B = "5353626573566855040", "5353626573563200384"
BA, BB = "6412596012147286784", "6412596012148550528"
CD = "2885863400350524160"
PAPER_1510 = "https://arxiv.org/pdf/2001.07175#page=33"
BLAKE = "https://arxiv.org/abs/1008.3874"
CD_PAPER = "https://arxiv.org/pdf/2607.05193#page=12"
NACO = "https://arxiv.org/pdf/2205.08077#page=8"
BEDIN = "https://academic.oup.com/mnras/article/470/1/1140/3896221"


def table(key):
    return read(f"results/{key}.csv")


def velocity(
    sid,
    inst,
    epoch,
    value,
    error,
    origin,
    usage,
    note,
    *,
    kind="RV",
    clock="BJD_TDB",
    minus="",
    earlier="",
    products="",
    paper="",
    label="",
    row="",
    extra="",
):
    assert (kind == "difference between dates") == bool(earlier)
    assert (kind == "difference between components") == bool(minus)
    assert float(error) > 0.0
    return dict(
        target=CASES[sid][0],
        source_id=sid,
        minus_id=minus,
        instrument=inst,
        observable=kind,
        epoch=epoch,
        time_standard=clock,
        earlier_epoch=earlier,
        rv_kms=value,
        sigma_kms=error,
        calibration_prior_kms=extra,
        usage=usage,
        note=note,
        products=products,
        origin=f"results/{origin}.csv",
        origin_key=row,
        published_label=label,
        reference=paper,
    )


def both_usable():
    # Same detector selection as lcr_rv.ingest, without needing a spectral cache.
    pairs = defaultdict(dict)
    ids = defaultdict(set)
    for r in table("lcr_lock"):
        if r["lock"] == r["profile_ok"] == "True":
            pairs[r["frame"], r["chip"]][r["host"]] = r
    for pair in pairs.values():
        if {"A", "B"} <= set(pair):
            a, b = pair["A"], pair["B"]
            if abs(float(a["zero"]) - float(b["zero"])) <= 2.8:
                ids[a["night"]].add(a["dp_id"])
    return ids


def velocities():
    for r in table("rv1510"):
        published = r["instrument"] == "NIRSPEC"
        yield velocity(
            r["source_id"],
            r["instrument"],
            r["bjd_tdb"],
            r["rv_kms"],
            r["sigma_kms"],
            "rv1510",
            "published" if published else "additional night",
            "Archive time replaces displaced published label. Symmetrized errors."
            if published
            else "Working error. Two products form a single night. Allow offset from NIRSPEC.",
            products=r["products"],
            paper=PAPER_1510 if published else "",
            label=r["published_label"] if published else "",
            row=r["date"],
            extra="" if published else 1.0,
        )
    for r in table("gj_extended"):
        old = r["status"] == "published"
        yield velocity(
            FIELDS["gj1048"],
            "NIRSPEC" if old else "UVES",
            r["date_jd"],
            r["rv_kms"],
            r["sigma_kms"],
            "gj_extended",
            "published" if old else "sensitivity only",
            "Retain rounded HJD."
            if old
            else "Provisional velocity. Low precision and different zero point.",
            clock=r["scale"],
            products="" if old else r["origin"],
            paper=BLAKE if old else "",
            row=r["date_jd"],
        )
    bykey = {r["key"]: r["dp_id"] for r in table("uv_multi_products")}
    bykey["target"] = next(r["koaid"] for r in table("hires_stars") if r["key"] == "target")
    for r in table("koe_velocity"):
        keck = r["source"] == "HIRES"
        yield velocity(
            FIELDS["koe"],
            r["source"],
            r["bjd_tdb"],
            r["rv_kms"],
            r["error"],
            "koe_velocity",
            "additional night" if keck else "nightly estimate",
            "Working error. Allow offset from UVES."
            if keck
            else "Working error. Check sensitivity to UVES settings.",
            products="|".join(bykey[i] for i in r["targets"].split("|")),
            row=r["obs"],
            extra=1.0 if keck else "",
        )
    files = defaultdict(list)
    for r in read("input/sips_files.csv"):
        files[r["key"]].append(r["dp_id"])
    for r in table("sips_test"):
        if r["variant"] == "main" and float(r["noise_floor"]) == 1.0:
            yield velocity(
                r["source_id"],
                "CRIRES+",
                r["bjd2"],
                r["median"],
                r["se_adopted"],
                "sips_test",
                "change",
                "Second minus first. Working error on the difference. Both sources in the same slit.",
                kind="difference between dates",
                earlier=r["bjd1"],
                row=r["which"],
                products="|".join(files[r["start"]] + files[r["end"]]),
            )
    ids = both_usable()
    for r in table("lcr_nights"):
        assert len(ids[r["night"]]) == int(r["exposures"])
        yield velocity(
            LU_A,
            "CRIRES",
            r["bjd_tdb"],
            r["dv_kms"],
            r["working_kms"],
            "lcr_nights",
            "overlap with published data" if r["control"] == "True" else "nightly difference",
            "A minus B before binary subtraction. Fit the orbit and a constant. Do not add the published RVs again.",
            kind="difference between components",
            minus=LU_B,
            products="|".join(sorted(ids[r["night"]])),
            row=r["night"],
        )
    opt = {(r["source_id"], r["mjd"]): r["identifier"] for r in table("sdss_products")}
    for r in table("sdss_repeats"):
        if (
            r["source_id"] == FOCUS[3]
            and r["matched_width_px"] == "1.6"
            and (r["first_A"], r["last_A"]) == ("6700", "9180")
        ):
            yield velocity(
                r["source_id"],
                "SDSS",
                r["second"],
                r["delta_kms"],
                r["mc_sigma"],
                "sdss_repeats",
                "diagnostic",
                "Second minus first. Monte Carlo scatter. Template and resolution matter.",
                clock="MJD survey date",
                earlier=r["first"],
                kind="difference between dates",
                row="6700-9180 Angstrom, width 1.6 px",
                products="|".join(opt[r["source_id"], k] for k in (r["first"], r["second"])),
            )
    cr = {r["file"]: r["dp_id"] for r in table("crires_inventory") if r["file"]}
    for r in table("cd_earth"):
        yield velocity(
            CD,
            "CRIRES+",
            r["bjd_tdb"],
            float(r["published"]) / 1000,
            float(r["err"]) / 1000,
            "cd_earth",
            "published comparison",
            "Outside main sample. Original relative zero point. Product IDs indicate overlap only.",
            kind="relative RV",
            products=cr.get(r["file"], ""),
            row=r["row"],
            paper=CD_PAPER,
        )
    for r in table("cd_additional"):
        if r["usable"] == "True":
            match = [
                v
                for k, v in cr.items()
                if abs(float(k.split("_")[-2]) - float(r["bjd_tdb"]) + 2400000.5) < 0.75
            ]
            assert len(match) == 1
            yield velocity(
                CD,
                "CRIRES+",
                r["bjd_tdb"],
                float(r["derived_relative_ms"]) / 1000,
                float(r["working_error"]) / 1000,
                "cd_additional",
                "calibration check",
                "Zero point learned from overlapping RVs. No independent detection or extra fitted epoch.",
                kind="relative RV",
                products=match[0],
                row=r["date"],
            )


def position(
    sid,
    inst,
    epoch,
    e,
    n,
    se,
    sn,
    origin,
    *,
    minus="",
    kind="relative position",
    clock="MJD",
    cov=0.0,
    band="",
    count=1,
    visit="",
    note="",
    origin_key="",
    paper="",
    products="",
    parity="",
):
    assert (kind == "single residual") == (not minus)
    assert abs(float(cov)) < float(se) * float(sn) and min(float(se), float(sn)) > 0
    xy = kind == "relative position"
    return dict(
        target=CASES[sid][0],
        source_id=sid,
        minus_id=minus,
        instrument=inst,
        band=band,
        observable=kind,
        epoch=epoch,
        time_standard=clock,
        visit=visit,
        inputs=count,
        east_mas=e,
        north_mas=n,
        sigma_e_mas=se,
        sigma_n_mas=sn,
        cov_en_mas2=cov,
        sep_mas=hypot(float(e), float(n)) if xy else "",
        pa_deg=degrees(atan2(float(e), float(n))) % 360 if xy else "",
        scan_parity=parity,
        note=note,
        products=products,
        origin=origin,
        origin_key=origin_key,
        reference=paper,
    )


def astrometry():
    cat = catalog()
    for r in read("input/scr_relative.csv"):
        phase = radians(float(r["pa_deg"]))
        s, c = sin(phase), cos(phase)
        rho = float(r["sep_mas"])
        a = float(r["sigma_sep"]) ** 2
        b = (rho * radians(float(r["sigma_pa"]))) ** 2
        epoch = (date.fromisoformat(r["date"]) - date(1858, 11, 17)).days + 0.5
        yield position(
            SCR_B,
            "VLT/NACO",
            epoch,
            rho * s,
            rho * c,
            sqrt(a * s * s + b * c * c),
            sqrt(a * c * c + b * s * s),
            "input/scr_relative.csv",
            minus=SCR_A,
            clock="MJD, date only at assumed UT noon",
            cov=(a - b) * s * c,
            visit=r["date"],
            origin_key=r["date"],
            note="B minus A. Published uncertainty. The binary fit adds a 2 mas floor per coordinate.",
            paper=r["reference"],
        )
    for r in table("scr_epochs"):
        if r["adopt"] != "True":
            continue
        inst = "VLT/ERIS NIX" if r["instrument"] == "ERIS" else "VLT/NACO"
        yield position(
            SCR_B,
            inst,
            r["mjd"],
            r["east"],
            r["north"],
            r["se"],
            r["sn"],
            "results/scr_epochs.csv",
            minus=SCR_A,
            clock="MJD UTC",
            band=r["band"],
            count=r["n"],
            visit=r["date"],
            cov=r["cov"],
            origin_key=r["date"] + " " + r["band"],
            products=r["files"],
            note="B minus A. Marginal uncertainties include assumed scale and north errors. Use scr_positions.csv for shared plate terms.",
        )
    for r in table("fors_epochs"):
        if r["accepted"] != "True":
            continue
        yield dict(
            target=CASES[BB][0],
            source_id=BB,
            minus_id=BA,
            instrument="VLT/FORS2",
            band="I_BESS",
            observable="projected position",
            epoch=r["mjd"],
            time_standard="MJD UTC",
            visit=r["date"],
            inputs=r["n_keep"],
            axis_pa_deg=r["axis_pa"],
            projected_mas=r["projected"],
            sigma_projected_mas=r["uncertainty"],
            products=r["products"],
            origin="results/fors_epochs.csv",
            origin_key=r["date"],
            note="Bb minus Ba, projected perpendicular to the zenith. Multiply east by sin(axis_pa_deg) and north by cos(axis_pa_deg), then add. Angles in degrees.",
        )
    for r in table("indi_extra"):
        if r["adopt"] != "True":
            continue
        yield position(
            BB,
            "VLT/NACO",
            r["mjd"],
            r["east"],
            r["north"],
            r["se"],
            r["sn"],
            "results/indi_extra.csv",
            minus=BA,
            clock="MJD UTC",
            count=r["n_keep"],
            band=r["band"],
            visit=r["date"],
            cov=r["cov"],
            origin_key=r["date"],
            products=r["files"],
            note="Bb minus Ba. New measurement with same-day J calibration and atmospheric colour correction. See indi_extra.csv for alternative centroids.",
        )
    windows = {float(r["printed_year"]): r for r in table("indi_naco_log")}
    for r in read("input/indi_relative.csv"):
        w = windows[float(r["year"])]
        theta = radians(float(r["pa_deg"]))
        s, c = sin(theta), cos(theta)
        rho = float(r["sep_mas"])
        a = float(r["err_sep_mas"]) ** 2
        b = (rho * radians(float(r["err_pa_deg"]))) ** 2
        yield position(
            BB,
            "VLT/NACO",
            w["mjd_mid"],
            rho * s,
            rho * c,
            sqrt(a * s * s + b * c * c),
            sqrt(a * c * c + b * s * s),
            "input/indi_relative.csv",
            minus=BA,
            clock="MJD UTC, estimated ESO window midpoint",
            band=w["bands"],
            count=w["n_reported"],
            cov=(a - b) * s * c,
            visit=w["date"],
            note="Bb minus Ba. Published position at approximate time of the observing sequence. The exact retained frame list is unknown. See indi_naco_log.csv.",
            origin_key=r["year"],
            paper=NACO,
        )
    for r in table("indi_epochs"):
        instr = r["instrument"]
        data = [
            a
            for a in table("image_measures")
            if a["status"] == "use" and int(float(a["mjd"])) == int(float(r["mjd_mid"]))
        ]
        products = sorted({a["parent"] for a in data})
        assert len(products) == int(r["files"])
        inst = ("HST/" if instr in ("NICMOS", "ACS") else "JWST/") + (
            "NIRSpec" if instr == "NIRSPEC" else instr
        )
        yield position(
            BB,
            inst,
            r["mjd_mid"],
            r["east"],
            r["north"],
            r["sigma_mas"],
            r["sigma_mas"],
            "results/indi_epochs.csv",
            minus=BA,
            count=r["files"],
            band="|".join(sorted({a["band"] for a in data})),
            visit=r["date"],
            note="Bb minus Ba. One position per visit. Working uncertainty shared across channels.",
            origin_key=r["date"],
            products="|".join(products),
        )
    for r in read("input/luhman_relative.csv"):
        yield position(
            LU_B,
            "HST/WFC3",
            r["year"],
            r["east_mas"],
            r["north_mas"],
            r["sigma_mas"],
            r["sigma_mas"],
            "input/luhman_relative.csv",
            minus=LU_A,
            clock="year as tabulated",
            band=r["band"],
            visit=r["visit"],
            note="B minus A in HST orientation. Group by visit. "
            + ("Alternate filter only." if r["band"] != "F814W" else "Nominal filter."),
            origin_key=r["id"],
            paper=BEDIN,
        )
    names = dict(gmos="Gemini/GMOS", naco="VLT/NACO", sofi="NTT/SOFI", ao="Keck/NIRC2")
    for r in table("ground_epochs"):
        sid = r["source_id"]
        yield position(
            sid,
            names[r["inst"]],
            r["mjd"],
            r["east"],
            r["north"],
            r["adopted_mas"],
            r["adopted_mas"],
            "results/ground_epochs.csv",
            minus=cat[sid]["links"],
            band=r["filters"],
            count=r["n"],
            visit=r["date"],
            note="B minus the AaAb photocentre."
            if sid == FOCUS[1]
            else "B minus A. Wide separation.",
            origin_key=r["date"],
        )
    lookup = defaultdict(list)
    for r in table("vista_plates"):
        if (r["role"], r["profile"], r["admit"], r["band"]) == ("target", "moffat", "1", "Ks"):
            lookup[r["source_id"], str(int(float(r["mjd"])))].append(r["dp_id"])
    for table_name in ("al_ir_nights", "infrared_nights"):
        for r in table(table_name):
            if table_name == "al_ir_nights":
                if (r["images"], r["profile"], r["band"]) != ("vista", "moffat", "Ks"):
                    continue
                sid = FOCUS[5]
                virac = False
            else:
                sid = r["source_id"]
                virac = r["series"] == "virac_Ks"
                if not virac and not (sid == FOCUS[2] and r["series"] == "tile_moffat_plate"):
                    continue
            files = [] if virac else lookup[sid, r["night"]]
            assert virac or len(files) == int(r["n"])
            yield position(
                sid,
                "VIRAC2" if virac else "VISTA/VIRCAM",
                r["mjd"],
                r["east"],
                r["north"],
                r["se"],
                r["sn"],
                "results/" + table_name + ".csv",
                kind="single residual",
                count=r["n"],
                band="Ks",
                visit=r["night"],
                note="Source minus Gaia propagation in the infrared frame. Refit offset, drift and parallax.",
                origin_key=r["night"],
                products="|".join(files),
            )
    for r in table("wise_epochs"):
        if (r["cut"], r["centroid"], r["era"]) != ("good", "robust", "neo"):
            continue
        sid = FIELDS[r["field"]]
        yield position(
            sid,
            "NEOWISE",
            r["mjd"],
            r["east"],
            r["north"],
            hypot(float(r["se"]), 15.0),
            hypot(float(r["sn"]), 15.0),
            "results/wise_epochs.csv",
            kind="relative residual",
            minus=cat[sid]["links"],
            band="W1+W2",
            count=r["n"],
            cov=r["cov"],
            visit=r["date"],
            parity=r["parity"],
            note="B minus A after separate Gaia propagation. Includes 15 mas floor. Average model over frames.",
            origin_key=r["field"] + " " + r["date"],
        )


def stellar():
    for row in table("stellar_nights"):
        yield dict(
            **row,
            origin="results/stellar_nights.csv",
            products="",
            note="Keep a separate velocity zero for each catalogue and arm. Check for repeated observations.",
        )
    for row in table("scr_primary"):
        yield dict(
            source_id=SCR_A,
            name=row["host"],
            catalogue="ESO CRIRES",
            arm="CRIRES 2295.776",
            identifier="089.C-0649(A)",
            single_source=True,
            night=int(float(row["bjd_tdb"])),
            n=row["n"],
            bjd=row["bjd_tdb"],
            rv_ms=1000.0 * float(row["relative_kms"]),
            formal_ms="",
            mad_ms="",
            span_ms="",
            work_ms=1000.0 * float(row["work_kms"]),
            day=row["dt"],
            suspect=False,
            origin="results/scr_primary.csv",
            products=row["files"],
            note="Dominant trace of A. Zero-mean relative velocities from pairwise shifts. Adopted 300 m/s floor. Secondary light may be present.",
        )


def main():
    save("results/primary_rvs.csv", stellar())
    rv = list(velocities())
    im = list(astrometry())
    for label, data in [("companion_rvs", rv), ("imaging_positions", im)]:
        assert len(
            {(r["source_id"], r["instrument"], r["epoch"], r["origin_key"]) for r in data}
        ) == len(data)
        save("results/" + label + ".csv", data)
        print(label, len(data), len(set(r["source_id"] for r in data)), "first components")


if __name__ == "__main__":
    main()
