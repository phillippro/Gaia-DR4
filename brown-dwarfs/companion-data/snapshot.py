"""Freeze a small input extract from the adjacent Gaia survey and imaging work."""
import json
import shutil
import sys
from pathlib import Path

from inventory import FOCUS, IMG, SOURCE, read, save, sha


def extract():
    sources = read("input/sources.csv")
    targets = {r["source_id"] for r in sources}
    selected = set(FOCUS) | {
        "4963614887043331072",
        "4992141475709008128",
        "824017070904063488",
        "5125415028162047488",
        "6450595924275742848",
        "6450595924277607040",
        "602033399901490560",
        "1327719286210329344",
        "692611412610605440",
    }
    ids = set(selected)
    for r in sources:
        if r["source_id"] in selected:
            ids.update(r["links"].split("|"))
    obs = SOURCE / "observed"
    out = SOURCE / "results"
    origins = {}

    def record(p):
        v = dict(sha256=sha(p), path=str(p))
        if p.with_suffix(".json").is_file() and p.parent == obs:
            j = json.loads(p.with_suffix(".json").read_text())
            v["url"] = j.get("url")
            if j.get("sha256"):
                assert j.get("sha256") == v["sha256"]
        origins[p.name] = v

    def subset(p, rows=None, cols=None, name=None):
        record(p)
        if rows is None:
            rows = read(p)
        if isinstance(cols, str):
            cols = cols.split()
        save(Path("input") / (name or p.name), rows, cols)

    def take(p, name=None):
        record(p)
        shutil.copyfile(p, Path("input") / (name or p.name))

    for table in [
        "expanded_joint_inputs",
        "sips",
        "searched",
        "relative_shapes",
        "long_checks",
        "photometry",
    ]:
        subset(out / (table + ".csv"), name="prior_" + table + ".csv")
    for f in (
        "searched",
        "crossmatch",
        "ucs_models",
        "joint_shapes",
        "relative_visits",
        "long_physics",
    ):
        p = out / (f + ".csv")

        if f == "searched":
            record(p)
            continue
        subset(
            p,
            [
                r
                for r in read(p)
                if r["source_id"] in (ids if f in ("relative_visits", "long_physics") else targets)
            ],
        )
    for f in ["relative_shapes", "relative", "joint_shape_grid"]:
        p = out / (f + ".csv")
        subset(p, [r for r in read(p) if r["source_id"] in ids and r["window"] == "short"])
    for stem in ["ucs_field2", "ucs_resolved"]:
        file = obs / (stem + ".csv")
        subset(
            file,
            [
                r
                for r in read(file)
                if r["source_id"]
                in {"602033301117138432", "602033301117138560", "602033399901490560"}
            ],
            name="j0844_" + file.name,
        )
    nss = obs / "counterpart_nss_two_body_orbit.csv"
    allorb = [
        r
        for r in read(nss)
        if r["source_id"] in targets
        and r["solution_type"]
        in ("Orbital", "OrbitalAlternative", "AstroSpectroSB1", "AstroSpectroSB2")
    ]
    subset(
        nss,
        allorb,
        "source_id solution_type period period_error eccentricity eccentricity_error t_periastron t_periastron_error inclination inclination_error arg_periastron arg_periastron_error pos_ascending_node pos_ascending_node_error semi_major_axis semi_major_axis_error parallax parallax_error a_thiele_innes b_thiele_innes f_thiele_innes g_thiele_innes",
        "nss.csv",
    )
    dr3 = {r["dr3_source_id"] for r in read("input/crossmatch.csv") if r["dr3_source_id"]}
    dr3 |= {r["dr3_id"] for r in read("input/ucs_models.csv") if r["dr3_id"]}
    dr3 |= targets
    u = obs / "ucdc.csv"
    subset(
        u,
        [r for r in read(u) if r["source_id"] in dr3],
        "source_id sys_num short_name discovery_name rv err_rv rv_ref ra dec epoch sptopt sptnir",
    )
    p = obs / "ucs_main.csv"
    names = {r["ucs_name"] for r in read("input/ucs_models.csv")}
    rows = [r for r in read(p) if r["sourceID_Gaia_DR3"] in dr3 or r["name"] in names]
    subset(
        p,
        rows,
        "name name_simbad designation_2mass epoch_2mass J_2MASS Ks_2MASS rv_lit rverr_lit ref_rv_lit rv_Gaia rverr_Gaia flags_Gaia rv_formula rverr_formula ref_rv_formula sourceID_Gaia_DR3 ref_discovery",
    )
    pn = obs / "ucs_binaries.csv"
    links = [r for r in read(pn) if r["name"] in {x["name"] for x in rows}]
    subset(
        pn,
        links,
        "name designation_binary type_binary sep_bin seperr_bin epoch_bin ref_epoch_bin ref_orbit_bin orbitqual_status_formula",
    )
    pre = obs / "ucs_references.csv"
    refs = {v for r in rows + links for k, v in r.items() if k.startswith("ref_") and v}
    subset(pre, [r for r in read(pre) if r["code_ref"] in refs], "code_ref ADSkey_ref title_ref")
    take(SOURCE / "nirspec.csv")
    take(Path("../combined-followup/input/rv.dat"), "cd_rv.dat")
    take(Path("../combined-followup/input/image_source.json"), "binary_fits.json")
    for name in [
        "wide_relative",
        "indi_relative",
        "luhman_relative",
        "luhman_ground",
        "luhman_timing",
    ]:
        take(IMG / "input" / (name + ".csv"))
    take(IMG / "input/systems.csv", "wide_ids.csv")
    parent = Path("../combined-followup")
    take(parent / "input/luhman.npz")
    take(parent / "tables/luhman_peaks.csv")
    take(parent / "tables/cd_curve.csv")
    take(parent / "tables/cd_models.csv")
    take(parent / "tables/cd_pair.json")
    take(Path("../host-test-gaia/input/gaia_al.csv"), "hd206893_al.csv")
    take(parent / "tables/cd_rv_blind.csv")
    subset(
        out / "attribution.csv", [r for r in read(out / "attribution.csv") if r["source_id"] in ids]
    )
    subset(
        out / "relative_shapes.csv",
        [r for r in read(out / "relative_shapes.csv") if r["source_id"] in ids],
        "source_id companion_id name window grid_day ecc phase score gain axis_mas at_cap A F B G",
        "all_relative_shapes.csv",
    )
    take(parent / "tables/wide_models.csv", "original_wide.csv")
    take(parent / "tables/wide_pair.json", "original_pair.json")
    sys.path.insert(0, str((parent / "lib").resolve()))
    import fit_pair
    import numpy as np

    short = {}
    for label, sid in [("B", FOCUS[1]), ("A", "6212595980928732032")]:
        p = parent / "input" / (sid + ".xml")
        record(p)
        t = fit_pair.read_epochs(p, sid)
        for k in ["angle", "day", "jd", "al", "private", "parallax"]:
            short[label + "_" + k] = getattr(t, k)
    np.savez_compressed("input/keck_pair.npz", **short)
    sys.path.insert(0, str(SOURCE.resolve()))
    import epochs
    import pandas as pd
    import resolved

    frames = []
    done = set()
    for row in resolved.inputs():
        if row["source_id"] not in ids:
            continue
        for k, b in [("source_id", "source_batch"), ("companion_id", "reference_batch")]:
            sid = row[k]
            if sid in done:
                continue
            p = obs / (row[b] + ".csv")
            record(p)
            data = epochs.read_file(p)[0]
            d, how = epochs.select(data[data.source_id == sid].sort_values("day"), 2)
            frames.append(d.assign(choice=how))
            done.add(sid)
    data = pd.concat(frames)
    data[
        [
            "source_id",
            "transit_id",
            "day",
            "u",
            "v",
            "pf",
            "colour",
            "y",
            "sigma",
            "n",
            "multi",
            "choice",
        ]
    ].to_csv("input/scans.csv", index=False)
    assert ids == done, ids - done
    Path("input/provenance.json").write_text(json.dumps(origins, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    extract()
