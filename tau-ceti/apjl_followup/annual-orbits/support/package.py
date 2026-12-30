"""Assemble the Appendix A–E tables from existing, local analysis products.

Run python3 support/package.py to write output/Supporting_data.zip, or
python3 support/package.py --check to compare every member without changing it.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
U = ROOT / "uniform/results"
E = ROOT / "extension/results"
BUNDLE = ROOT / "output/Supporting_data.zip"
FOLDER = "Gaia_AL_support/"


def load(name, directory=U):
    with (directory / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def index(name, key="source_id"):
    rows = load(name)
    by_id = {r[key]: r for r in rows}
    if len(rows) != len(by_id):
        raise ValueError("Duplicate key in " + name)
    return by_id


def table(rows, fields=None, precision=None):
    """Keep identifiers as strings. Only selected real-valued columns are rounded."""
    columns = fields.split() if fields else list(rows[0])
    numeric = set(precision.split()) if precision else set()
    if not numeric.issubset(columns):
        raise ValueError("Invalid numeric column")
    text = io.StringIO()
    writer = csv.writer(text, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    for row in rows:
        writer.writerow(
            format(float(row[k]), ".10g") if k in numeric and row[k] != "" else row[k]
            for k in columns
        )
    return text.getvalue().encode("utf-8")


def geometry():
    stars = load("geometry_stars", E)
    yield "A_geometry.tsv", table(
        stars,
        precision=("G P C Q ecl_lat ci predicted_ci discrepancy "
                   "f365 weak1_365 weak2_365 f385 weak1_385 weak2_385"),
    )
    visits = sorted(load("tau_visits"), key=lambda row: float(row["t_day"]))
    track = load("tau_track")
    if len(visits) != len(track):
        raise ValueError("Visit/track length mismatch")
    for r, o in zip(visits, track):
        if float(r["t_day"]) != float(o["day"]):
            raise ValueError("Visit/track time mismatch")
        r.update(q_al=-float(r["p_ac"]), projected_uas=o["projected_uas"])
    yield "A_tau.tsv", table(
        visits, "source_id transit_id t_day group fov ccd east north mu_e mu_n pf "
        "sigma_uas mean_uas p_al p_ac q_al projected_uas"
    )


def coverage():
    roster = load("roster")
    visits = index("coverage")
    fields = index("field")
    predictions = index("field_predictions")
    orbits = index("orbits")
    for row in roster:
        sid = row["source_id"]
        v = visits[sid]
        if any(v[k] != row[k] for k in ("band", "run", "interval")):
            raise ValueError("Sample mismatch for " + sid)
        star = fields.get(sid, orbits.get(sid))
        pred = predictions.get(sid)
        row.update(v)
        row.update(region=star["region"] if star else "",
                   offset_uas=star["offset"] if pred else "",
                   prediction_uas=pred["heldout_prediction"] if pred else "")
    yield "B_coverage.tsv", table(
        roster, "source_id random_index G run band interval status region visits groups "
        "ccd saturated gate4 offset_uas prediction_uas", "G offset_uas prediction_uas"
    )
    bounds = index("attrition_bounds", "band")
    summaries = load("fields_by_G")
    for r in summaries:
        r.update(bounds[r["band"]])
    yield "B_offsets.tsv", table(
        summaries, "band drawn retained missing negative median low high lower_possible "
        "upper_possible median_absolute_raw median_absolute_prediction contrast contrast_n "
        "visits ccd saturated gate4"
    )


def selection():
    changes = index("changes")
    tracks = index("track_checks")
    central = index("bright31")
    bright = []
    for r in load("orbits"):
        if float(r["G"]) >= 4:
            continue
        sid = r["source_id"]
        r.update(changes[sid])
        r.update(tracks[sid])
        r["named_in_K26"] = central.get(sid, {}).get("named_in_K26", "")
        bright.append(r)
    bright.sort(key=lambda r: (r["interval"] != "year", float(r["G"])))
    yield "C_bright.tsv", table(
        bright, "source_id G band interval period region visits q C power equal_C rho50_C "
        "color_C field_contrast_C rotated_median b_reference base_scale delta_s "
        "corrected_scale free_scale named_in_K26"
    )
    sims = json.loads((E / "sign_selection.json").read_text())["simulations"]["<4"]
    rows = []
    for background in ("block", "gaussian", "block_orbit"):
        for arm in ("zero", "training", "reversed"):
            x = sims[background][arm]
            y = x["year"]
            rows.append(dict(background=background, arm=arm, trials=x["trials"],
                             peaks=x["peaks"]["n"], symmetric=x["symmetric"]["n"],
                             selected=y["n"], positive=y["k"], contributing=y["contributing"],
                             pooled=y["fraction"], mean_per_cadence=y["mean_per_cadence"]))
    yield "C_selection.tsv", table(rows)
    yield "C_trials.tsv", table(
        load("sign_trials", E), "source_id background arm offset_uas trials peaks "
        "peaks_positive symmetric symmetric_positive year year_positive low low_positive "
        "high high_positive short short_positive long long_positive"
    )


def recovery():
    rows = load("search", E)
    for r in rows:
        r["injected_per_interval"] = 512 * int(r["n"])
    yield "D_recovery.tsv", table(
        rows, "group method n injected_per_interval count_flag count_ann count_year "
        "count_year_gain_over_free count_year_loss_vs_free short year long year01 year10 "
        "a0 a1 a2 a3"
    )
    yield "D_width.tsv", table(
        load("tail_summary", E), "group method n n_MAD n_tail median_ratio triggers "
        "year year01 year10 free primary"
    )


def joint():
    cases = json.loads((U / "cases.json").read_text())
    fits, series = [], []
    for target in ("tau", "hd"):
        c = cases[target]
        rv = c["rv"]
        for model in ("baseline", "intercept"):
            r = c[model]
            info = dict(target=target, model=model, period_day=c["period"],
                        alpha_mas=r["alpha_mas"], inc_deg=r["inc"], K_ms=r["K"],
                        chi2_gain=r["gain"], nominal_K_ms=rv["K"],
                        phase_K_ms=rv["B"], phase_se_ms=rv["se"],
                        phase_floor_ms=rv["minimum"], measured_rms_ms=rv["rms"])
            for block in "GHV":
                for stat in ("N", "gain"):
                    key = block + "_" + stat
                    info[key] = r[key]
            fits.append(info)
            for point in load(target + "_" + model + "_data"):
                series.append(dict(target=target, model=model, **point))
    yield "E_fits.tsv", table(fits)
    yield "E_series.tsv", table(series)


def members():
    files = {name: (HERE / name).read_bytes() for name in ("README.md", "check_data.py")}
    for generator in (geometry, coverage, selection, recovery, joint):
        for name, content in generator():
            if name in files:
                raise ValueError("Duplicate archive member")
            files[name] = content
    ledger = "".join(hashlib.sha256(data).hexdigest() + "  " + name + "\n"
                     for name, data in sorted(files.items()))
    files["SHA256SUMS"] = ledger.encode("ascii")
    return {FOLDER + name: data for name, data in files.items()}


def verify(package, files):
    with zipfile.ZipFile(package) as archive:
        if sorted(archive.namelist()) != sorted(files) or archive.testzip() is not None:
            raise ValueError("Unexpected members or CRC failure in " + str(package))
        for name, data in files.items():
            if archive.read(name) != data:
                raise ValueError("Stale archive member " + name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="check only, do not write")
    args = parser.parse_args()
    files = members()
    if args.check:
        verify(BUNDLE, files)
    else:
        BUNDLE.parent.mkdir(parents=True, exist_ok=True)
        tmp = BUNDLE.with_suffix(".zip.new")
        with zipfile.ZipFile(tmp, "w") as archive:
            for name, data in files.items():
                item = zipfile.ZipInfo(name, date_time=(2026, 12, 30, 0, 0, 0))
                item.create_system = 3
                item.external_attr = 0o100644 << 16
                archive.writestr(item, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
        verify(tmp, files)
        tmp.replace(BUNDLE)
    for name, data in files.items():
        if name.endswith(".tsv"):
            print(name, data.count(b"\n") - 1, "rows")
    print("Verified", BUNDLE.relative_to(ROOT), BUNDLE.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
