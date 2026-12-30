"""Supporting diagnostics. Never feed any results back into the selection."""
import argparse
from pathlib import Path
import json

import numpy as np
from select_stars import OUT, DATA, LABELS, read, index, save, dump
from summarize import col, med, matching, typical


def describe(path, preview=False):
    orbit = list(read(path / "orbits.tsv"))
    fields = list(read(path / "field.tsv"))
    changes = index(path / "changes.tsv")
    checks = index(path / "track_checks.tsv")
    predictions = index(path / "field_predictions.tsv")
    refs = {x["band"]: x for x in read(path / "fields_by_G.tsv")}
    nc = index(DATA / "nearby.tsv")
    assert {x["source_id"] for x in orbit} == set(checks) == set(changes)
    assert {x["source_id"] for x in fields} == set(predictions)
    assert len(set(nc) & set(checks)) == 3 and not set(nc) & set(predictions)
    sample = []
    for r in orbit:
        a = r["source_id"]
        track = checks[a]
        if r["interval"] == "year" and float(r["G"]) < 4:
            sample.append(
                dict(
                    source_id=a,
                    G=r["G"],
                    P=r["period"],
                    q=r["q"],
                    C=r["C"],
                    power=r["power"],
                    region=r["region"],
                    visits=r["visits"],
                    color_C=track["color_C"],
                    field_contrast_C=track["field_contrast_C"],
                    equivalent_b=r["equivalent"],
                    bin_median=changes[a]["b_reference"],
                    s=r["scale"],
                    new_s=changes[a]["corrected_scale"],
                    free_s=r["free_scale"],
                    named_in_K26=int(a in nc),
                )
            )
    sample.sort(key=lambda z: float(z["G"]))
    assert len(sample) == 31
    save(path / "bright31.tsv", sample)
    leave = []
    for k in LABELS:
        a = matching(fields, "band", k)
        ref = refs[k]
        assert len(a) == int(ref["n"])
        y = col(a, "offset")
        region = col(a, "region")
        for code in np.unique(region):
            ii = region == code
            c = np.median(y[~ii])
            v = y[ii]
            assert all(
                abs(float(predictions[r["source_id"]]["heldout_prediction"]) - c) < 1.0e-8
                for r, m in zip(a, ii)
                if m
            )
            leave.append(
                dict(
                    band=k,
                    omitted_region=int(code),
                    test_size=len(v),
                    train_size=int(sum(~ii)),
                    training_median=c,
                    test_median=np.median(v),
                    raw_med_ae=np.median(abs(v)),
                    adjusted_med_ae=np.median(abs(v - c)),
                )
            )
    save(path / "region_folds.tsv", leave)
    details = []
    for k in LABELS:
        a = matching(fields, "band", k)
        ref = refs[k]
        for run in ("supp", "main"):
            b = [
                x for x in orbit if x["band"] == k and x["run"] == run and x["interval"] == "year"
            ]
            if not b:
                continue
            C = col(b, "C")
            s = col(b, "scale")
            deriv = col(b, "slope")
            adjusted = s + deriv * float(ref["median"])
            assert np.allclose(
                adjusted, col([changes[r["source_id"]] for r in b], "corrected_scale")
            )
            M = col(b, "region")
            N = col(a, "region")
            med_out = {j: np.median(col(a, "offset")[N != j]) for j in np.unique(M)}
            alt = np.array([med_out[j] for j in M]) * deriv
            # Independent uncertainty in the field median only, at fixed tracks.
            y, z = float(ref["low"]), float(ref["high"])
            min_b = 0.0 if y <= 0 <= z else min(abs(y), abs(z))
            max_b = max(abs(y), abs(z))
            color = col([checks[r["source_id"]] for r in b], "color_C")
            fov = col([checks[r["source_id"]] for r in b], "field_contrast_C")
            details.append(
                dict(
                    band=k,
                    run=run,
                    n=len(b),
                    field_n=len(a),
                    G_field=med(a, "G"),
                    G_orbit=med(b, "G"),
                    C_positive=sum(C > 0),
                    color_valid=sum(np.isfinite(color)),
                    color_flips=sum(color * C < 0),
                    fov_valid=sum(np.isfinite(fov)),
                    fov_flips=sum(fov * C < 0),
                    s_median=typical(s),
                    adj_s_median=typical(adjusted),
                    positive_to_negative=sum((s > 0) & (adjusted < 0)),
                    below_half=sum(abs(adjusted) < 0.5),
                    percent=100 * typical(abs(deriv)) * abs(float(ref["median"])),
                    low_percent=100 * typical(abs(deriv)) * min_b,
                    high_percent=100 * typical(abs(deriv)) * max_b,
                    omit_region_percent=100 * typical(abs(alt)),
                    omit_region_expected_sign=sum(alt < 0),
                )
            )
    save(path / "stability.tsv", details)
    # Report location of the faint formal-precision split without selecting on it.
    def dist(rows):
        return [float(t) for t in np.percentile(col(rows, "G"), [0, 25, 50, 75, 100])]

    extra = dict(
        orbit_G=dist(orbit),
        field_G=dist(fields),
        field_contrasts_finite=int(sum(np.isfinite(col(fields, "contrast")))),
        below4_without_K26=[
            sum(float(r["C"]) > 0 for r in sample if not r["named_in_K26"]),
            sum(not r["named_in_K26"] for r in sample),
        ],
        below4_regions=len({r["region"] for r in sample}),
        blueprints=dict(
            time_units="TCB days from J2017.5",
            al_unit="microarcseconds",
            year="310 <= P < 410",
            precision="a divided by its formal error",
        ),
    )
    if not preview:
        cov = index(path / "coverage.tsv")
        params = index(DATA / "ccd_known.tsv.gz")
        for name in json.loads((DATA / "ccd_urls.json").read_text()):
            params.update(index(DATA / name))
        assert set(params) == set(cov)
        extra["two_parameter_drawn"] = sum(x["astrometric_params"] == "3" for x in params.values())
        extra["two_parameter_passed"] = sum(
            x["astrometric_params"] == "3" and cov[s]["status"] == "ok" for s, x in params.items()
        )
        history = []
        for name in ["field", "main", "supp"]:
            selected = fields if name == "field" else matching(orbit, "run", name)
            for k in LABELS:
                rows = matching(selected, "band", k)
                if not rows:
                    continue
                for after in [True, False]:
                    r = [
                        d
                        for d in rows
                        if cov[d["source_id"]]["packet"].startswith("new/") == after
                    ]
                    if not r:
                        continue
                    info = dict(
                        role=name,
                        band=k,
                        in_local_cache_before_study=int(not after),
                        retained=len(r),
                        year_n="",
                        year_positive="",
                        year_C="",
                        field_offset="",
                    )
                    if name == "field":
                        info["field_offset"] = med(r, "offset")
                    else:
                        year = matching(r, "interval", "year")
                        info.update(
                            year_n=len(year),
                            year_positive=int(sum(col(year, "C") > 0)),
                            year_C=med(year, "C"),
                        )
                    history.append(info)
        save(path / "cache_overlap.tsv", history)
        extra["field_gate4_all"] = int(sum(float(r["ccd"]) == float(r["gate4"]) for r in fields))
    dump(path / "diagnostics.json", extra)
    print("Bright orbits", len(sample), "field folds", len(leave), "central groups", len(details))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--preview", type=Path)
    args = p.parse_args()
    if args.preview:
        assert args.preview.resolve() != OUT.resolve()
    describe(args.preview or OUT, args.preview is not None)
