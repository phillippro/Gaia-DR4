"""Recompute and check key statistics from the private archives and record provenance."""
import csv
import json
import platform
import subprocess
import astropy
import matplotlib
import numpy as np
import rebound
import scipy
import sklearn
from secular import OUT, HERE, BASE, sha, integrate, parameters, take
from fourth import fourth_parameters, integrate4
from statistics_report import FITS, archive, report
from variants import draws
from viewer import payload


def check_trajectories(case, mode, full, stats):
    x, meta = archive(case, mode)
    part = take(full, x["idx"])
    orig = report(part, x, meta)
    for key, value in orig.items():
        if stats[key] != value:
            raise AssertionError(f"Summary mismatch {case} {mode} {key}")
    choose = np.array(
        [0, len(x["idx"]) // 2, len(x["idx"]) - 1, np.argmin(x["emin"]), np.argmin(x["duration"])]
    )
    if mode in ["cold4", "random4", "cold"]:
        part["e_b"] = np.full(len(x["idx"]), 0.01)
        if mode == "random4":
            part["omega_b"] = np.random.default_rng(3158).uniform(-180.0, 180.0, len(x["idx"]))
    initial = take(part, choose)
    if "hpp" in meta:
        assert meta["hpp"] == sha(HERE / "fourth.hpp")
        f, p = integrate4, fourth_parameters(initial)
    else:
        f, p = integrate, parameters(initial, octupole=mode != "quad", gr=mode != "newton")
    replay = f(p, years=meta["years"], qstop=meta["qstop_au"], tol=meta["tol"])
    for field in ("emin", "emax", "duration", "t10", "final"):
        np.testing.assert_allclose(replay[field], x[field][choose], rtol=2.0e-9, atol=2.0e-9)
    return len(x["idx"])


def check_angles():
    import apsides as ap

    recorded = json.loads((OUT / "apsides.json").read_text())
    for case in FITS:
        assert recorded[case] == ap.summarize(case)
        full = draws(case)
        with np.load(OUT / f"{case}_angles.npz") as z:
            pick = np.r_[
                0,
                len(z["idx"]) - 1,
                [int(np.argmax(z["code"] == i)) for i in np.unique(z["code"])],
            ]
            data = take(full, z["idx"][pick])
            states = fourth_parameters(data)
            r = integrate4(
                states, years=-ap.WINDOW, workers=1, samples=1 + round(ap.WINDOW / ap.STEP)
            )
            w, e, u = ap.angle(r["track"])
            labels = ap.labels(w, e, u, r["duration"] > ap.WINDOW - 0.01)
            np.testing.assert_array_equal(labels, z["code"][pick])
            np.testing.assert_allclose(np.rad2deg(w[:, 0]), z["start_deg"][pick])
            np.testing.assert_allclose(r["emax"] - r["emin"], z["range_e"][pick])
    return sum(d["n"] for d in recorded.values())


def check_extra():
    import precession as pr
    from joint_prediction import contrast

    full = draws("global")
    shifts = json.loads((OUT / "precession.json").read_text())
    assert sha(BASE / "global/joint_draws.npz") == shifts["source"]
    for mode in pr.RUNS:
        assert pr.validate(full, mode, replay=True) == shifts["models"][mode]
    terms = json.loads((OUT / "joint_prediction.json").read_text())
    assert terms["source"] == sha(OUT / "anchor2/joint_draws.npz")
    records = terms["checks"]["scan_1.2_orbit_0.0"]
    with np.load(OUT / "prediction_residuals.npz") as z:
        for i, key in enumerate(["2015", "2016"]):
            pair = np.column_stack((z["hip"], z["delta_pa"][:, i]))
            assert len(pair) == terms["n"]
            row = records[key]
            check = contrast(pair, row["hip_sd_mas"], row["angle_sd_deg"])
            assert check == row
    return sum(d["n"] for d in shifts["models"].values())


def main():
    table = json.loads((OUT / "summary.json").read_text())
    nfiles = 0
    total = 0
    for case in FITS:
        full = draws(case)
        for kind, stats in table[case]["models"].items():
            total += check_trajectories(case, kind, full, stats)
            nfiles += 1
        print(case, "verified", len(table[case]["models"]), "experiments", flush=True)
    with (OUT / "experiments.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == nfiles
    for row in rows:
        entry = table[row["fit"]]["models"][row["model"]]
        assert entry["n"] == int(row["n"])
        assert float(row["fraction"]) == entry["events"][row["event"]]["fraction"]
    text = (OUT / "HD4113.html").read_text()
    viewer = json.loads(text.split("const data=", 1)[1].split(";\nconst el=", 1)[0])
    assert viewer == payload()
    assert "<script src" not in text and "/*DATA*/" not in text and "/Users/" not in text
    with (OUT / "ephemeris.csv").open() as f:
        points = list(csv.DictReader(f))
    assert len(points) == len(viewer["dates"]) * 3
    assert len(set((r["fit"], r["date_TDB"]) for r in points)) == len(points)
    for r in points:
        ref = viewer["forecast"][r["fit"]][r["date_TDB"]]
        for level, prob in ref["p_larger_PA"].items():
            assert (
                0.0 <= prob <= 1.0
                and abs(float(r["p_larger_PA_sigma_" + level + "_mas"]) - prob) < 1.0e-9
            )
        for k in ["east_mas", "north_mas", "rho_mas", "pa_deg", "cross_since_2024_mas"]:
            assert np.all(np.diff(ref[k]) >= 0.0)
            for x, v in zip([0.025, 0.16, 0.5, 0.84, 0.975], ref[k]):
                assert abs(float(r[k + "_" + str(x)]) - v) < 5.1e-7
    for code in ("nosp", "sp15", "sp16", "anchor2"):
        data = json.loads((OUT / code / "manifest.json").read_text())
        for k, v in data["hashes"].items():
            assert sha(OUT / code / k) == v
        stats = json.loads((OUT / code / "stats.json").read_text())
        assert max(x["rhat"] for x in stats.values()) < 1.01
        assert min(x["tail"] for x in stats.values()) > 1000
    angle_n = check_angles()
    extra_n = check_extra()
    direct = json.loads((OUT / "direct_check.json").read_text())
    assert direct["ias15"]["n"] == 6 and direct["whfast"]["n"] == 48
    assert (OUT / "HD4113_figures.pdf").read_bytes().startswith(b"%PDF")
    for name in ("dynamics", "astrometry", "resonance", "tension"):
        assert (OUT / (name + ".png")).read_bytes().startswith(b"\x89PNG")
        assert (OUT / (name + ".pdf")).read_bytes().startswith(b"%PDF")
    sources = {p.name: sha(p) for p in sorted(HERE.iterdir()) if p.is_file()}
    data = {
        str(p.relative_to(OUT)): sha(p)
        for p in sorted(OUT.iterdir())
        if p.suffix in (".json", ".md", ".html", ".png", ".pdf", ".csv", ".npz")
        and p.name not in ("verified.json", "run_manifest.json")
    }
    for state in ("nosp", "sp15", "sp16", "anchor", "anchor2"):
        folder = OUT / state
        for v in ("manifest.json", "stats.json"):
            data[f"{state}/{v}"] = sha(folder / v)
    for v in ("secular_original.cpp", "secular_fourth_base.cpp"):
        if (OUT / v).exists():
            data[v] = sha(OUT / v)
    versions = {
        name: mod.__version__
        for name, mod in [
            ("numpy", np),
            ("scipy", scipy),
            ("astropy", astropy),
            ("rebound", rebound),
            ("matplotlib", matplotlib),
            ("scikit-learn", sklearn),
        ]
    }
    versions.update(
        python=platform.python_version(),
        system=platform.platform(),
        compiler=subprocess.check_output(["c++", "--version"], text=True).splitlines()[0],
    )
    summary = dict(
        files=nfiles,
        trajectories_including_repeated_sensitivity_draws=total,
        additional_precession_runs=extra_n,
        apsidal_classifications=angle_n,
        input_sha256={case: sha(BASE / case / "joint_draws.npz") for case in ("global", "nohip")},
        versions=versions,
        source_sha256=sources,
        products_sha256=data,
    )
    (OUT / "verified.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(
        "Checked",
        total + extra_n,
        "trajectory summaries including sensitivity runs,",
        angle_n,
        "angle classifications and",
        len(points),
        "forecast rows.",
    )


if __name__ == "__main__":
    main()
