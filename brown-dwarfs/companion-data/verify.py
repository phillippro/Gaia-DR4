"""Fast offline integrity, orbital consistency and scientific regression checks.

Use --hash to verify the original release bytes before replay. Test numerical
outputs with the default options after replay on another platform.
"""
import argparse
import hashlib
import json
import os
import re
from collections import Counter
from pathlib import Path
from urllib.parse import unquote, urlsplit

from inventory import FOCUS, read

ROOT = Path(__file__).resolve().parent


def results(stem, **match):
    return [
        row
        for row in read("results/" + stem + ".csv")
        if all(row[k] == str(v) for k, v in match.items())
    ]


def one(stem, **match):
    rows = results(stem, **match)
    assert len(rows) == 1, (stem, match, len(rows))
    return rows[0]


def near(actual, value, tol=1.0e-5):
    assert abs(float(actual) - float(value)) < tol, (actual, value, tol)


def check_survey():
    stars = results("components")
    ids = {r["source_id"] for r in stars}
    assert len(stars) == len(ids) == 234 and all(re.fullmatch("[1-9][0-9]{14,18}", s) for s in ids)
    core, more = results("targets"), results("targets_plus")
    assert len(core) == 132 and len(more) == len({r["source_id"] for r in more}) == 140
    assert core == [r for r in more if r["role"] == "search"]
    assert {r["source_id"] for r in more if r["focus"]} == set(FOCUS)
    assert {r["source_id"] for r in more} <= ids
    for r in more:
        assert set(filter(None, r["reference_id"].split("|"))) <= ids
        assert (Path("results") / r["details"]).is_file(), r["details"]

    def pairs(rows):
        return {tuple(sorted([r["source_id"], r["reference_id"]])): r for r in rows}

    joint = [r for r in core if r["joint_status"] == "test"]
    diff = pairs(r for r in joint if r["matched_status"] == "test")
    assert len(pairs(core)) == 113 and len(joint) == 124 and len(pairs(joint)) == 108
    assert len(diff) == 102 and sum(int(r["matched"]) for r in diff.values()) == 5638
    assert len(results("pointings")) == 5623
    spectra = {r["source_id"] for r in core if int(r["rv_records"])}
    images = {r["source_id"] for r in core if int(r["position_records"])}
    assert (len(spectra), len(images), len(spectra & images)) == (6, 9, 3)
    assert len([r for r in more if int(r["rv_records"]) or int(r["position_records"])]) == 17
    assert [sum(int(r[k + "_5d"]) > 0 for r in core) for k in ("spec", "img", "cube")] == [
        63,
        59,
        11,
    ]
    rv = results("gaia_rv")
    assert {r["source_id"] for r in rv} == ids
    assert [sum(int(r[k]) for r in rv) for k in ("epochs", "valid")] == [4197, 2457]
    assert sum(bool(r["radial_velocity"]) for r in rv) == 69
    assert sorted(int(r["gaia_valid"]) for r in core if int(r["gaia_valid"])) == [20, 25]
    assert len(results("sdss")) == 68
    print(
        "Sample, distinct binary pairs, matched scans, archive coverage and Gaia RV counts passed."
    )


def check_orbits():
    import numpy as np

    from orbits import KM, alpha, calc_mass, projected, skyz, xy

    rng = np.random.default_rng(4321)
    t = np.linspace(-22.3, 44.9, 79)
    p, phase, plx = 37.113, 0.18, 44.1
    for e in (0.0, 0.3, 0.6):
        front = rng.normal(size=(3, 2))
        rot = np.linalg.qr(front)[0] * 1.7
        c = rot[:2].ravel()
        z = skyz(c)
        np.testing.assert_allclose(np.outer(z, z), np.outer(rot[2], rot[2]), atol=1.0e-12)
        v, k = projected(c, t, p, e, phase, plx)
        h = 1.0e-4

        def dist(T):
            return rot[2] @ np.stack(xy(T, p, e, phase)) * KM / plx

        diff = (dist(t + h) - dist(t - h)) / (2 * h)
        sign = 1 if diff @ v > 0 else -1
        np.testing.assert_allclose(v, sign * diff, atol=2.0e-6, rtol=4.0e-8)
        near(k, 2 * np.pi * KM * np.linalg.norm(rot[2]) / p / plx / np.sqrt(1.0 - e ** 2), 1.0e-10)
        mirrored = rot[:2].copy()
        mirrored[0] *= -1.0
        np.testing.assert_allclose(projected(mirrored, t, p, e, phase, plx)[0], v, atol=1.0e-10)
    assert projected(np.eye(2), t, p, 0.6, phase, plx)[1] == 0.0
    near(calc_mass(p, alpha(p, 3.0, 54.0, plx), 54.0, plx), 3.0, 1.0e-10)
    print("Line-of-sight projection, both node signs, velocity derivatives and mass units passed.")


def check_direct():
    twins = results(
        "rv1510_fixed", template="B circular", clock="archive", uv_offset_sd=1.0, jitter_kms=0
    )
    assert len(twins) == 2
    r = min(twins, key=lambda x: float(x["period_d"]))
    near(r["period_d"], 82.267, 0.01)
    near(r["delta_chi_best"], 12.4119, 0.003)
    q = results("projected_checks", dataset="Blake only")[0]
    near(q["period_d"], 40.31815, 0.0001)
    near(q["fixed_cost"], 14.47313, 0.001)
    assert all(
        0.0 < float(z["GR"]) < 1.0
        for z in results("wide_models", window="1-300") + results("gj_models")
    )
    s = results("sips_test", noise_floor=1.0)
    assert len(s) == 2 and all(float(r["best_cost"]) > 11.0 for r in s)
    assert len(results("koe_fixed", model="offset")) == 3
    near(one("koe_fixed", model="offset", window="short")["K"], 0.0)
    assert (
        min(
            float(r["cost"]) for r in results("koe_fixed", model="offset") if r["window"] != "short"
        )
        > 30.0
    )
    assert max(float(x["span_ms"]) for x in results("j0219_test")) < 2.0
    r = one("cd_additional", usable=True)
    assert r["date"] == "2025-12-19"
    near(r["derived_relative_ms"], 373.72, 0.1)
    near(r["working_error"], 120.0)
    g = results("g196_fixed")[0]
    near(g["east_upper95"], 1.57233, 0.0001)
    assert len(results("gh_validation", host="B")) == 3
    assert all(not r["rv_kms"] for r in results("gh_validation", host="B"))
    assert len([r for r in results("gh_validation", host="A") if r["rv_kms"]]) == 3
    near(one("gh_pointing", key="gh_51338_21137")["relative_offset_error"], 0.57164, 0.001)
    print("Direct RV challenges, control spectra, G 196−3, and CD−35 2722 checks passed.")


def check_binary():
    assert Counter(r["host"] for r in read("input/indi_gaia.csv")) == {"Ba": 57, "Bb": 45}
    h = results("indi_holdout")
    assert len(h) == 6 and sum(int(q["files"]) for q in h) == 77
    assert max(float(q["norm_2d"]) for q in h) < 1.23
    q = one("indi_binary", reduction="combined")
    near(q["mass_Ba"], 67.163, 0.005)
    near(q["period"], 11.02076, 0.0001)
    assert {r["host"] for r in results("indi_peaks")} == {"Ba", "Bb"}
    assert len(results("india_transits")) == 83 and one("india_rv")["n"] == "27"
    m = results("india_matches")
    assert len(m) == len(set(r["transit"] for r in m)) == 82 and len(set(r["A"] for r in m)) == 45
    trio = one("india_binary", model="depth")
    near(trio["mass_Ba"], 67.1906, 0.002)
    near(trio["mass_Bb"], 53.1389, 0.002)
    near(one("india_binary", model="free")["parallax"], float(q["parallax"]), 0.0001)
    assert len(results("india_scan")) == 8
    for host, fap, peak in [("Ba", 0.097168, 20.0015), ("Bb", 0.839844, 12.8904)]:
        x = one("india_scan", host=host, noise="wild", lo=10, hi=180)
        near(x["period_d"], peak, 0.001)
        near(x["fap"], fap, 0.002)
    assert min(float(r["fap"]) for r in results("india_scan")) > 0.05
    a = one("al_posterior", model="Kepler", parameter="mass")
    for k, v in [("q05", 34.15), ("q50", 47.07), ("q95", 65.96)]:
        near(a[k], v, 2.0)
    x = one("al_cap", model="joint", low=1, high=300.0, score="fraction")
    near(x["period"], 215.0614, 0.003)
    near(x["wild_p"], 0.705078, 0.003)
    assert all(int(z["unconverged"]) == 0 for z in results("al_cap"))
    print(
        "Imaging predictions, three-source ε Indi fit, AL 189 mass scale and short-period search passed."
    )


def check_luhman():
    assert Counter(r["status"] for r in read("input/lcr_files.csv")) == {
        "paired": 352,
        "unpaired": 1,
    }
    nights = results("lcr_nights")
    assert len(nights) == 11 and sum(int(q["exposures"]) for q in nights) == 351
    assert len(results("lcr_nights", control=True)) == 3 and len(results("lcr_pairs")) == 175
    for host, cost, ratio in [("A", 13.1544, 0.33746), ("B", 7.1901, 0.30892)]:
        z = one(
            "lcr_tests", host=host, metric="joint", kind="per_host", series="direct", jitter=0.0
        )
        near(z["cost"], cost, 0.005)
        near(
            one("lcr_evidence", host=host, prior="log", series="primary")["orbit_over_null"],
            ratio,
            0.002,
        )
    z = one("lcr_fast", mode="night")
    assert int(z["trial_signs"]) == 1024 and int(z["n_pairs"]) == 175
    near(z["global_sign_p"], 0.82129, 0.002)
    for mode, mass in [("night", 0.365), ("trend", 1.227), ("cluster5", 5.517)]:
        near(
            one("lcr_limits", host="B", mode=mode, period_d=0.5)["mass95_orientation_mj"],
            mass,
            0.004,
        )
    print(
        "Luhman 16 de-duplication, orbital odds, within-night scan and conditional limits passed."
    )


def check_stars():
    from collections import defaultdict

    rows = results("stellar_exposures")
    assert len(rows) == 9904 and len(results("stellar_exposures", valid=True)) == 9733
    assert (
        len({r["source_id"] for r in rows}) == 13
        and len({(r["source_id"], r["catalogue"]) for r in rows}) == 23
    )
    assert len({(r["catalogue"], r["record"]) for r in rows}) == len(rows)
    assert {r["source_id"] for r in rows if r["identifier"].lower() == "hip71898"} == {
        "1669449084967071872"
    }
    assert len(results("stellar_screen", ready=True)) == 9
    assert (
        len([r for r in results("stellar_screen", ready=True) if float(r["min_tested"]) > 25]) == 7
    )
    assert len(results("stellar_nights", suspect=True)) == 3
    q = one("stellar_summary", name="GJ 1048 B", window="short", catalogue="har2")
    near(q["K_ms"], 2777.68, 0.05)
    near(q["large_noise"], 152.63, 0.05)
    assert (
        len(results("j0844_second")) == 60 and len(results("j0844_gaia_rv", component="A2")) == 12
    )
    assert {r["use"] for r in results("stellar_tests", source_id="602033399901490560")} == {"False"}
    visits = defaultdict(set)
    for r in results("j0844_pairs"):
        assert r["transit_id"] not in visits[r["pair"]]
        visits[r["pair"]].add(r["transit_id"])
    assert len(visits["B-A1"] & visits["B-A2"]) == 48
    for a, x in [("B-A1 common", 7.73), ("B-A2 common", 7.56)]:
        y = one("j0844_astro", series=a, source="relative", window="short", alt_A1=False)
        near(y["gain_fixed"], x, 0.015)
    print("Stellar velocity attribution, alternate reductions, and dual-reference checks passed.")


def check_gaia_transits():
    from decimal import Decimal
    from math import isfinite

    rows = results("gaia_transits")
    assert len(rows) == len({(r["source_id"], r["transit_id"]) for r in rows}) == 2469
    assert Counter(r["role"] for r in rows) == {
        "reference": 2308,
        "primary": 104,
        "search": 45,
        "alternate reference": 12,
    }
    assert Counter(r["source_id"] for r in rows if r["role"] == "search") == {
        "5809399363316632064": 25,
        "5809399363316630912": 20,
    }
    assert all(r["single_method"] == "2" for r in rows if r["role"] == "search")
    assert Counter(r["role"] for r in rows if r["rv_outlier"] == "yes") == {
        "reference": 19,
        "search": 31,
    }
    all_ids = Counter(r["source_id"] for r in rows)
    assert len(all_ids) == 68 and all_ids["602033301117138432"] == 12
    assert all(r["single_method"] == "1" for r in rows if r["role"] == "alternate reference")
    for s in results("gaia_rv"):
        assert all_ids[s["source_id"]] == int(s["valid"])
    cat = {}
    for r in rows:
        path = r["origin"]
        if path not in cat:
            cat[path] = {(v["source_id"], v["transit_id"]): v for v in read(path)}
        orig = cat[path][r["source_id"], r["transit_id"]]
        assert (
            orig["rv_validity_flag"].lower() == "true" and orig["solution_id"] == r["solution_id"]
        )
        assert Decimal(r["bjd_tcb"]) - Decimal(orig["obs_time_rv"]) == Decimal("2455197.5")
        assert orig["radial_velocity"] == r["rv_kms"] and isfinite(float(r["rv_kms"]))
        assert orig["radial_velocity_error"] == r["sigma_kms"] and 0 < float(
            r["sigma_kms"]
        ) < float("inf")
        assert orig["outlier_status"] == r["outlier_status"]
        assert (int(r["outlier_status"]) in (1, 4, 5, 6, 9, 11, 13, 15)) == (
            r["rv_outlier"] == "yes"
        )
    print(
        "Verified 2,469 Gaia transit velocities, identities, barycentric dates and outlier flags."
    )


def check_measurements():
    import numpy as np
    from astropy.time import Time

    rv = results("companion_rvs")
    im = results("imaging_positions")
    stars = results("primary_rvs")
    added = results("indi_extra", adopt=True)
    projected = results("fors_epochs", accepted=True)
    assert (
        projected
        and added
        and len(rv) == 56
        and len(im) == 322 + len(added) + len(projected)
        and len(stars) == 924
    )
    assert len(results("imaging_positions", origin="results/indi_extra.csv")) == len(added)
    assert Counter(r["observable"] for r in rv) == {
        "RV": 18,
        "relative RV": 24,
        "difference between components": 11,
        "difference between dates": 3,
    }
    assert Counter(r["observable"] for r in im) == {
        "relative position": 98 + len(added),
        "projected position": len(projected),
        "single residual": 162,
        "relative residual": 62,
    }
    ids = {a["source_id"] for a in results("components")}
    bjd = Time([float(r["bjd"]) for r in stars], format="jd", scale="tdb")
    # Barycentric input epochs are TDB. The orbit clock is in TCB.
    np.testing.assert_allclose(
        [float(r["day"]) for r in stars], bjd.tcb.jd - 2457936.875, rtol=0.0, atol=3.0e-9
    )
    for r in stars:
        assert (
            r["source_id"] in ids and float(r["work_ms"]) > 0.0 and np.isfinite(float(r["rv_ms"]))
        )
        assert Path(r["origin"]).is_file()
    for q in rv + im:
        assert q["source_id"] in ids
        assert not q["minus_id"] or (q["minus_id"] in ids and q["source_id"] != q["minus_id"])
        assert Path(q["origin"]).is_file() and q["origin_key"]
    for r in results("targets_plus"):
        for key, data in [("rv_records", rv), ("position_records", im)]:
            assert int(r[key]) == sum(
                r["source_id"] in (x["source_id"], x["minus_id"]) for x in data
            )
    for r in rv:
        assert float(r["sigma_kms"]) > 0 and np.isfinite(float(r["rv_kms"]))
        if r["earlier_epoch"]:
            assert float(r["earlier_epoch"]) < float(r["epoch"])
    assert sum(r["usage"] == "overlap with published data" for r in rv) == 3
    assert (
        sum(len(r["products"].split("|")) for r in rv if r["origin"] == "results/lcr_nights.csv")
        == 351
    )
    a = one("companion_rvs", usage="calibration check")
    near(a["rv_kms"], 0.37372128, 1.0e-7)
    near(a["sigma_kms"], 0.12)
    for r in im:
        if r["observable"] == "projected position":
            assert r["origin"] == "results/fors_epochs.csv" and r["instrument"] == "VLT/FORS2"
            day = one("fors_epochs", date=r["origin_key"], accepted=True)
            t = np.deg2rad(float(r["axis_pa_deg"]))
            near(
                r["projected_mas"], np.sin(t) * float(day["east"]) + np.cos(t) * float(day["north"])
            )
            near(r["sigma_projected_mas"], day["uncertainty"])
            assert not any(
                r[k] for k in ("east_mas", "north_mas", "sigma_e_mas", "sigma_n_mas", "cov_en_mas2")
            )
            continue
        e, n, se, sn, cov = map(
            float,
            [r[k] for k in ("east_mas", "north_mas", "sigma_e_mas", "sigma_n_mas", "cov_en_mas2")],
        )
        assert se > 0 and sn > 0 and se * sn > abs(cov)
        if r["sep_mas"]:
            angle = np.deg2rad(float(r["pa_deg"]))
            near(e, float(r["sep_mas"]) * np.sin(angle), 1.0e-6)
            near(n, float(r["sep_mas"]) * np.cos(angle), 1.0e-6)
    for r in read("input/indi_relative.csv"):
        a = one("imaging_positions", origin="input/indi_relative.csv", origin_key=r["year"])
        w = one("indi_naco_log", date=a["visit"])
        near(a["epoch"], float(w["mjd_mid"]))
        assert a["inputs"] == w["n_reported"]
        near(a["sep_mas"], float(r["sep_mas"]))
        near(a["pa_deg"], float(r["pa_deg"]))
        # Rotate the covariance back into the reported separation and angle.
        t = np.deg2rad(float(a["pa_deg"]))
        R = np.array([[np.sin(t), np.cos(t)], [np.cos(t), -np.sin(t)]])
        C = np.array(
            [
                [float(a["sigma_e_mas"]) ** 2, float(a["cov_en_mas2"])],
                [float(a["cov_en_mas2"]), float(a["sigma_n_mas"]) ** 2],
            ]
        )
        assert np.allclose(
            R @ C @ R.T,
            np.diag(
                [
                    float(r["err_sep_mas"]) ** 2,
                    (float(r["sep_mas"]) * np.deg2rad(float(r["err_pa_deg"]))) ** 2,
                ]
            ),
        )
    print(
        "Velocity signs, observation types, units, overlaps, image axes and propagated covariance passed."
    )


def check_infrared():
    import numpy as np

    quality = results("wise_quality", era="neo", which="B")
    assert len(quality) == 5
    pairs = results("wise_pairs", era="neo", good=True)
    assert Counter(r["field"] for r in pairs) == {"al": 554, "koe": 276, "j1316": 416}
    assert all(
        q["source_id_A"] != q["source_id_B"] and abs(float(q["mjd_A"]) - float(q["mjd_B"])) < 1.0e-6
        for q in pairs
    )
    assert len(set((q["scan_id"], q["frame_num"], q["field"]) for q in pairs)) == len(pairs)
    data = results("wise_epochs", era="neo", cut="good", centroid="robust")
    assert Counter(q["field"] for q in data) == {"al": 20, "koe": 21, "j1316": 21}
    assert sum(int(r["n"]) for r in data) == len(pairs)
    for row in data:
        assert int(row["n"]) >= 3
        for x in ("ee", "nn"):
            assert abs(float(row["pm_" + x]) * 365.25 - float(row["day"])) < 1.5
    for row in results("wise_orbits"):
        influence = float(row["expected_snr"])
        near(row["gain"], influence ** 2 * (2 * float(row["scale"]) - 1))
        assert (
            float(row["scale_se"]) * influence >= 1.0 - 1.0e-9
            and 0.0 < float(row["local_sign_p"]) <= 1.0
        )
    a = one(
        "wise_orbits",
        template="Gaia and VISTA",
        selection="good",
        centroid="robust",
        variant="nominal",
    )
    near(a["scale"], 0.432, 0.002)
    near(a["scale_se"], 1.671, 0.002)
    assert np.isclose(float(a["gain"]), -0.049, atol=0.001)
    print("Same-frame pairing, scan-pass averaging and independent infrared signal tests passed.")


def check_rv_limits():
    import numpy as np

    from orbits import TAU, ecc_anomaly
    from rv_bounds import THRESHOLD, amplitudes, confidence, design
    from rv_eccentric import response, sides

    rng = np.random.default_rng(59902)
    X = rng.normal(size=(24, 6, 2))
    X[:4] *= np.array([0.01, 2.0])
    z = rng.normal(size=6)
    Q = X.transpose(0, 2, 1) @ X
    h = np.einsum("kji,j->ki", X, z)
    out = confidence(Q, h)
    circle = np.linspace(0, TAU, 32768, endpoint=False)
    dirs = np.stack([np.cos(circle), np.sin(circle)])
    for q, b, k in zip(Q, h, out["K_max"]):
        center = np.linalg.solve(q, b)
        shift = np.linalg.cholesky(THRESHOLD * np.linalg.inv(q)) @ dirs
        brute = np.linalg.norm(center[:, None] + shift, axis=0).max()
        assert abs(k - brute) < 1.0e-7 * k
    # Perturb each projected design with a matrix of small known norm.
    _, upper = sides(X, z, 0.001)
    A = rng.normal(size=X.shape)
    changed = X + 0.001 * A / np.linalg.norm(A, axis=(1, 2))[:, None, None]
    lower, _ = sides(changed, z, 0.0)
    assert np.all(lower <= upper)
    G = [
        dict(epoch=34.5, exposures=np.array([[34.5, 0.12 * 86400]])),
        dict(epoch=40.0, exposures=np.array([[40.0, 0.15 * 86400], [40.25, 0.21 * 86400]])),
    ]
    p = 3.456
    t = np.array([0.0, 0.2, 0.8])
    zero = response(G, p, 0.0, t, False)
    assert np.allclose(zero[0], design(np.array([p]), G, False)[0], atol=1.0e-11)
    # Independently integrate the eccentric velocity by Gauss-Legendre quadrature.
    nodes, wt = np.polynomial.legendre.leggauss(32)
    for e in (0.3, 0.6):
        actual = response(G, p, e, t, False)
        for j, g in enumerate(G):
            vals = []
            for mid, dur in g["exposures"]:
                E = ecc_anomaly(t[:, None] + (mid - G[0]["epoch"] + nodes * dur / 172800.0) / p, e)
                f = np.arctan2(np.sqrt(1.0 - e ** 2) * np.sin(E), np.cos(E) - e)
                vals.append(np.stack([(np.cos(f) + e) @ wt, np.sin(f) @ wt], axis=1) / 2.0)
            assert np.allclose(actual[:, j], np.mean(vals, axis=0), rtol=1.0e-10, atol=1.0e-10)
    assert len(results("rv_windows")) == 379
    r = results("rv_phase_limits")
    assert len(r) == 377
    for a in r:
        assert float(a["K_max"]) > float(a["K_best"])
        if a["edge_mj"]:
            near(
                a["K_max"],
                amplitudes(a["source_id"], float(a["period_d"]), float(a["edge_mj"])),
                1.0e-8,
            )
    for tag, val in [
        ("2M1510 B", 11.642319),
        ("GJ 1048 B", 1.026218),
        ("Königstuhl 1 B", 1.448225),
        ("Luhman 16 A", 0.476216),
    ]:
        a = one("rv_phase_limits", target=tag, period_d=30.0, variant="nominal")
        near(a["K_max"], val)
    e = results("rv_ecc_limits")
    assert len(e) == 60
    for v, expected in [
        ("nominal", 2.4919),
        ("candidate archive times", 2.4914),
        ("extra noise", 3.1187),
    ]:
        g = one("rv_ecc_limits", target="GJ 1048 B", variant=v, period_d=40.31815197, ecc=0.6)
        near(g["K_upper_kms"], expected, 0.0002)
    for a in e:
        assert 0 <= float(a["rel_width"]) <= 0.002001
        if a["edge_mj"]:
            k = amplitudes(a["source_id"], float(a["period_d"]), float(a["edge_mj"]))
            near(a["K_upper_kms"], k / np.sqrt(1.0 - float(a["ecc"]) ** 2), 1.0e-8)
    print(
        "Radial-velocity confidence ellipses, eccentric integration, exposure averaging and edge-on bounds passed."
    )


def check_scr():
    import numpy as np

    from orbits import alpha
    from scr_audit import ccd, pairs
    from scr_orbit import A, B, Pair, records

    def inputs(stem):
        return read("input/scr_" + stem + ".csv")

    images = inputs("products")
    assert len(images) == len(set(r["product"] for r in images)) == 161
    assert Counter(r["instrument"] for r in images) == {"NAOS+CONICA": 159, "ERIS": 2}
    assert all(int(r["used"]) == 50 for r in images if r["instrument"] == "ERIS")
    history = inputs("check_products") + inputs("sdi_sky")
    assert len({r["product"] for r in history}) == 51
    assert not set(r["product"] for r in history) & set(r["product"] for r in images)
    for r in images + history:
        assert re.fullmatch("[0-9a-f]{64}", r["sha256"])
    assert (
        len(inputs("spectra")) == 24 and len(inputs("stripes")) == len(results("scr_chips")) == 72
    )
    assert len(results("scr_traces")) == 24
    adopted = results("scr_epochs", adopt=True)
    assert len(adopted) == len({r["date"] for r in adopted}) == 11
    assert all(r["passed"] == "True" and r["control"] == "False" for r in adopted)
    assert not set(r["date"] for r in adopted) & set(r["date"] for r in inputs("relative"))
    assert len(results("scr_epochs")) == 16 and len(results("scr_positions")) == 15
    near(one("scr_epochs", control=True, band="J")["sep"], 1064.8, 0.04)
    near(one("scr_checks", date="2005-05-01", band="H")["sep"], 1173.18, 0.05)
    sdi = results("scr_sdi", estimator="direct")
    assert len(sdi) == 8 and all(1167.0 < float(r["sep"]) < 1179.0 for r in sdi)
    near(adopted[-1]["sep"], 2183.206, 0.015)
    near(adopted[-1]["pa"], 299.669, 0.005)
    assert len(results("imaging_positions", source_id=B)) == 15
    assert not results("companion_rvs", source_id=B)
    assert len(results("primary_rvs", source_id=A)) == 4
    a, b, pa, pb = pairs()
    assert (len(a), len(b), len(pa), len(pb)) == (102, 25, 22, 22)
    info, per = ccd()
    assert len(info) == 25 and len(per) == len(results("scr_ccd")) == 225
    t = min(results("scr_influence"), key=lambda r: float(r["leave_gain"]))
    assert t["transit_id"] == "60760371612357243" and t["matched"] == "False"
    assert t["raw_A_blended"] == "true" and int(t["raw_A_n"]) == 0 and int(t["n"]) == 8
    near(t["red_chi"], 5.113, 0.002)
    near(t["standardized"], -4.918, 0.002)
    near(t["leave_gain"], 9.2416, 0.003)
    pair = Pair(records())
    assert pair.ng == 127 and pair.n == 15
    np.testing.assert_allclose(pair.W @ pair.cov @ pair.W.T, np.eye(30), atol=1.0e-9)
    for i, r in enumerate(pair.im):
        np.testing.assert_allclose(
            [pair.cov[i, i], pair.cov[15 + i, 15 + i]],
            [r["sr"] ** 2 + r["rs"] ** 2, r["st"] ** 2 + r["rt"] ** 2],
        )
    assert pair.cov[4, 5] > 0 and pair.cov[4, 14] == 0
    q = one("scr_templates", variant="joint", window="short")
    near(q["delta_fixed"], 42.583, 0.02)
    near(q["scale"], 0.13889, 0.002)
    near(float(q["delta_images"]) + float(q["delta_gaia"]), float(q["delta_fixed"]))
    near(one("scr_templates", variant="no Gaia B", window="short")["delta_fixed"], 34.9844, 0.02)
    for sample, loss in [("all images", 35.1435), ("2011 and later", 22.0846)]:
        near(one("scr_visual", sample=sample, model="Gaia short")["delta_fixed"], loss, 0.02)
    near(
        min(float(x["delta_fixed"]) for x in results("scr_visual_drop", model="Gaia short")),
        24.625,
        0.02,
    )
    half = one("scr_timing", data="joint", window="half cell")
    near(half["best_p"], float(half["hi"]), 0.001)
    near(half["delta_near"], -4.53744, 0.02)
    near(one("scr_timing_tests", variant="remove transit")["near_delta"], 20.855, 0.03)
    near(one("scr_mass", variant="joint", ma=80.0, mb=45.0)["chi_cost"], 54.852, 0.05)
    for stem, drawstem, rate in [
        ("scr_peaks", "scr_null", 0.5255),
        ("scr_eccentric", "scr_ecc_null", 0.0395),
    ]:
        draws = results(drawstem)
        assert len(draws) == 1999
        for r in results(stem):
            key = ("normal_" if r["noise"] == "Gaussian" else "grouped_") + r["statistic"]
            high = sum(float(d[key]) >= float(r["gain"]) for d in draws)
            assert high == int(r["above"]) and int(r["nfreq"]) == 5115
            near(r["p"], (1 + high) / 2000.0)
        top = one(stem, statistic="score", noise="group signs")
        near(top["p"], rate, 0.0011)
        near(top["day"], 72.13994, 0.0001)
        assert top["at_cap"] == str(stem == "scr_eccentric")
        near(
            top["axis_mas"], alpha(float(top["day"]), float(top["mass_if_dark"]), 45.0, 249.6548904)
        )
        assert float(top["mass_if_dark"]) <= 13.00001
    assert int(top["cells"]) == 66495
    near(top["refit_fixed_gain"], 31.7187, 0.02)
    near(one("scr_eccentric", statistic="score", noise="Gaussian")["p"], 0.0015, 0.00055)
    near(one("scr_image_test")["gain_fixed"], 3.225, 0.005)
    near(one("scr_validation", label="matched")["gain_full"], 8.0798, 0.02)
    repeat = results("scr_repeat")
    nulls = results("scr_repeat_null")
    assert len(repeat) == 18 and len(nulls) == 5994
    for r in repeat:
        k = {"Gaussian": "Gaussian", "7 d gaps": "gaps", "7 d bins": "bins"}[r["noise"]]
        trials = [float(a[k]) for a in nulls if a["data"] == r["data"]]
        assert len(trials) == 999 and int(r["n"]) == 999
        high = sum(t >= float(r["gain"]) for t in trials)
        assert high == int(r["above"])
        near(r["global_p"], (high + 1) / 1000.0)
        near(r["threshold_95"], np.quantile(trials, 0.95), 0.001)
        near(r["gain_fixed"], float(one("scr_validation", label=r["data"])["gain_full"]), 0.002)
    near(one("scr_repeat", data="matched", noise="7 d bins")["global_p"], 0.217, 0.002)
    near(one("scr_repeat", data="scatter", noise="7 d gaps")["global_p"], 0.079, 0.002)
    near(one("scr_repeat", data="without extreme", noise="7 d bins")["period"], 58.370, 0.005)
    near(one("scr_bounds", variant="joint", day=100.0)["mass_99_45"], 11.017, 0.003)
    near(one("scr_power", day=100.0, mj=1.0)["axis_mas"], 0.80738, 0.0001)
    for r in results("scr_bounds"):
        near(
            r["axis_99"], alpha(float(r["day"]), float(r["mass_99_45"]), 45.0, 249.6548904), 0.0001
        )
    primary = results("scr_primary")
    assert len(primary) == 4 and sum(int(r["n"]) for r in primary) == 10
    near(np.ptp([float(r["relative_kms"]) for r in primary]), 0.293, 0.003)
    bets = results("scr_primary_tests", prediction="Gaia short", floor=1.0)
    near(min(float(r["best_delta"]) for r in bets), 26.75, 0.01)
    print(
        "SCR J1845 imaging, Gaia pairing, plate covariance, orbit tests, repeated null counts and stellar spectra passed."
    )


def check_indi_timing():
    import numpy as np
    from scipy.stats import chi2

    from orbit_bounds import orientations, support
    from satellite import reflex

    # Unit covariance and a diagonal fit have a known maximum singular value.
    v = orientations(96)
    b, c, lo, hi = support(
        np.eye(4), np.array([3.0, 0.0, 0.0, 2.0]), v, 1.0 / np.cos(np.pi / 192.0) ** 2
    )
    near(lo, 3.0 + np.sqrt(chi2.ppf(0.99, 4)))
    near(np.linalg.norm(c.reshape(2, 2), 2), lo)
    assert hi >= lo and hi / lo < 1.00027
    dates = results("indi_naco_log")
    assert len(dates) == 32 and sum(int(r["n_archive"]) for r in dates) == 392
    log = read("input/indi_log.csv")
    eso = {r["dp_id"]: r for r in read("raw/es_009_science.csv")}
    for r, d in zip(dates, log):
        assert r["date"] == d["date"]
        products = r["products"].split("|")
        assert int(r["n_archive"]) == len(products) == len(set(products))
        assert all(
            p[5:15] == d["date"] and eso[p]["filter_path"] in d["bands"].split("|")
            for p in products
        )
        near(float(r["mjd_last"]) - float(r["mjd_first"]), float(r["width_d"]))
        assert abs(float(r["offset_cal_d"])) < 0.183
    assert sum(r["n_short"] == "True" for r in dates) == 3
    assert sum(abs(float(r["offset_d"])) > 0.182625 for r in dates) == 14
    null = results("indi_timing_null")
    assert len(null) == 4 * 4095
    for row in results("indi_timing_scan"):
        draws = [r for r in null if r["noise"] == row["noise"] and r["lo"] == row["lo"]]
        assert len(draws) == 4095
        high = sum(max(float(a["Ba"]), float(a["Bb"])) >= float(row["gain"]) for a in draws)
        assert high == int(row["above"])
        near(row["p"], (high + 1) / 4096.0, 0.0001)
        for clock, field in [("printed", "previous_gain"), ("mid", "at_previous")]:
            other = one(
                "indi_timing_checks",
                clock=clock,
                lo=row["lo"],
                host=row["host"],
                period_from="printed",
            )
            near(other["gain"], float(row[field]), 0.0001)
    for i, host, p in [
        (1, "Ba", 0.38989),
        (1, "Bb", 0.99097),
        (10, "Ba", 0.24146),
        (10, "Bb", 0.86011),
    ]:
        near(one("indi_timing_scan", lo=i, noise="wild", host=host)["p"], p, 0.001)
    bounds = results("indi_bounds")
    assert len(bounds) == 320
    for r in bounds:
        assert int(r["rank"]) == 4 and float(r["rcond"]) > 0.0
        near(
            r["axis_99"],
            reflex(
                float(r["day"]),
                float(r["mass_99_mj"]),
                float(r["mass_basis_mj"]),
                float(r["parallax_basis_mas"]),
            ),
        )
        assert 0.0 < float(r["grid_error"]) < 0.00027 * float(r["axis_99"])
        near(r["edge_delta"], chi2.ppf(0.99, 4), 0.23 if r["model"] == "Gaia only" else 0.015)
    for host, full, noimg in [("Ba", 1.472, 3.466), ("Bb", 1.660, 6.820)]:
        near(
            one("indi_bounds", host=host, model="ESO timing", day=100.0)["mass_99_mj"], full, 0.002
        )
        near(
            one("indi_bounds", host=host, model="Gaia only", day=100.0)["mass_99_mj"], noimg, 0.002
        )
    print("NACO log, timing shifts, two-host trial counts and confidence ellipsoids passed.")


def check_trial_bank(stem):
    import numpy as np

    null = results(stem + "_null")
    measured = results(stem + "_search")
    assert len(null) == 4 * 4095 and len(measured) == 8
    assert {(r["noise"], r["host"], r["lo"]) for r in measured} == {
        (n, h, w) for n in ("wild", "gaussian") for h in ("Ba", "Bb") for w in ("1", "10")
    }
    for a in measured:
        trial = [r for r in null if r["noise"] == a["noise"] and r["lo"] == a["lo"]]
        assert len(trial) == int(a["n"]) == 4095
        gain = np.array([max(float(u["Ba"]), float(u["Bb"])) for u in trial])
        np.testing.assert_allclose(gain, [float(u["gain"]) for u in trial], atol=1.0e-6)
        above = int(np.sum(gain >= float(a["gain"])))
        assert int(a["above"]) == above
        near(a["p"], (above + 1) / 4096.0)
        near(a["threshold"], np.quantile(gain, 0.99, method="higher"))
        assert float(a["lo"]) <= float(a["period"]) <= float(a["hi"])


def check_bounds(rows):
    import numpy as np
    from scipy.stats import chi2

    for r in rows:
        near(float(r["mass_99"]) * float(r["mas_per_mj"]), r["axis_99"])
        assert 1.0 <= float(r["axis_99"]) / float(r["axis_lo"]) < 1.00028
        assert 0 <= float(r["mass_best"]) <= float(r["mass_99"])
        near(r["linear_delta"], chi2.ppf(0.99, 4))
        assert np.isfinite(float(r["edge_delta"]))
        assert abs(float(r["edge_delta"]) - float(r["linear_delta"])) < 0.35


def check_naco():
    import numpy as np

    archive = {r["key"]: r for r in read("archive.csv")}
    cohort = set()
    for label, count in [("detector", 375), ("calibrator", 299)]:
        table = read("input/indi_" + label + ".csv")
        assert len(table) == len({r["key"] for r in table}) == count
        assert not cohort.intersection(r["key"] for r in table)
        with np.load("input/indi_" + label + ".npz") as f:
            assert f["windows"].shape == (len(table), 2, 37, 37)
            assert np.isfinite(f["windows"]).all()
        for row in table:
            m = archive[row["key"]]
            assert m["sha256"] == row["sha256"] and m["url"].endswith(row["product"])
            assert row["standard"] == str(label == "calibrator")
            cohort.add(row["key"])
    assert {r["key"] for r in results("indi_psf")} == cohort
    assert len(results("indi_exposures")) == len(results("indi_registration")) == 375
    assert len(results("indi_plate_frames")) == 299
    p = {r["date"]: r for r in results("indi_plates", usable=True)}
    for a in p.values():
        assert int(a["n"]) == len(set(a["products"].split("|"))) >= 2
        assert abs(float(a["scale_dr3"]) - 13.26) < 0.23 and abs(float(a["north_dr3"])) < 2.0
        assert 0.004 <= float(a["sigma_scale"]) < 0.035 and 0.02 <= float(a["sigma_north"]) < 0.20
    band = one(
        "indi_refraction", aperture_pix=2.2, pwv_mm=2.0, airmass=1.25, transparent_tail=False
    )
    near(band["diff_at_45_mas"], -2.15, 0.03)
    assert float(band["ba_um"]) < float(band["bb_um"])
    old = {r["date"] for r in results("indi_naco_log")}
    new = {r["date"]: r for r in results("indi_extra", adopt=True)}
    assert len(results("indi_extra")) == 64 and len(new) == 5 and old.isdisjoint(new)
    by = {r["product"]: r for r in results("indi_exposures")}
    for r in results("indi_extra"):
        assert (r["adopt"] == "True") == (
            r["control"] == "False" and r["calibrated"] == "True" and r["quality"] == "True"
        )
        assert (r["control"] == "True") == (r["date"] in old)
        if r["adopt"] != "True":
            continue
        assert r["band"] == "J" and r["standards"] == p[r["date"]]["products"]
        files = r["files"].split("|")
        assert len(set(files)) == int(r["n_keep"]) >= 3 and int(r["n_dither"]) >= 2
        assert all(
            by[k]["keep"] == "True" and by[k]["calibrated"] == "True" and by[k]["date"] == r["date"]
            for k in files
        )
        near(r["east"], np.median([float(by[k]["east"]) for k in files]))
        near(r["north"], np.median([float(by[k]["north"]) for k in files]))
        S = np.array(
            [[float(r["se"]) ** 2, float(r["cov"])], [float(r["cov"]), float(r["sn"]) ** 2]]
        )
        np.testing.assert_allclose(
            np.linalg.eigvalsh(S), sorted([float(r["sigma_r"]) ** 2, float(r["sigma_t"]) ** 2])
        )
    held = results("indi_new_predictions", source="wide orbit")
    assert set(new) == {r["date"] for r in held}
    for r in held:
        near(
            r["total"],
            np.hypot(
                float(r["obs_e"]) - float(r["pred_e"]), float(r["obs_n"]) - float(r["pred_n"])
            ),
        )
    assert int(one("indi_new_orbits", model="calibrated")["dates"]) == 38 + len(new)
    assert len(p) == 30 and sum(int(r["n_keep"]) for r in new.values()) == 32
    assert len(results("indi_colour_audit")) == 20
    for sample, n, factor, nominal in [
        ("control", 15, 0.65389, 5.85382),
        ("extra", 5, 0.80052, 1.55764),
    ]:
        nights = results("indi_colour_holdout", sample=sample)
        assert len(nights) == n and all((r["date"] in old) == (sample == "control") for r in nights)
        for cov in ("nominal", "common plate"):
            for model, field in (("no colour", "uncorrected"), ("nominal", "nominal")):
                q = one("indi_colour_audit", sample=sample, covariance=cov, estimator=model)
                assert int(q["n_training"]) == (38 if sample == "extra" else 38 - n)
                assert int(q["dof"]) == 2 * n
                near(q["rms_mas"], np.sqrt(np.mean([float(row[field]) ** 2 for row in nights])))
        near(
            one("indi_colour_audit", sample=sample, covariance="nominal", estimator="nominal")[
                "chi2"
            ],
            nominal,
        )
        near(
            one(
                "indi_colour_audit", sample=sample, covariance="nominal", estimator="fitted colour"
            )["colour_factor"],
            factor,
        )
    near(one("indi_new_checks", source="wide orbit")["chi2_pred"], 1.55764)
    near(one("indi_new_search", host="Ba", lo=10, noise="wild")["p"], 0.31616)
    parts = results("indi_ellipse_phases")
    limits = results("indi_ellipses")
    check_bounds(limits)
    for r in limits:
        key = ("setting", "day", "host", "ecc")
        choices = [a for a in parts if all(r[k] == a[k] for k in key)]
        assert len(choices) == int(r["n_phase"]) == (64 if float(r["ecc"]) else 1)
        near(r["mass_99"], max(float(a["mass_99"]) for a in choices))
    check_trial_bank("indi_new")
    print(
        "NACO exposures, plate calibration, independent nights, two-host null simulations and mass envelopes passed."
    )


def check_fors():
    import numpy as np
    from scipy.stats import chi2

    from fors_input import verify_positions
    from fors_pair import ratio

    verify_positions()
    near(ratio(), 1.0 / 5.04)
    log = results("fors_log")
    assert len(log) == 87 and sum(bool(r["reported"]) for r in log) == 84
    assert sum(int(r["reported"] or 0) for r in log) == 904
    frames = results("fors_inventory")
    assert (
        len(frames) == 943
        and len({x for r in frames for x in (r["product"], r["second_chip"])}) == 1886
    )
    keep = {r["key"]: r for r in frames if r["selected"] == "True"}
    meta = read("input/fors_frames.csv")
    assert len(keep) == len(meta) == 102
    hashes = {r["key"]: r["sha256"] for r in read("archive.csv")}
    for r in meta:
        v = keep[r["key"]]
        assert r["sha256"] == hashes[r["key"]] and r["product"] == v["product"]
        assert 0 < float(v["seeing"]) <= 0.57 and r["detector"] == "CCID20-14-5-3"
    stars = read("input/fors_stars.csv")
    assert len(results("fors_references")) == len(stars) == sum(int(r["n_ref"]) for r in meta)
    assert not any(r["source_id"] in {"6412596012147286784", "6412596012148550528"} for r in stars)
    with np.load("input/fors_windows.npz") as a:
        assert a["stars"].shape == (len(stars), 35, 35) and a["target"].shape == (len(meta), 63, 63)
    plates = {r["key"]: r for r in results("fors_plates")}
    pairs = {r["key"]: r for r in results("fors_pair")}
    assert set(plates) == set(pairs) == set(keep)
    for key, obs in pairs.items():
        if obs["use"] != "True":
            continue
        p = plates[key]
        assert p["usable"] == "True" and int(p["n_fit"]) >= 14
        A = np.array([[float(p["ee"]), float(p["en"])], [float(p["ne"]), float(p["nn"])]])
        e, n = A @ np.array([float(obs["p2"]), float(obs["p3"])])
        near(e, obs["east"])
        near(n, obs["north"])
        assert 0.105 < float(obs["contrast"]) < 0.35
        q = np.deg2rad(float(obs["zenith_pa"]))
        near(e * np.cos(q) - n * np.sin(q), obs["cross"])
    z = results("fors_epochs", accepted=True)
    assert len(results("fors_epochs")) == len(z) == 15
    assert len(stars) == 5204 and sum(int(r["n_keep"]) for r in z) == 100
    for r in z:
        assert int(r["n_keep"]) == len(set(r["products"].split("|"))) >= 4
        assert int(r["dithers"]) >= 3 and 3.0 <= float(r["uncertainty"]) <= 11.0
        near(float(r["u"]) ** 2 + float(r["v"]) ** 2, 1.0)
        a = np.deg2rad(float(r["zenith_pa"]))
        near(float(r["u"]) * np.sin(a) + float(r["v"]) * np.cos(a), 0.0)
        near(float(r["east"]) * float(r["u"]) + float(r["north"]) * float(r["v"]), r["projected"])
    assert len(results("fors_predictions", origin="binary")) == len(z)
    for r in results("fors_predictions"):
        near(float(r["projected"]) - float(r["prediction"]), r["difference"])
        near(float(r["difference"]) / float(r["sigma"]), r["residual"])
    for r in results("fors_checks"):
        near(r["p_pred"], chi2.sf(float(r["chi2_pred"]), len(z)))
        near(r["loss"], float(r["chi2_pred"]) + float(r["logdet"]))
    assert int(one("fors_binary", model="all")["dof"]) == int(
        one("indi_new_orbits", model="calibrated")["dof"]
    ) + len(z)
    check_bounds(results("fors_bounds"))
    check_trial_bank("fors")
    print(
        "FORS2 log, detector windows, field calibration, positions, withheld forecasts and trial counts passed."
    )


def check_split():
    import numpy as np

    for s, n, q, k in [("Gaia", 185, 1, 21), ("images", 101, 0, 7)]:
        r = one("indi_split_binary", source=s)
        assert int(r["n"]) == n + q and int(r["measured"]) == n and int(r["dof"]) == n + q - k
        near(r["reduced"], float(r["chi2"]) / int(r["dof"]))
        assert 11.0 < float(r["period"]) < 11.05 and 0.53 < float(r["ecc"]) < 0.55
    grid = results("indi_split_grid")
    trials = results("indi_split_null")
    assert len(grid) == 4432 and len(trials) == 4 * 4095 and len(results("indi_split_search")) == 6
    for r in results("indi_split_search"):
        col = "relative" if r["source"] == "images" else "Gaia_" + r["host"]
        point = max(grid, key=lambda x: float(x[col]))
        near(r["gain"], point[col])
        near(r["period"], point["period"])
        draw = [t for t in trials if (t["noise"], t["source"]) == (r["noise"], r["source"])]
        assert len(draw) == len(set(a["draw"] for a in draw)) == 4095
        a = np.array([float(x["gain"]) for x in draw])
        above = (a >= float(r["gain"])).sum()
        assert int(r["above"]) == above
        near(r["p"], (above + 1.0) / 4096.0)
        near(r["threshold"], np.quantile(a, 0.99, method="higher"))
    transfers = results("indi_split_transfer")
    assert len(transfers) == 8
    for r in transfers:
        assert r["source"] != r["target"] and (r["selection"] in (r["source"], "joint"))
        near(r["fixed_vs_free"], float(r["change_test"]) + float(r["gain_test_free"]))
        near(r["linear_change"], (1.0 - 2.0 * float(r["linear_scale"])) / float(r["scale_se"]) ** 2)
        v = np.array([float(r[k]) for k in ("cos_E", "sin_E", "cos_N", "sin_N")])
        near(r["axis_train"], np.linalg.norm(v.reshape(2, 2), 2))
        assert -1.0e-6 <= float(r["gain_scaled"]) <= float(r["gain_test_free"]) + 1.0e-5
    ba, bb = sorted((r for r in transfers if r["selection"] == "images"), key=lambda r: r["host"])
    for k in ("cos_E", "sin_E", "cos_N", "sin_N"):
        near(ba[k], -float(bb[k]), 2.0e-5)
    assert len(results("indi_split_agreement")) == 6
    for r in results("indi_split_agreement"):
        near(
            r["tension"], float(r["gaia_gain"]) + float(r["images_gain"]) - float(r["shared_gain"])
        )
        near(r["nonlinear_tension"], float(r["nonlinear_separate"]) - float(r["nonlinear_shared"]))
        near(r["tension"], r["nonlinear_tension"], 0.02)
        for k in ("gaia", "images", "full"):
            near(r["axis_" + k + "_99"], float(r["mj_" + k + "_99"]) * float(r["mas_per_mj"]))
            assert float(r["mj_" + k + "_99"]) > float(r["mj_" + k + "_best"])
        assert 13.24 < float(r["edge_delta"]) < 13.32
    a = one("indi_split_transfer", selection="Gaia", host="Ba")
    near(a["period"], 54.703704)
    near(a["change_test"], 53.13142, 0.002)
    near(
        one("indi_split_agreement", selection="Gaia", host="Ba")["nonlinear_tension"],
        10.5171,
        0.002,
    )
    local = results("indi_split_local")
    assert len(local) >= 4 * 257
    for z in local:
        near(z["gain"], float(z["shared_gain"]) + float(z["tension"]) - float(z["gain_test"]))
        assert float(z["tension"]) >= -1.0e-6
    close = [
        float(q["change_test"])
        for q in local
        if q["source"] == "Gaia" and q["host"] == "Ba" and float(q["below_local_max"]) <= 1.0
    ]
    assert len(close) >= 40 and 37.0 < min(close) < 38.0 and 74.0 < max(close) < 75.0
    print(
        "Independent Gaia and image fits, sign symmetry, trial maxima, prediction costs and combined covariance passed."
    )


def check_complete():
    import numpy as np

    bounds = results("indi_final_bounds")
    detail = results("indi_final_phases")
    assert len(bounds) == 68 and len(detail) == 1316
    check_bounds(bounds)
    for r in bounds:
        if r["setting"] == "two signals":
            continue
        phases = [z for z in detail if all(z[k] == r[k] for k in ("setting", "host", "day", "ecc"))]
        assert len(phases) == int(r["n_phase"]) == (64 if float(r["ecc"]) else 1)
        near(r["mass_99"], max(float(a["mass_99"]) for a in phases))
        if (
            r["setting"] == "combined"
            and not float(r["ecc"])
            and float(r["day"]) in (20.0, 30.0, 60.0, 100.0, 180.0)
        ):
            z = one("fors_bounds", setting="all", host=r["host"], day=r["day"])
            near(r["mass_99"], z["mass_99"])
    for h, q, v in [("Ba", 1.46147, 1.9691), ("Bb", 1.63246, 2.2513)]:
        near(
            one("indi_final_bounds", setting="combined", host=h, day=100.0, ecc=0.0)["mass_99"],
            q,
            0.0001,
        )
        near(
            one("indi_final_bounds", setting="combined", host=h, day=100.0, ecc=0.6)["mass_99"],
            v,
            0.0001,
        )
    power = results("indi_final_recovery")
    limits = results("indi_final_limits")
    assert len(power) == 8 * 17 * 4 and len(limits) == 8 * 4
    for r in power:
        assert int(r["trials"]) == 4096 and int(r["seed"]) == 247012
        assert 0 <= int(r["detections"]) <= 4096
        assert int(r["detections"]) == sum(int(r[k]) for k in ("recovered", "wrong_host", "alias"))
        near(r["recovery"], float(r["recovered"]) / 4096.0)
        assert float(r["low95"]) - 1.0e-10 <= float(r["recovery"]) <= float(r["high95"]) + 1.0e-10
    for line in limits:
        z = [r for r in power if all(r[k] == line[k] for k in ("noise", "host", "period_d"))]
        assert len({r["mass_mj"] for r in z}) == len(z) == 17
        levels = np.array([float(q["recovery"]) for q in z])
        masses = np.array([float(q["mass_mj"]) for q in z])
        assert np.all(np.diff(masses) > 0.0)
        near(line["at_1mj"], levels[masses == 1.0].item())
        for q in (50, 90):
            above = np.where(np.minimum.accumulate(levels[::-1])[::-1] >= q / 100.0)[0]
            if len(above):
                near(line["m%d_mj" % q], masses[above[0]])
            else:
                assert not line["m%d_mj" % q]
    print("Final eccentric, shared calibration, two-signal and blind recovery tests passed.")


def check_geometry():
    """Check a closed form example, contrast signs and all orbital witnesses."""
    import numpy as np
    from scipy.spatial.transform import Rotation
    from scipy.special import ndtri
    from scipy.stats import chi2

    from joint_limits import plane
    from orbit3d import H, bound, linear_form, orientation
    from orbits import KM, MJ, TAU, YR, alpha, projected

    near(H, chi2.ppf(0.99, 6))
    rng = np.random.default_rng(5431)
    unit = Rotation.random(128, random_state=rng)
    matrices = unit.as_matrix()[:, :, :2]
    for q, V in zip(unit.as_quat(), matrices):
        w = np.empty(6)
        x = np.roll(q, 1) * rng.uniform(0.7, 2.0)
        orientation(x, w)
        np.testing.assert_allclose(w, V.ravel(), atol=1.0e-10)
        u = rng.standard_normal(6)
        A = np.zeros((4, 4))
        linear_form(u, A)
        near(x @ A @ x, x @ x * (u @ w), 1.0e-10)
    # Orthogonal Procrustes has an analytic solution for spherical errors.
    # Use both a point inside the ellipsoid and a point outside it.
    for amp in (0.65, 4.5):
        b = np.array([1.0, 0.2, 0.1, 0.78, 0.4, -0.15]) * amp
        s = np.linalg.svd(b.reshape(3, 2), compute_uv=False).sum()
        root = (s + np.sqrt(s * s + 2.0 * (H - b @ b))) / 2.0
        v = bound(np.eye(6), b, np.linalg.norm(b) + np.sqrt(H))
        assert v["witness"] <= root + 1.0e-7 and root <= v["upper"] + 1.0e-7
        assert v["upper"] / root < 1.00051
    # The plane derivative and an independent sky-to-RV reconstruction must
    # agree up to the line-of-sight reflection.
    t = np.linspace(-1000.0, 450.0, 19)
    for e in (0.0, 0.3, 0.6):
        W = matrices[3] * 0.8
        p = 40.31815197
        v, K = projected(W[:2].ravel(), t, p, e, 0.125, 46.873)
        z = plane(t, np.zeros_like(t), p, e, 0.125, True) @ W[2] * KM / 46.873
        np.testing.assert_allclose(z, v * np.sign(z @ v), atol=1.0e-8)
        width = np.linspace(0.001, 0.025, len(t))
        d0 = plane(t - 0.5 * width, np.zeros_like(t), p, e, 0.125)
        d1 = plane(t + 0.5 * width, np.zeros_like(t), p, e, 0.125)
        np.testing.assert_allclose(
            (d1 - d0) / width[:, None], plane(t, width, p, e, 0.125, True), atol=1.0e-8
        )
        near(K, TAU * KM / (p * 46.873) * np.linalg.norm(W[2]) / np.sqrt(1.0 - e * e))
    # Wilson intervals are unaffected by negligible binomial probability
    # underflow in some older SciPy builds.
    c = ndtri(0.975)
    for s in results("indi_final_recovery"):
        n = int(s["trials"])
        f = float(s["recovery"])
        mid = (f + c * c / (2 * n)) / (1 + c * c / n)
        half = c * np.sqrt(f * (1 - f) / n + c * c / (4 * n * n)) / (1 + c * c / n)
        near(s["low95"], mid - half, 1.0e-10)
        near(s["high95"], mid + half, 1.0e-10)
    data = results("joint_limits")
    certificates = results("joint_certificates")
    assert len(data) == len(certificates) == 2196
    assert len(results("joint_phase_grid")) == 30
    W = matrices.reshape(-1, 6)
    for j, (r, a) in enumerate(zip(data, certificates)):
        assert r["id"] == a["id"] == str(j) and r["status"] == a["status"]
        Q = np.zeros((6, 6))
        for i in range(6):
            for k in range(i, 6):
                Q[i, k] = Q[k, i] = float(a["q%d%d" % (i, k)])
        np.linalg.cholesky(Q)
        b = np.array([float(a["c%d" % i]) for i in range(6)])
        near(b @ Q @ b, float(r["gain_sky"]) + float(r["gain_rv"]), 1.0e-6)
        # Independently intersect each ellipsoid with 128 unrelated
        # directions. This does not rely on the orientation optimizer.
        f = np.sum((W @ Q) * W, axis=1)
        g = W @ (Q @ b)
        dt = g * g - f * (b @ Q @ b - H)
        lo = np.where(dt >= 0, (g + np.sqrt(np.maximum(dt, 0.0))) / f, -1.0).max()
        if r["status"] == "empty":
            assert lo < 0 and not r["joint_upper_mas"] and not a["witness"]
            assert r["setup"] == "original errors"
            continue
        assert r["status"] == "bounded"
        v = np.array([float(a["w%d" % i]) for i in range(6)])
        lower = float(a["witness"])
        upper = float(a["upper"])
        near(upper, r["joint_upper_mas"])
        assert upper <= float(r["sky_six_mas"]) + 1.0e-8 and 0 < lower <= upper + 1.0e-8
        assert upper / lower <= 1.000501 and lo < upper + 1.0e-7
        near((v - b) @ Q @ (v - b), H, 1.0e-5)
        near(float(r["witness_sky_cost"]) + float(r["witness_rv_cost"]), H)
        C = v.reshape(3, 2)
        assert np.max(np.abs(C.T @ C / (lower * lower) - np.eye(2))) < 1.0e-8
        near(np.linalg.norm(C[:2], 2), lower)
        p = float(r["period"])
        e = float(r["ecc"])
        plx = float(r["plx"])
        mass = float(r["host_mj"])
        near(r["witness_K_kms"], np.linalg.norm(C[2]) * KM * TAU / (p * plx * np.sqrt(1.0 - e * e)))
        for k in ("sky", "joint"):
            v = r[k + "_upper_mj"]

            def radius(m):
                if r["fixed_total"] == "True":
                    return plx * (p / YR) ** (2.0 / 3.0) * (mass / MJ) ** (1.0 / 3.0) * m / mass
                return alpha(p, m, mass, plx)

            if v:
                near(r[k + "_upper_mas"], radius(float(v)), 1.0e-6)
            else:
                assert radius(mass * float(r["max_ratio"])) <= float(r[k + "_upper_mas"])
    for group in results("joint_phase_grid"):
        ids = data[int(group["witness_id"])]
        keys = ("source_id", "period", "ecc")
        z = [
            a
            for a in data
            if a["selection"] == "phase grid" and all(a[k] == group[k] for k in keys)
        ]
        assert len(z) == 64 and len({a["phase"] for a in z}) == 64
        x = [a for a in z if a["status"] == "bounded"]
        assert len(x) == int(group["valid"])
        winner = max(x, key=lambda a: float(a["joint_upper_mas"]))
        assert winner == ids and winner["joint_upper_mj"] == group["joint_upper_mj"]
        near(group["joint_upper_mas"], winner["joint_upper_mas"])
    print(
        "Physical 3D bounds, projected RV checks, analytic examples, orientation witnesses and phase grids passed."
    )


def check_benchmark():
    import numpy as np
    from scipy.stats import chi2

    from luhman_edge import directions, smallest, warm_start
    from orbits import KM, TAU

    # Minimum on the Stiefel manifold when Q is proportional to the identity.
    b = np.array([0.11, 0.22, 0.44, 0.56, -0.12, 0.30])
    s = np.linalg.svd(b.reshape(3, 2), compute_uv=False).sum()
    radius = 0.69
    start = warm_start(np.eye(6), b, radius, directions(16))
    value, x, _ = smallest(np.eye(6), b, radius, 2.0e-6, start)
    exact = b @ b + 2.0 * radius ** 2 - 2.0 * radius * s
    assert exact - 1.0e-10 <= value <= exact + 2.0e-6
    near(value, (x - b) @ (x - b), 1.0e-10)
    data = results("luhman_edge")
    expected = {
        "nominal",
        "extra noise",
        "free drift",
        "eight nights",
        "HST drift",
        "omit HST",
        "inflate astrometry",
    }
    assert len(data) == len({r["id"] for r in data}) == 14
    for name, limit, penalty in (
        ("Luhman 16 A", 0.21410772, 5.563086),
        ("Luhman 16 B", 0.17927645, 12.87363),
    ):
        assert {z["setup"] for z in data if z["target"] == name} == expected
        z = one("luhman_edge", target=name, setup="nominal")
        near(z["upper_mj"], limit, 5.0e-8)
        near(z["delta_best"], penalty)
    records = {r["id"]: r for r in results("joint_limits")}
    cert = {r["id"]: r for r in results("joint_certificates")}
    for r in data:
        previous = records[r["id"]]
        assert all(previous[k] == r[k] for k in ("source_id", "target", "period", "setup"))
        assert previous["selection"] == "specified" and float(previous["ecc"]) == 0.0
        near(r["period"], 214.48)
        near(r["mass"], 0.179275, 1.0e-10)
        a = float(r["mas"])
        near(a, float(r["mass"]) * float(r["semimajor_mas_per_mj"]), 1.0e-10)
        lo, hi = float(r["lower_mj"]), float(r["upper_mj"])
        assert float(previous["witness_mj"]) <= lo <= hi <= float(previous["joint_upper_mj"])
        assert lo >= float(r["mass"]) and hi <= lo * 1.00000011
        best = float(r["cost_min_upper"])
        near(best - float(r["cost_min_lower"]), 2.0e-6, 1.0e-10)
        near(r["threshold"], chi2.ppf(0.99, 6), 1.0e-9)
        assert r["inside"] == "True" and best < float(r["threshold"])
        c = cert[r["id"]]
        cols = range(6)
        x = np.array([float(r["best%d" % i]) for i in cols])
        m = x.reshape(3, 2)
        np.testing.assert_allclose(m.T @ m, np.eye(2) * a * a, atol=1.0e-9)
        b = np.array([float(c["c%d" % i]) for i in cols])
        Q = np.array([[float(c["q%d%d" % (min(i, j), max(i, j))]) for j in cols] for i in cols])
        near(best, (x - b) @ Q @ (x - b), 1.0e-7)
        near(r["null_cost"], b @ Q @ b, 1.0e-8)
        near(r["delta_best"], best - b @ Q @ b, 1.0e-8)
        near(r["delta_best"], float(r["delta_best_sky"]) + float(r["delta_best_rv"]), 1.0e-8)
        scale = TAU * KM / float(r["period"]) / float(previous["plx"])
        near(r["K_max"], a * scale, 1.0e-9)
        near(r["K_at_best"], np.linalg.norm(x[4:]) * scale, 1.0e-9)
        near(r["joint_ratio"], float(r["sky_ratio"]) * float(r["rv_given_sky"]), 1.0e-11)
        assert int(r["orientations"]) == 131072 and float(r["max_rel_change"]) < 4.0e-8
        near(float(r["coarse_joint_ratio"]) / float(r["joint_ratio"]), 1.0, 4.0e-8)
    print("Fixed-mass fits, orientation averages and the 214.48-day benchmark passed.")


def check_harmonized():
    from mass_table import compile_table

    data = results("mass_limits")
    assert len(data) == 554
    assert data == [{k: str(v) for k, v in entry.items()} for entry in compile_table()]
    by_id = {r["source_id"]: r for r in results("targets_plus")}
    assert len({r["source_id"] for r in data}) == 9
    assert Counter(r["target"] for r in data) == {
        "SCR J1845−6357 B": 168,
        "Luhman 16 A": 69,
        "Luhman 16 B": 69,
        "2M1510 B": 60,
        "GJ 1048 B": 54,
        "Königstuhl 1 B": 54,
        "ε Indi Ba": 34,
        "ε Indi Bb": 34,
        "G 196−3 B": 12,
    }
    assert Counter(r["status"] for r in data) == {
        "ok": 463,
        "empty confidence region": 5,
        "beyond equal masses": 86,
    }
    origins = {p: read(p) for p in set(r["origin"] for r in data)}
    for r in data:
        cat = by_id[r["source_id"]]
        assert cat["reference_id"] == r["reference_id"] and cat["name"] == r["target"]
        assert bool(r["upper_mj"]) == (r["status"] == "ok")
        assert bool(r["upper_mas"]) == (r["status"] != "empty confidence region")
        near(r["confidence"], 0.95 if r["target"] == "G 196−3 B" else 0.99)
        p, k = r["origin"], r["origin_key"]
        if k.startswith("row "):
            raw = origins[p][int(k.split()[1]) - 1]
            mass_field = {
                "results/indi_final_bounds.csv": "mass_99",
                "results/g196_fixed.csv": "axis_upper95_mj",
                "results/scr_bounds.csv": "mass_99_" + r["mass_basis_mj"],
            }[p]
            near(r["period_d"], raw.get("day", raw.get("period_d")))
            near(r["upper_mas"], raw.get("axis_99", raw.get("axis_upper95")))
        else:
            raw = next(x for x in origins[p] if x["id"] == k)
            assert raw["source_id"] == r["source_id"] and raw["setup"] == r["setup"]
            mass_field = "upper_mj" if p.endswith("/luhman_edge.csv") else "joint_upper_mj"
            near(r["period_d"], raw["period"])
            if r["n_phase"] == "64":
                assert raw["selection"] == "phase grid" and raw["phase"] == r["phase_at_bound"]
        if r["status"] == "ok":
            near(r["upper_mj"], raw[mass_field], 1.0e-10)
            assert (
                0.0
                < float(r["upper_mj"])
                <= float(r["mass_basis_mj"])
                * (0.5 if r["fixed_subsystem_total"] == "True" else 1.0)
            )
        elif r["status"] == "empty confidence region":
            assert r["target"] == "Königstuhl 1 B" and raw["status"] == "empty"
    print("Mass bounds, status flags, confidence levels, component IDs and source rows passed.")


def check_report():
    from bs4 import BeautifulSoup

    content = Path("REPORT.html").read_text()
    assert "@@" not in content
    soup = BeautifulSoup(content, "html.parser")
    ids = [x["id"] for x in soup.select("[id]")]
    assert len(ids) == len(set(ids))

    def links(link):
        parts = urlsplit(link)
        if parts.scheme:
            assert parts.scheme in ("https", "http"), link
            return
        if parts.path:
            assert Path(unquote(parts.path)).is_file(), link
        if parts.fragment and parts.path in ("", "REPORT.html"):
            assert parts.fragment in ids, link

    for tag in soup.select("a[href]"):
        links(tag["href"])
    for name in ("REPORT.md", "METHODS.md", "README.md"):
        for u in re.findall(r"\]\(([^\s)]+)\)", Path(name).read_text()):
            links(u)
    assert len(soup.select("img")) == 15
    assert all(
        x.get("src", "").startswith("data:image/png;base64,") and x.get("alt")
        for x in soup.select("img")
    )
    embedded = json.loads(soup.select_one("#measurements").string)
    for stem in (
        "imaging_positions",
        "companion_rvs",
        "primary_rvs",
        "gaia_transits",
        "mass_limits",
    ):
        assert embedded[stem] == results(stem)
    data = json.loads(soup.select_one("#rows").string)
    assert sorted(data, key=lambda x: x["source_id"]) == sorted(
        results("targets_plus"), key=lambda x: x["source_id"]
    )
    print("Report links, inline images and complete 140-source explorer data passed.")


def check_manifest():
    rows = Path("MANIFEST.sha256").read_text().splitlines()
    assert rows and len(rows) == len(set(rows))
    for line in rows:
        expected, path = line.split("  ", 1)
        assert Path(path).is_file(), path
        with open(path, "rb") as f:
            h = hashlib.sha256()
            for b in iter(lambda: f.read(1048576), b""):
                h.update(b)
        assert expected == h.hexdigest(), path
    print("All", len(rows), "released files match their SHA-256 digests.")


def check_repository():
    """Check the Git subset strictly without treating absent full-size files as inputs."""
    from tempfile import TemporaryDirectory

    from download import packed_queries
    from inventory import sha
    from replay_indi import prepare

    recipes = packed_queries()
    ledger = read("archive.csv")
    assert len(recipes) == 3491 and len(ledger) == 3501
    assert len({r["key"] for r in ledger}) == len(ledger)
    assert Counter(r["state"] for r in ledger) == {"frozen": 1571, "optional": 1639, "unused": 291}
    assert set(recipes) == {r["key"] for r in ledger if r["service"] != "skycalc"}
    available = set()
    for row in ledger:
        p = Path(row["path"])
        assert not p.is_absolute() and ".." not in p.parts
        if row["service"] == "skycalc":
            assert Path(row["recipe"]) == Path("input") / (row["key"] + ".json")
            assert json.loads(Path(row["recipe"]).read_text())
        else:
            query = recipes[row["key"]]
            assert Path(row["recipe"]) == Path("queries") / (row["key"] + ".json")
            assert all(query[k] == row[k] for k in ("key", "service", "path", "url"))
        if row["state"] == "frozen" and p.is_file():
            assert sha(p) == row["sha256"] and p.stat().st_size == int(row["bytes"]), str(p)
            available.add(p)
    pinned = {Path(line.split("  ", 1)[1]) for line in Path("MANIFEST.sha256").read_text().splitlines()
              if line.split("  ", 1)[1].startswith("raw/")}
    assert len(pinned) == 29 and pinned <= available, sorted(pinned - available)
    print("Checked", len(ledger), "request records and", len(available), "local archive responses.")

    # Exercise the same copy step as the long fit. Checking the source tree
    # alone cannot detect a missing reference catalogue in the run directory.
    other = {Path("raw") / name for name in ("alternate_rvs.csv", "gem_005.json", "rv_j0844_rvs.csv")}
    required = pinned - other
    with TemporaryDirectory() as tmp:
        dest = Path(tmp) / "indi"
        prepare(dest)
        for p in sorted(required):
            assert (dest / p).is_file() and sha(dest / p) == sha(p), str(p)
    print("Checked", len(required), "archive inputs in a fresh ε Indi run directory.")


def check_recipes():
    records = read("archive.csv")
    tags = Counter(r["state"] for r in records)
    assert tags == {"frozen": 1571, "optional": 1639, "unused": 291}, tags
    assert len(set(r["key"] for r in records)) == len(records)
    paths = set()
    for rec in records:
        p = Path(rec["path"])
        assert not p.is_absolute() and ".." not in p.parts
        assert Path(rec["recipe"]).is_file()
        if rec["state"] == "frozen":
            assert p.stat().st_size == int(rec["bytes"]) and re.fullmatch(
                "[0-9a-f]{64}", rec["sha256"]
            ), str(p)
            paths.add(p)
    assert paths == {p for p in Path("raw").rglob("*") if p.is_file() and p.name != ".DS_Store"}
    print("Archive recipes and byte lengths of packaged raw data passed.")


def main():
    if not __debug__:
        raise RuntimeError("Run Python without optimization so assertions are active.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hash", action="store_true", help="Verify every released file before replay.")
    p.add_argument(
        "--science-only",
        action="store_true",
        help="Run the numerical and observational checks alone.",
    )
    p.add_argument("--full-archive", action="store_true",
                   help="Require the full archive responses and separate query files")
    opts = p.parse_args()
    if opts.science_only and opts.full_archive:
        p.error("Choose either --science-only or --full-archive")
    os.chdir(ROOT)
    for step in (
        check_survey,
        check_orbits,
        check_direct,
        check_binary,
        check_indi_timing,
        check_naco,
        check_fors,
        check_split,
        check_complete,
        check_geometry,
        check_benchmark,
        check_harmonized,
        check_scr,
        check_luhman,
        check_stars,
        check_gaia_transits,
        check_measurements,
        check_infrared,
        check_rv_limits,
    ):
        step()
    if not opts.science_only:
        check_report()
        if opts.full_archive or not Path("queries.jsonl").exists():
            check_recipes()
        else:
            check_repository()
    if opts.hash:
        check_manifest()
    print("Verification completed.")


if __name__ == "__main__":
    main()
