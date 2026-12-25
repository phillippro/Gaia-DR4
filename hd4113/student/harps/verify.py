"""Check the archived HARPS forecast offline, optionally against the original draws."""
import argparse
import csv
import json
from datetime import date, datetime, timedelta
from math import isclose
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT / name).read_text())


def records(name):
    with (ROOT / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def check_schedules():
    visits = records("visits.csv")
    by_date = {r["utc"]: r for r in visits}
    assert len(by_date) == len(visits) == 51
    assert all(float(v["sun_alt_deg"]) < -18 and float(v["alt_deg"]) > 40 for v in visits)
    plans = records("harps_2027.csv")
    dates = [r["utc"] for r in plans]
    selected = {
        (int(r["n"]), r["mode"]): r["times_utc"].split() for r in records("date_search.csv")
    }
    assert selected[4, "free"] == selected[4, "pairs"] == dates
    assert selected[2, "free"] == [dates[0], dates[-1]]
    schedules = records("designs.csv")
    bench = {(r["design"], r["noise"]): r for r in schedules}
    assert len(bench) == len(schedules) == 39
    for (name, noise), entry in bench.items():
        times = entry["times_utc"].split()
        assert noise in ("quiet", "base", "noisy")
        assert times == bench[name, "base"]["times_utc"].split()
        assert len(times) == len(set(times)) == int(entry["visits"])
        assert set(times) <= set(by_date)
    for name, key in [
        ("preferred4", (4, "free")),
        ("two_flanks", (2, "free")),
        ("contiguous4", (4, "adjacent")),
    ]:
        assert bench[name, "base"]["times_utc"].split() == selected[key]
    assert set(bench["five_plus_passage", "base"]["times_utc"].split()) == set(
        bench["four_flanks", "base"]["times_utc"].split()
    ) | set(bench["five_seasons", "base"]["times_utc"].split())
    curve = records("curve.csv")
    interaction = read("interaction.json")
    jds = [float(by_date[t]["bjd_tdb"]) for t in dates]
    assert interaction["jds"] == jds
    for row in plans:
        when = datetime.fromisoformat(row["utc"])
        assert date.fromisoformat(row["local_evening"]) == when.date() - timedelta(days=1)
        days = (when - datetime(2027, 9, 24, 5)).total_seconds() / 86400
        c = next(r for r in curve if float(r["days_since_Sep24_05UTC"]) == days)
        for k in "HL":
            for q in ["p16", "p50", "p84"]:
                assert abs(float(c[k + "_" + q]) - float(row[k + "_delta_rv_mps_" + q])) < 0.0002
        diff = float(row["H_delta_rv_mps_p50"]) - float(row["L_delta_rv_mps_p50"])
        assert isclose(diff, float(row["delta_H_minus_L_mps"]), abs_tol=1.0e-9)
    return plans, jds, bench


def check_forecasts(bench):
    secular = read("../results/kozai.json")
    prior, ephem = read("before.json"), read("ephemeris.json")
    experiment = read("interaction.json")
    assert experiment["epoch"] == secular["epoch_jd"]
    sims = read("simulations.json")
    sizes = {"preferred4": 4096, "two_flanks": 2048, "five_plus_passage": 4096}
    assert sims.keys() == sizes.keys()
    for k in "HL":
        fit = secular["fits"][k]
        assert ephem[k]["n"] == fit["n"] == secular["chains"] * secular["per_chain"]
        assert experiment[k]["n"] == secular["chains"] * 40
        assert isclose(prior[k]["T_hr"], ephem[k]["T_std_h"])
        for event, field in [("libration", "KL"), ("low", "low")]:
            p = fit["events"][event]["n"] / fit["n"]
            assert isclose(prior[k][field] ** 2, p * (1.0 - p))
        assert isclose(ephem[k]["prob_lib"], fit["events"]["libration"]["fraction"])
        for name, res in sims.items():
            row = bench[name, "base"]
            stats = res[k]
            assert stats["draws"] == sizes[name]
            assert stats["effective_weight_count"][2] > 1000
            assert isclose(stats["T_hr"]["prior_sd"], prior[k]["T_hr"])
            assert 0.95 < stats["T_hr"]["variance_check"] < 1.05
            assert abs(stats["T_hr"]["expected_posterior_rms"] - float(row[k + "_T_hr"])) < 0.025
            assert abs(float(row["linear_HL_accuracy"]) - res["equal_weight_HL_accuracy"]) < 0.012
            assert abs(stats["tilt_deg"]["expected_posterior_rms"] - prior[k]["mutual_deg"]) < 0.1
    values, sky = read("../results/values.json"), read("sky_comparison.json")
    forecast = values["forecast_design"]
    assert sky["forecast_jd_tdb"] == values["forecast_jd_tdb"]
    assert isclose(sky["gap_mas"], forecast["separation_mas"])
    row = next(r for r in forecast["accuracy"] if r["sigma_axis_mas"] == sky["sigma_axis_mas"])
    for k in "HL":
        assert isclose(sky["prob_nearer_own_median"][k], row[k])
    assert isclose(sky["equal_weight_accuracy"], (row["H"] + row["L"]) / 2)
    archive = records("eso_position.csv")
    assert len(archive) == 1 and archive[0]["instrument"] == "HARPS"


def check_samples(plans, times):
    import numpy as np
    from forecast import load, reflex, targets
    from kozai import fingerprint

    prior = read("before.json")
    for k in "HL":
        draws = load(k)
        fit = read("../results/kozai.json")["fits"][k]
        assert fingerprint(draws) == fit["state_sha256"]
        for key, values in targets(draws).items():
            assert isclose(np.std(values), prior[k][key], rel_tol=1.0e-8)
        rv = reflex(draws, "b", times) + reflex(draws, "C", times)
        changes = np.quantile(rv - rv[:, :1], [0.16, 0.50, 0.84], axis=0)
        for q, actual in zip(["p16", "p50", "p84"], changes):
            expected = [float(r[k + "_delta_rv_mps_" + q]) for r in plans]
            np.testing.assert_allclose(actual, expected, atol=2.0e-4, rtol=0)
        print(k, "verified posterior states and predicted velocity changes.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--samples", action="store_true", help="Check local draws and histories too."
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Leave assertions enabled.")
    plans, times, bench = check_schedules()
    check_forecasts(bench)
    if args.samples:
        check_samples(plans, times)
    print("HARPS forecast checks passed.")
