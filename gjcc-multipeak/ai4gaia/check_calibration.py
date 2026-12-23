"""Check the published calibration summaries with the Python standard library."""
import csv
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parent / "results"


def rows(name, **filters):
    with (ROOT / name).open(newline="", encoding="utf-8") as fp:
        return [row for row in csv.DictReader(fp)
                if all(row[key] == value for key, value in filters.items())]


def check(cond, label):
    if not cond:
        raise ValueError(label)


def main():
    paired = rows("regional_mae_uas.csv", sample="matched")
    check(len({r["region"] for r in paired}) == 12, "Missing matched fields")
    gain = 100 * (1 - mean(float(r["real"]) for r in paired)
                  / mean(float(r["shift_refit"]) for r in paired))
    summary, = rows("comparison.csv", sample="matched", model="real", base="shift_refit")
    check(int(summary["n_pairs"]) == 189180 and abs(gain - float(summary["region_gain_pct"])) < 1e-6,
          "Timing control")
    xp, = rows("xp_transits.csv", group="all", comparison="broad")
    check(int(xp["stars"]) == 6240 and int(xp["n"]) == 503791, "Spectral coverage")
    xp_gain = 100 * (1 - float(xp["mean_XP"]) / float(xp["mean_base"]))
    check(abs(xp_gain - .03047441) < 1e-6, "Mean XP gain")
    tests = {r["model"]: float(r["uas_transit"]) for r in rows("xp_20controls.csv")}
    nulls = [tests[f"null{i}"] for i in range(951, 971)]
    check(tests["XP"] < min(nulls) <= max(nulls) < tests["broad"], "XP controls")
    perm_gain = median(100*(1 - tests["XP"]/x) for x in nulls)
    check(abs(perm_gain - .02084) < .00001, "Median XP gain")
    for model, caught, stars in [("scatter", 340, 37), ("logit_ipd", 374, 34), ("ccd_ipd", 369, 34)]:
        r, = rows("ccd_screen.csv", model=model, subset="all", budget="0.0500000")
        check([int(r[k]) for k in ("flags", "extreme", "caught", "caught_stars")] ==
              [1934, 395, caught, stars], model)
    year = {r["model"]: float(r["mean_pct"])
            for r in rows("power.csv", subset="all", period_days="365.25")}
    check(abs(year["annual_fov_independent"] - 43.64658) < .00001, "Independent offsets")
    check(abs(year["template_reselected"] - 99.89168) < .00001, "Conditional template")
    check(sum(int(r["trials"]) for r in rows("transfer_selection.csv")) == 799232, "Projection count")
    print(f"Timing gain {gain:.5f}%. XP vs broad {xp_gain:.5f}%. XP vs shuffles {perm_gain:.5f}%.")
    print("CCD review counts and orbital signal retention agree with the report.")


if __name__ == "__main__":
    main()
