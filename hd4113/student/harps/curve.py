"""Generate a smooth RV curve and cross-check the equal-weight astrometric forecast."""
import json
import numpy as np
from scipy.special import ndtr
from forecast import records, STUDENT, load, reflex, record, save
from projection import relative


def main():
    rows = records("visits.csv")
    p = [r for r in rows if "2027-09-24" < r["utc"] < "2027-10-07"]
    t = np.array([float(r["bjd_tdb"]) for r in p])
    xx = np.arange(8 * (len(p) - 1) + 1) / 8.0
    tt = np.interp(xx, np.arange(len(t)), t)
    pos = {}
    data = json.loads((STUDENT / "results/values.json").read_text())
    columns = {}
    for k in "HL":
        d = load(k)
        pos[k] = relative(d, [data["forecast_jd_tdb"]])[:, 0]
        x = np.hstack([reflex(d, "b", y) + reflex(d, "C", y) for y in np.array_split(tt, 6)])
        x = x - x[:, xx == 3]
        columns[k] = np.quantile(x, [0.16, 0.5, 0.84], axis=0)
        for r in records("harps_2027.csv"):
            j = [a["utc"] for a in p].index(r["utc"]) * 8
            assert abs(columns[k][1, j] - float(r[k + "_delta_rv_mps_p50"])) < 0.0003
    record(
        "curve.csv",
        [
            dict(
                days_since_Sep24_05UTC=round(float(xx[j]), 4),
                **{
                    k + "_" + m: round(columns[k][i, j], 5)
                    for k in "HL"
                    for i, m in enumerate(("p16", "p50", "p84"))
                }
            )
            for j in range(len(xx))
        ],
    )
    x, y = [np.median(pos[k], axis=0) for k in "HL"]
    delta = x - y
    unit = delta / np.linalg.norm(delta)
    prob = {
        k: float(ndtr(sign * ((pos[k] - (x + y) / 2) @ unit) / 2.0).mean())
        for k, sign in [("H", 1), ("L", -1)]
    }
    other = data["forecast_design"]
    assert abs(other["separation_mas"] - np.linalg.norm(delta)) < 0.00001
    for k in "HL":
        assert (
            abs(prob[k] - next(z[k] for z in other["accuracy"] if z["sigma_axis_mas"] == 2))
            < 1.0e-7
        )
    test = dict(
        forecast_jd_tdb=data["forecast_jd_tdb"],
        sigma_axis_mas=2.0,
        gap_mas=np.linalg.norm(delta),
        prob_nearer_own_median=prob,
        equal_weight_accuracy=(prob["H"] + prob["L"]) / 2,
    )
    save("sky_comparison.json", test)
    print(test)


if __name__ == "__main__":
    main()
