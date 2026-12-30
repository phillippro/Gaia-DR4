"""Run inside the unpacked archive. Pass --projection for a NumPy visit-level fit."""
from argparse import ArgumentParser
import csv
from hashlib import sha256
from math import isclose
from pathlib import Path
from statistics import mean, median

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / (name + ".tsv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def near(x, y):
    if not isclose(float(x), float(y), rel_tol=2e-8, abs_tol=2e-8):
        raise ValueError(f"Numbers disagree: {x} and {y}")


def total(rows, key):
    return sum(int(r[key]) for r in rows)


def coverage():
    geo = read("A_geometry")
    geom = {r["source_id"]: r for r in geo}
    roster = read("B_coverage")
    kept = [r for r in roster if r["status"] == "ok"]
    field = [r for r in kept if r["run"] == "reference"]
    assert len({r["source_id"] for r in roster}) == len(roster) == 4820
    assert len(field) == 1592 and len(kept) == 4715
    assert len(geo) == len(geom) == 3123
    assert set(geom) == {r["source_id"] for r in kept if r["run"] != "reference"}
    assert all(int(r["visits"]) < 20 for r in roster if r["status"] != "ok")
    assert total(kept, "visits") == 382807 and total(kept, "ccd") == 3363775
    print("A    Median annual offset power fitted by an orbit",
          f"{median(float(r['f365']) for r in geo):.3%}")
    for k, want in [("weak1_365", .00718740), ("weak2_365", .01374774),
                    ("weak1_385", .26171752), ("weak2_385", .47318327)]:
        near(median(float(r[k]) for r in geo), want)
    for row in read("B_offsets"):
        group = [r for r in field if r["band"] == row["band"]]
        assert len(group) == int(row["retained"])
        assert int(row["drawn"]) == len(group) + int(row["missing"])
        for k in ("visits", "ccd", "saturated", "gate4"):
            assert total(group, k) == int(row[k])
        offsets = [float(r["offset_uas"]) for r in group]
        near(median(offsets), row["median"])
        assert sum(b < 0 for b in offsets) == int(row["negative"])
        for key, sign in (("lower_possible", -1), ("upper_possible", 1)):
            near(median(offsets + [sign*float("inf")]*int(row["missing"])), row[key])
        for region in {r["region"] for r in group}:
            pred = median(float(r["offset_uas"]) for r in group if r["region"] != region)
            for r in group:
                if r["region"] == region:
                    near(pred, r["prediction_uas"])
    print("B   ", len(kept), "stars retained from", len(roster), "in the draw")
    return geom


def selection(geom):
    bright = read("C_bright")
    assert len(bright) == 39
    assert {r["source_id"] for r in bright} == {
        sid for sid, row in geom.items() if float(row["G"]) < 4}
    center = [r for r in bright if r["interval"] == "year"]
    ids = {r["source_id"] for r in center}
    assert len(ids) == len(center) == 31
    for r in bright:
        near(r["C"], geom[r["source_id"]]["C"])
        near(float(r["C"])**2, r["power"])
        near(float(r["base_scale"]) + float(r["delta_s"]), r["corrected_scale"])
    for r in center:
        for k in ("equal_C", "rho50_C", "color_C", "field_contrast_C"):
            assert float(r["C"]) * float(r[k]) > 0
    npos = sum(float(r["C"]) > 0 for r in center)
    assert npos == 29
    weak = [r for r in center if float(r["q"]) < 5]
    assert len(weak) == 26 and all(float(r["C"]) > 0 for r in weak)
    print("C   ", npos, "of", len(center), "positive cosines in the bright central sample")
    details = read("C_trials")
    summary = read("C_selection")
    assert len(details) == 279 and len(summary) == 9
    for s in summary:
        group = [r for r in details if (r["background"], r["arm"]) ==
                 (s["background"], s["arm"])]
        assert {r["source_id"] for r in group} == ids and len(group) == len(ids)
        for k in ("trials", "peaks", "symmetric", "year", "year_positive"):
            name = {"year": "selected", "year_positive": "positive"}.get(k, k)
            assert total(group, k) == int(s[name])
        each = [int(r["year_positive"]) / int(r["year"]) for r in group if int(r["year"])]
        assert len(each) == int(s["contributing"])
        near(mean(each), s["mean_per_cadence"])
        near(int(s["positive"])/int(s["selected"]), s["pooled"])
        if s["background"] == "block_orbit":
            print("    ", s["arm"], s["positive"], "of", s["selected"],
                  f"({float(s['pooled']):.1%})")


def recovery():
    rates = {(r["group"], r["method"]): r for r in read("D_recovery")}
    assert len(rates) == 84
    assert int(rates["all", "free"]["injected_per_interval"]) * 3 == 2445312
    for (group, method), r in rates.items():
        n = int(r["injected_per_interval"])
        assert n == 512 * int(r["n"])
        hits = int(r["count_year"])
        near(100 * hits / n, r["year"])
        near(mean(float(r[f"a{i}"]) for i in range(4)), r["year"])
        assert (int(r["count_year_gain_over_free"]) - int(r["count_year_loss_vs_free"])
                == hits - int(rates[group, "free"]["count_year"]))
    for r in read("D_width"):
        near(r["free"], rates[r["group"], "free"]["year"])
        primary = "zero" if r["method"] == "tail_zero" else "calibrated"
        near(r["primary"], rates[r["group"], primary]["year"])
    for method in ("sky", "free", "calibrated", "zero"):
        r = rates["<4", method]
        print("D   ", method, r["count_year"], "of", r["injected_per_interval"],
              f"({float(r['year']):.2f}%)")


def joint():
    points = read("E_series")
    fits = read("E_fits")
    assert len(points) == 1010 and len(fits) == 4
    for fit in fits:
        pair = fit["target"], fit["model"]
        rows = [r for r in points if (r["target"], r["model"]) == pair]
        gains = []
        for block in "GHV":
            data = [r for r in rows if r["block"] == block]
            assert len(data) == int(fit[block + "_N"])
            gain = 0.0
            for r in data:
                y, v, s = [float(r[k]) for k in ("observed", "joint", "sigma")]
                gain += v * (2*y - v) / s**2
            near(gain, fit[block + "_gain"])
            gains.append(gain)
        near(sum(gains), fit["chi2_gain"])
        print("E   ", *pair, f"gain in chi-squared {sum(gains):.2f}")


def projection():
    import numpy as np

    rows = read("A_tau")
    assert len(rows) == 59
    def col(key):
        return np.array([float(r[key]) for r in rows])

    def remove(X, y):
        return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]

    iv = 1 / col("sigma_uas")
    sky = np.column_stack([col(k) for k in "east north mu_e mu_n pf".split()])
    X = sky * iv[:, None]
    orbit = iv * col("projected_uas")
    d, r = remove(X, -iv), remove(X, orbit)
    c = (r @ d) / (np.linalg.norm(r) * np.linalg.norm(d))
    free = remove(np.column_stack((X, iv)), orbit)
    near(1 - (free @ free)/(r @ r), c**2)
    near(c, .75928931439)
    print(f"A    Tau Ceti weighted cosine {c:.4f}, power absorbed {c**2:.2%}")
    print("     Residual rms in microarcseconds",
          *(round(np.linalg.norm(y)/np.linalg.norm(iv), 2)
            for y in (remove(X[:, :4], orbit), r, free)))
    for p, expected in ((365.25, .99995185636), (385.2, .93316035533)):
        a = (2*np.pi/p) * col("t_day")[:, None]
        design = np.column_stack((X, X[:, :2]*np.cos(a), X[:, :2]*np.sin(a)))
        left = remove(design, -iv)
        f = 1 - (left @ left)/(d @ d)
        near(f, expected)
        print(f"     At {p} days an optimized orbit fits {f:.3%} of offset power")

    # Reconstruct the held-out calibration and refit via the full dense
    # covariance of Equation 5. The two priors share the same uncertainty.
    region = int(rows[0]["source_id"]) >> 59
    fields = [r for r in read("B_coverage") if r["offset_uas"] and r["band"] == "3-4"]
    train = np.array([float(r["offset_uas"]) for r in fields if int(r["region"]) != region])
    assert len(fields) == 188 and len(train) == 173
    m = np.median(train)
    w = 1.4826 * np.median(abs(train - m))
    near(m, -95.51955223)
    near(w, 127.41166516)
    D = d @ d
    loss = (D * w**2) / (1 + D * w**2) * c**2
    near(loss, .53940192)
    print(f"D    Tau Ceti held-out median {m:.2f} and width {w:.2f} microarcseconds")
    H = np.column_stack((sky, col("projected_uas")))
    for label, center, width, expected in (
        ("exact subtraction", m, 0., .56202547),
        ("median prior", m, w, .73634136),
        ("zero prior", 0., w, .78009576),
    ):
        # Every element gains width squared since one offset affects all epochs.
        cov = np.diag(col("sigma_uas")**2) + width**2 * np.ones((len(rows), len(rows)))
        L = np.linalg.cholesky(cov)
        fit = np.linalg.solve(L, H)
        y = np.linalg.solve(L, col("mean_uas") - center)
        s = np.linalg.lstsq(fit, y, rcond=None)[0][-1]
        near(s, expected)
        signal = remove(fit[:, :5], fit[:, 5])
        near(1 - (signal @ signal)/(r @ r), loss if width else 0)
        print(f"     {label}, scale {s:.3f}")

    # Independent, phase-free circular RV floor at each published period.
    epochs = read("E_series")
    for fit in read("E_fits"):
        if fit["model"] != "intercept":
            continue
        obs = [r for r in epochs if r["block"] == "V" and r["target"] == fit["target"]
               and r["model"] == "intercept"]
        times = np.array([float(r["t"]) for r in obs])
        rv = np.array([float(r["observed"]) for r in obs])
        phase = 2 * np.pi * times / float(fit["period_day"])
        F = np.column_stack([np.cos(phase), np.sin(phase)])
        F -= F.mean(axis=0)
        floor = float(fit["nominal_K_ms"]) * np.linalg.svd(F, compute_uv=False)[-1]/np.sqrt(len(rv))
        measured = np.std(rv)
        near(floor, fit["phase_floor_ms"])
        near(measured, fit["measured_rms_ms"])
        print(f"E    {fit['target']}, minimum predicted rms {floor:.2f}, measured {measured:.2f} m/s")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable all checks.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--projection", action="store_true", help="also fit Tau Ceti with NumPy")
    args = parser.parse_args()
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        expected, name = line.split("  ", 1)
        if Path(name).name != name or sha256((HERE / name).read_bytes()).hexdigest() != expected:
            raise ValueError("Checksum mismatch for " + name)
    geom = coverage()
    selection(geom)
    recovery()
    joint()
    if args.projection:
        projection()
    print("All checks passed.")


if __name__ == "__main__":
    main()
