"""Paired changes in recovery, counting each field star once.

Rates are percentages. Variations from deleting one region hold all fits
and thresholds fixed. They measure sensitivity to the mix of test stars,
not full retraining uncertainty. The regional bootstrap has the same limit.
"""
from paired import METHODS, LABELS, NS, SEED, TARGET, read, save, index, OUT
import numpy as np


def combine():
    obs = list(read(TARGET / "observed.tsv"))
    rec = list(read(TARGET / "recovered.tsv"))

    def join(rr):
        d = {(v["source_id"], v["method"]): v for v in rr}
        assert len(d) == len(rr) == 1592 * 7
        return d

    first, second = join(obs), join(rec)
    field = index(OUT / "field.tsv")
    assert set(first) == set(second) == {(i, m) for i in field for m in METHODS}
    n = len(field)
    data = {}
    for name in METHODS:
        a = [first[i, name] for i in field]
        r = [second[i, name] for i in field]
        assert all(
            x["band"] == field[x["source_id"]]["band"]
            and x["region"] == field[x["source_id"]]["region"]
            for x in a
        )

        def col(key, rows=a):
            return np.array([float(x[key]) for x in rows])

        raw = {
            k: col(k)
            for k in (
                "ann",
                "flag",
                "cut05",
                "cut01",
                "cut10",
                "score",
                "D",
                "ntrain",
                "m",
                "scale",
                "peak",
            )
        }
        raw["sd"] = np.array([np.inf if v["sd"] == "free" else float(v["sd"]) for v in a])
        raw["lambda"] = 1.0 - 1.0 / (1.0 + raw["D"] * raw["sd"] ** 2)
        assert np.array_equal(raw["flag"], raw["score"] > raw["cut05"])
        assert np.array_equal(
            raw["ann"], (raw["flag"] == 1) & (raw["peak"] >= 310) & (raw["peak"] < 410)
        )
        assert ((raw["cut10"] <= raw["cut05"]) & (raw["cut05"] <= raw["cut01"])).all()
        for tag in ("01", "10"):
            raw["flag" + tag] = (raw["score"] > raw["cut" + tag]).astype(int)
        for k in r[0]:
            if k not in ("source_id", "method"):
                raw[k] = col(k, r).astype(int)
        assert all(
            np.all((raw[k] >= 0) & (raw[k] <= NS)) for k in ("short", "year", "long", "ninner")
        )
        assert np.all((raw["year01"] <= raw["year"]) & (raw["year"] <= raw["year10"]))
        assert np.array_equal(raw["year"], sum(raw["a" + str(i)] for i in range(4)))
        assert np.all((raw["inner"] <= raw["ninner"]) & (raw["inner"] <= raw["year"]))
        data[name] = raw
    for x in data.values():
        assert np.array_equal(
            x["year"] - data["free"]["year"], x["year_gain_over_free"] - x["year_loss_vs_free"]
        )
    quiet = sum(x["flag"] for x in data.values()) == 0
    reg = np.array([int(v["region"]) for v in field.values()])
    band = np.array([v["band"] for v in field.values()])
    g = np.array([float(v["G"]) for v in field.values()])
    masks = {label: band == label for label in LABELS}
    masks.update({"<4": g < 4, "5+": g >= 5, "all": np.ones(n, bool)})
    return data, quiet, reg, masks


def assess():
    data, quiet, reg, masks = combine()
    rates = []
    differences = []
    regional = []
    rng = np.random.default_rng(SEED + 1)
    reweight = rng.multinomial(12, np.ones(12) / 12, 10000)
    for label, test in masks.items():
        good = test & quiet
        for name, x in data.items():
            row = dict(group=label, method=name, n=int(sum(test)), nquiet=int(sum(good)))
            for tag in (
                "flag",
                "ann",
                "flag01",
                "flag10",
                "year_gain_over_free",
                "year_loss_vs_free",
                "ninner",
                "year",
            ):
                row["count_" + tag] = int(x[tag][test].sum())
            for tag in (
                "short",
                "year",
                "long",
                "year01",
                "year10",
                "a0",
                "a1",
                "a2",
                "a3",
                "inner",
            ):
                den = (
                    NS // 4
                    if tag.startswith("a")
                    else x["ninner"][test]
                    if tag == "inner"
                    else NS
                )
                row[tag] = float(100 * np.mean(x[tag][test] / den))
            row["year_quiet"] = float(100 * x["year"][good].mean() / NS)
            row["year_new"] = float(100 * (x["year"] * (1 - x["flag"]))[test].mean() / NS)
            for tag in ("m", "lambda", "cut05", "scale", "sd"):
                row["median_" + tag] = (
                    float(np.median(x[tag][test])) if tag != "sd" or name != "free" else "free"
                )
            rates.append(row)
            for k in range(12):
                mask = test & (reg == k)
                if not sum(mask):
                    continue
                regional.append(
                    dict(
                        group=label,
                        method=name,
                        region=k,
                        n=sum(mask),
                        flag=int(x["flag"][mask].sum()),
                        year=100 * np.mean(x["year"][mask]) / NS,
                        quiet=sum(quiet[mask]),
                    )
                )
        pairs = [(name, "free") for name in METHODS if name != "free"] + [
            ("calibrated", name) for name in METHODS if name not in ("free", "calibrated")
        ]
        for a, b in pairs:
            base = data[a]
            alt = data[b]
            delta = (base["year"] - alt["year"]) * 100 / NS
            count = np.bincount(reg[test], minlength=12)
            effect = np.bincount(reg[test], delta[test], minlength=12)
            loo = (effect.sum() - effect) / (count.sum() - count)
            boots = (reweight @ effect) / (reweight @ count)
            lo, hi = np.quantile(boots, [0.025, 0.975])

            def diff(mask, tag="year"):
                return float(100 * (base[tag] - alt[tag])[mask].mean() / NS)

            def flags(x, y):
                return int(((x["flag"] == 1) & (y["flag"] == 0) & test).sum())

            differences.append(
                dict(
                    group=label,
                    method=a,
                    reference=b,
                    delta_pp=diff(test),
                    low=lo,
                    high=hi,
                    delete_min=loo.min(),
                    delete_max=loo.max(),
                    better_regions=int((effect > 0).sum()),
                    nregions=int((count > 0).sum()),
                    better_stars=int((delta[test] > 0).sum()),
                    worse_stars=int((delta[test] < 0).sum()),
                    only_method=flags(base, alt),
                    only_reference=flags(alt, base),
                    year_quiet=diff(good),
                    year01=diff(test, "year01"),
                    year10=diff(test, "year10"),
                    short=diff(test, "short"),
                    long=diff(test, "long"),
                )
            )
    for fname, table in [("search", rates), ("contrasts", differences), ("regions", regional)]:
        save(TARGET / (fname + ".tsv"), table)
    keys = "group method count_flag count_ann short year long year_quiet year01 year10 median_cut05 median_lambda".split()
    print(*keys)
    for row in rates:
        if row["group"] in ("<4", "<3", "3-4", "4-5", "5+", "all"):
            print(*(round(row[k], 3) if isinstance(row[k], float) else row[k] for k in keys))
    for row in differences:
        if row["group"] == "<4" and row["method"] == "calibrated":
            print(
                {
                    k: round(float(v), 3) if k not in ("group", "method", "reference") else v
                    for k, v in row.items()
                }
            )


if __name__ == "__main__":
    assess()
