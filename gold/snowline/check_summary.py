"""Independently check the principal results from small tab-separated tables.

Python standard library only. This checks arithmetic and identifiers on
the delivered results. To rebuild the tables use the study instructions.
"""
from collections import Counter, defaultdict
import csv
from itertools import combinations
import math
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
SURVEY = ROOT / "selection" / "results"
MIX = ROOT / "selection" / "mass_mix" / "results"
ORBITS = ROOT / "outer_orbits" / "inventory" / "results"
BINS = ("low", "mid", "high")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path, name, **matches):
    with (path / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        return [
            row
            for row in csv.DictReader(f, delimiter="\t")
            if all(row[k] == str(v) for k, v in matches.items())
        ]


def find_peak(days, width):
    """Direct Gaussian sum on log10 period, then refine its global maximum."""
    x = [math.log10(t) for t in days]

    def density(t):
        return sum(math.exp(-0.5 * ((a - t) / width) ** 2) for a in x)

    grid = range(math.floor(100 * min(x)), math.ceil(100 * max(x)) + 1)
    best = max(grid, key=lambda j: density(j / 100))
    left, right = (best - 1) / 100, (best + 1) / 100
    for _ in range(36):
        a, b = (2 * left + right) / 3, (left + 2 * right) / 3
        if density(a) < density(b):
            left = a
        else:
            right = b
    return 10 ** ((left + right) / 2)


def census():
    sky = read(SURVEY, "volume_parent_sky")
    require({int(r["sky"]) for r in sky} == set(range(12)) and len(sky) == 12, "Sky coverage")
    n = sum(int(r["eligible"]) for r in sky)
    pairs = read(SURVEY, "volume_nss_pairs")
    oo = {int(r["source_id"]) for r in pairs if r["selected"] == "True"}
    nss = {int(r["source_id"]) for r in pairs if r["nss_selected"] == "True"}
    oo_rows = read(SURVEY, "volume_detections")
    require(
        len(oo_rows) == len(oo) and {int(r["source_id"]) for r in oo_rows} == oo,
        "OpenOrbit source IDs",
    )
    require(len(oo | nss) == len(pairs), "Source union")
    counts = (len(oo & nss), len(oo - nss), len(nss - oo), n - len(pairs))
    require(counts == (412, 36, 425, 338512), "Catalogue overlap")
    print(f"Survey of {n:,} stars. Both, OpenOrbit alone, NSS alone and neither", counts)

    groups = {name: defaultdict(list) for name in ("OpenOrbit", "Gaia NSS")}
    for r in pairs:
        host = float(r["host_msun"])
        group = BINS[int(host >= 0.8) + int(host >= 1.0)]
        require(0.6 <= host <= 1.4 and group == r["group"], "Host cut")
        for name, flag, mass, period in [
            ("OpenOrbit", "selected", "mass_mj", "days"),
            ("Gaia NSS", "nss_selected", "nss_mj", "nss_period"),
        ]:
            if r[flag] == "True":
                require(5 <= float(r[mass]) < 20, "Fitted mass cut")
                groups[name][group].append(float(r[period]))
    for name, table, case in [
        ("OpenOrbit", "volume_scaling", "primary"),
        ("Gaia NSS", "volume_nss_scaling", "sig5"),
    ]:
        (ref,) = read(SURVEY, table, case=case)
        for width in (0.04, 0.075, 0.10):
            peaks = [find_peak(groups[name][g], 1.5 * width) for g in BINS]
            ratio = peaks[-1] / peaks[0]
            if width == 0.075:
                # The primary tables round log periods to a 0.005 dex grid before convolution.
                for g, v in zip(BINS, peaks):
                    require(len(groups[name][g]) == int(ref["n_" + g]), "Group count")
                    require(abs(math.log10(v / float(ref["mode_" + g]))) < 0.005, "Peak location")
                require(abs(ratio - float(ref["ratio"])) < 0.01, "Period ratio")
            print(
                f"{name}, radial width {width:.3f} dex, modes in days",
                *(round(t, 1) for t in peaks),
                f"  high / low {ratio:.3f}",
            )
    return oo_rows


def central(rows):
    pools = defaultdict(list)

    def block(r):
        d = 1000 / float(r["parallax"])
        return (float(r["mass_mj"]) >= 10, d >= 100, d >= 200)

    for r in rows:
        pools[block(r)].append(float(r["days"]))
    observed = Counter()
    expected = Counter()
    for r in rows:
        host, mj = float(r["host_msun"]), float(r["mass_mj"])

        def inside(period):
            au = ((period / 365.25) ** 2 * (host + mj / 1047.35)) ** (1 / 3)
            return -0.075 <= math.log10(au / (2.7 * host)) < 0.075

        hit = inside(float(r["days"]))
        require(hit == (r["fit_band"] == "centre"), "Radial band")
        expectation = mean(inside(p) for p in pools[block(r)])
        for key in (r["group"], "all"):
            observed[key] += hit
            expected[key] += expectation
    for group in (*BINS, "all"):
        (ref,) = read(SURVEY, "local_shuffle", case="survey", group=group, width=0.075)
        require(int(ref["central"]) == observed[group], "Band counts")
        require(abs(expected[group] - float(ref["expected"])) < 1.0e-6, "Exact shuffle expectation")
        print(f"{group}   central {observed[group]}   expected {expected[group]:.2f}")


def sky_partitions():
    masks = {1 + sum(1 << i for i in q) for q in combinations(range(1, 12), 5)}
    splits = read(MIX, "sky_splits")
    require(len(splits) == 4 * len(masks) == 1848, "Split count")
    for noise in ("synthetic", "residual"):
        for weight in ("design", "regional"):
            z = [r for r in splits if (r["noise"], r["weight"]) == (noise, weight)]
            require({int(r["split"]) for r in z} == masks, "Missing sky partitions")
            for r in z:
                a = float(r["total"])
                for keys in (BINS, ("counts", "conditional")):
                    require(abs(sum(float(r[k]) for k in keys) - a) < 1.0e-7, "Score decomposition")
            # The released scores treat differences within 1e-8 as a numerical tie.
            pos = sum(float(r["total"]) > 1.0e-8 for r in z)
            (ref,) = read(
                MIX,
                "sky_summary",
                noise=noise,
                weight=weight,
                scheme="halves",
                centre="fixed",
                quantity="total",
            )
            require(abs(float(ref["positive"]) - pos / len(z)) < 1.0e-9, "Prediction frequency")
            print(f"{noise}, {weight}   improvement in {pos} / {len(z)} sky partitions")


def wide():
    z = read(ORBITS, "priorities", years=5, noise=6)
    require(len({r["hd"] for r in z}) == len(z) == 10, "Follow-up list")
    for r in z:
        start, end = float(r["start"]), float(r["after"])
        require(abs(start - end - float(r["absolute"])) < 1.0e-8, "Absolute precision change")
        require(abs(1 - end / start - float(r["gain"])) < 1.0e-8, "Fractional precision change")
    for key in ("absolute", "gain"):
        best = max(z, key=lambda r: float(r[key]))
        require(int(best["rank_" + key]) == 1, "Rank")
        print(f"Reference {key} leader at 6 m/s and five years   HD {best['hd']}")
    for r in read(ORBITS, "migration", omit=0):
        e = float(r["both_inner_mean"]) - float(r["both_outer_mean"])
        (ref,) = read(ORBITS, "host_contrast", scale="reference", rule=r["rule"])
        require(abs(float(r["mean_diff"]) - e) < 1.0e-8, "Eccentricity contrast")
        require(abs(float(ref["mean_diff"]) - e) < 0.003, "Integrated membership check")
        print(f"Conditional eccentricity contrast   {r['rule']}   {e:.3f}")


if __name__ == "__main__":
    central(census())
    sky_partitions()
    wide()
    print("Summary checks passed.")
