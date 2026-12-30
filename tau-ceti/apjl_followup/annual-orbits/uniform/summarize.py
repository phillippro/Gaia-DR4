"""Summaries of the same stars for every primary comparison.

Uncertainties are pointwise. Bootstrap the field median by source and show
the range obtained on dropping a sky region. Use exact binomial intervals
only as a guide to the precision of a sign fraction under independent signs.
"""
import argparse
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import beta

from select_stars import DATA, OUT, LABELS, DEFS, TYPES, read, index, save, dump

BOOT = 10000
SEED = 29122026


def col(rows, key):
    return np.array([float(r[key]) for r in rows])


def typical(x):
    return float(np.median(x)) if len(x) else None


def med(rows, key):
    return typical(col(rows, key))


def boot(y, rng, n=BOOT):
    # A bootstrap replicate resamples stars. No visit counts enter here.
    z = np.empty(n)
    for start in range(0, n, 200):
        part = z[start : start + 200]
        part[:] = np.median(rng.choice(y, size=(len(part), len(y))), axis=1)
    return np.quantile(z, [0.025, 0.975]).tolist()


def cp(k, n):
    assert 0 <= k <= n
    return (
        float(beta.ppf(0.025, k, n - k + 1)) if k else 0.0,
        float(beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    )


def field_stats(rows, rng):
    y = col(rows, "offset")
    region = col(rows, "region").astype(int)
    assert len(set(region)) > 1 and np.isfinite(y).all()
    other = {i: np.median(y[region != i]) for i in np.unique(region)}
    pred = np.array([other[i] for i in region])
    err = np.abs(y - pred)
    gain = np.abs(y) - err
    saved = [
        dict(
            source_id=r["source_id"],
            band=r["band"],
            region=int(i),
            measured=a,
            heldout_prediction=b,
            gain=c,
        )
        for r, i, a, b, c in zip(rows, region, y, pred, gain)
    ]
    lo, hi = boot(y, rng)
    d = col(rows, "contrast")
    good = d[np.isfinite(d)]
    flo, fhi = boot(good, rng)
    out = dict(
        n=len(y),
        negative=int((y < 0).sum()),
        median=typical(y),
        low=lo,
        high=hi,
        q25=float(np.percentile(y, 25)),
        q75=float(np.percentile(y, 75)),
        contrast=typical(good),
        contrast_n=len(good),
        contrast_low=flo,
        contrast_high=fhi,
        regions=len(other),
        omit_region_min=float(min(other.values())),
        omit_region_max=float(max(other.values())),
        median_absolute_raw=typical(abs(y)),
        median_absolute_prediction=typical(err),
        paired_gain=typical(gain),
        improved=int((gain > 0).sum()),
        median_equal=med(rows, "equal_offset"),
        median_rho50=med(rows, "rho50_offset"),
        median_ccd=med(rows, "b_ccd"),
        max_visit_ccd=float(max(abs(y - col(rows, "b_ccd")))),
    )
    for z in ["visits", "ccd", "saturated", "gate4", "close_pairs"]:
        out[z] = int(sum(int(r[z]) for r in rows))
    return out, saved


def orbital_stats(rows):
    cos = col(rows, "C")
    assert len(rows) and np.all(abs(cos) <= 1 + 1e-10) and np.all(cos != 0)
    n = len(rows)
    k = int((cos > 0).sum())
    lo, hi = cp(k, n)
    reg = col(rows, "region").astype(int)
    fracs = [(cos[reg != j] > 0).mean() for j in np.unique(reg) if (reg != j).any()]
    s = col(rows, "delta_s")
    change = np.abs(s)
    val = dict(
        n=n,
        positive=k,
        p=k / n,
        low=lo,
        high=hi,
        C=typical(cos),
        abs_C=typical(abs(cos)),
        power=typical(cos * cos),
        delta_s=typical(s),
        abs_delta_s=typical(change),
        percent=100 * typical(change),
        weakened=int((s < 0).sum()),
        opposite_after=int((col(rows, "scale") + s < 0).sum()),
        over_half=int((change > 0.5).sum()),
        scale=med(rows, "scale"),
        s_corrected=typical(col(rows, "scale") + s),
        free_scale=med(rows, "free_scale"),
        abs_equivalent=typical(abs(col(rows, "equivalent"))),
        regions=len(set(reg)),
        omit_region_low=float(min(fracs)) if fracs else None,
        omit_region_high=float(max(fracs)) if fracs else None,
        q=med(rows, "q"),
        q_below_5=int((col(rows, "q") < 5).sum()),
        visits=int(col(rows, "visits").sum()),
        ccd=int(col(rows, "ccd").sum()),
    )
    for trial in ("equal", "rho50"):
        alt = col(rows, trial + "_C")
        val[trial + "_pos"] = int(sum(alt > 0))
        val[trial + "_flips"] = int(sum(cos * alt < 0))
        val[trial + "_median"] = typical(alt)
        val[trial + "_percent"] = 100 * typical(abs(col(rows, trial + "_delta_s")))
    return val


def matching(x, key, val):
    return [r for r in x if r[key] == val]


def summarise(path, cov, preview=False):
    roster = index(OUT / "roster.tsv")
    fields = list(read(path / "field.tsv"))
    orbits = list(read(path / "orbits.tsv"))
    assert len(set(x["source_id"] for x in fields + orbits)) == len(fields) + len(orbits)
    assert set(x["source_id"] for x in fields + orbits) == {
        s for s, r in cov.items() if r["status"] == "ok"
    }
    if not preview:
        assert set(roster) == set(cov) and all(int(r["count_delta"]) == 0 for r in cov.values())
    rng = np.random.default_rng(SEED)
    ftable = {}
    predictions = []
    for band in LABELS:
        rows = matching(fields, "band", band)
        if not rows:
            continue
        fitted, p = field_stats(rows, rng)
        predictions.extend(p)
        ftable[band] = dict(band=band, **fitted)
    save(path / "fields_by_G.tsv", list(ftable.values()))
    save(path / "field_predictions.tsv", predictions)
    shifts = []
    for r in orbits:
        a = ftable[r["band"]]
        changes = {
            tag + "delta_s": a[key] * float(r[tag + "slope"])
            for tag, key in [
                ("", "median"),
                ("equal_", "median_equal"),
                ("rho50_", "median_rho50"),
            ]
        }
        r.update(changes)
        r["new_packet"] = int(cov[r["source_id"]]["packet"].startswith("new/"))
        shifts.append(
            dict(
                source_id=r["source_id"],
                band=r["band"],
                interval=r["interval"],
                run=r["run"],
                b_reference=a["median"],
                base_scale=r["scale"],
                **changes,
                corrected_scale=float(r["scale"]) + r["delta_s"]
            )
        )
    save(path / "changes.tsv", shifts)
    cells = []
    flow = []
    extra = []
    for run in TYPES:
        for band in LABELS:
            for interval in DEFS:
                row = dict(run=run, band=band, interval=interval)
                fitted = [r for r in cov.values() if all(r[k] == v for k, v in row.items())]
                if not fitted:
                    continue
                n = Counter(r["status"] for r in fitted)
                assert sum(n.values()) == n["ok"] + n["visits"] + n["groups"] + n["rank"]
                flow.append(
                    dict(
                        **row,
                        drawn=len(fitted),
                        under20=n["visits"],
                        under10=n["groups"],
                        rank=n["rank"],
                        used=n["ok"]
                    )
                )
                if run == "reference":
                    continue
                keep = [r for r in orbits if all(r[k] == v for k, v in row.items())]
                assert len(keep) == n["ok"]
                if keep:
                    cells.append(dict(**row, **orbital_stats(keep)))
    save(path / "flow.tsv", flow)
    save(path / "orbits_by_G.tsv", cells)

    # All secondary cuts below are descriptive checks, never selection rules.
    for run in TYPES[1:]:
        ours = matching(orbits, "run", run)
        for band in LABELS + ["<4", "6+", "all"]:
            if band == "<4":
                x = [v for v in ours if float(v["G"]) < 4]
            elif band == "6+":
                x = [v for v in ours if float(v["G"]) >= 6]
            elif band == "all":
                x = ours
            else:
                x = matching(ours, "band", band)
            if not x:
                continue
            center = matching(x, "interval", "year")
            flank = [v for v in x if v["interval"] != "year"]

            def add(sample, rows):
                if rows:
                    extra.append(dict(run=run, band=band, sample=sample, **orbital_stats(rows)))

            for interval in DEFS[1:]:
                add(interval, matching(x, "interval", interval))
            add("both_neighbors", flank)
            fine = [r for r in center if 350 <= float(r["period"]) < 380]
            add("350_380", fine)
            add("other_central", [r for r in center if not 350 <= float(r["period"]) < 380])
            for label, sample in [("year", center), ("350_380", fine)]:
                for k, test in [
                    ("qlo", lambda r: float(r["q"]) < 5),
                    ("qhi", lambda r: float(r["q"]) >= 5),
                    ("new_packet", lambda r: r["new_packet"]),
                    ("archived_packet", lambda r: not r["new_packet"]),
                    ("no_close_pair", lambda r: int(r["close_pairs"]) == 0),
                ]:
                    add(label + "_" + k, [r for r in sample if test(r)])
            if band == "<4":
                add("year_old_limit", [r for r in center if float(r["G"]) < 3.81])
                add("year_restored", [r for r in center if float(r["G"]) >= 3.81])
    save(path / "sensitivity.tsv", extra)
    totals = {}
    for run, src in [
        ("field", fields),
        ("orbit", orbits),
        ("bright_field", [r for r in fields if float(r["G"]) < 4]),
        ("main", matching(orbits, "run", "main")),
        ("supp", matching(orbits, "run", "supp")),
    ]:
        totals[run] = dict(
            n=len(src),
            **{
                k: int(col(src, k).sum())
                for k in ("visits", "ccd", "saturated", "gate4", "close_pairs")
            }
        )
    totals["ledger"] = dict(
        drawn=len(cov),
        status=dict(Counter(r["status"] for r in cov.values())),
        accepted=sum(int(r["accepted"]) for r in cov.values()),
        before_visit_cut=sum(int(r["accepted"]) for r in cov.values() if r["status"] == "ok"),
        amended=sum(r.get("roster_ccd", r["nominal"]) != r["nominal"] for r in cov.values()),
        new_packets=sum(r["packet"].startswith("new/") for r in cov.values()),
        new_used=sum(r["packet"].startswith("new/") and r["status"] == "ok" for r in cov.values()),
    )
    if "annual" in orbits[0]:
        totals["geometry"] = {
            k: np.quantile(col(orbits, k), [0.1, 0.5, 0.9]).tolist() for k in ("annual", "at385")
        }
    totals["max_identity_error"] = float(max(col(orbits, "identity_error")))
    dump(path / "totals.json", totals)
    print("Field, orbit", len(fields), len(orbits), "drawn", len(cov))
    for r in ftable.values():
        print(
            r["band"],
            r["n"],
            *[
                round(r[k], 2)
                for k in [
                    "median",
                    "low",
                    "high",
                    "contrast",
                    "median_absolute_raw",
                    "median_absolute_prediction",
                ]
            ]
        )
    for r in extra:
        if r["sample"] == "year" and r["band"] != "all":
            print(
                r["run"],
                r["band"],
                "signs",
                r["positive"],
                r["n"],
                "C",
                round(r["C"], 3),
                "change (%)",
                round(r["percent"], 3),
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", type=Path)
    parser.add_argument("--cache", type=Path)
    o = parser.parse_args()
    if o.preview:
        assert o.cache and o.preview.resolve() != OUT.resolve()
        summarise(o.preview, index(o.cache / "interim.tsv"), True)
    else:
        summarise(OUT, index(OUT / "coverage.tsv"))
