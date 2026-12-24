"""When should we refrain from applying a second shift?

Use the epoch_astrometry multipeak flag. The southern ten suggested this
rule. Their data are never used to adjust the rule in the northern sample.
For each sample separately, include all stars in the eligibility accounting.
"""
from collections import defaultdict
import numpy as np
from gaia_fit import rms
from observations import OUT, FILES, INPUT, TARGET, read, b, csv_rows, archived_records
from predict import design
from scan_bias import split
from pair_transfer import projected


def flags(prefix):
    pairs = {}
    for name, rec in FILES.items():
        if name.startswith(prefix + "pair_") and name.endswith("_astrometry.zip"):
            for r in archived_records(INPUT / name, rec["source_ids"]):
                key = r["source_id"], r["transit_id"]
                if key in pairs:
                    raise ValueError("duplicate source and transit")
                pairs[key] = r
    if not prefix:
        for r in csv_rows(INPUT / "astrometry.csv"):
            pairs[TARGET, r["transit_id"]] = r
    return pairs


def annotate(rows, cat, label, rank):
    result = []
    for r in rows:
        a = cat[r["primary_id"], r["transit_id"]]
        if not all(a[k] in ("true", "false") for k in ("multipeak", "blended")):
            raise ValueError("unavailable peak flag")
        result.append(
            dict(
                sample=label,
                rank=rank,
                primary_id=r["primary_id"],
                transit_id=r["transit_id"],
                multipeak=int(a["multipeak"] == "true"),
                blended=int(a["blended"] == "true"),
            )
        )
    return result


def compute(rows, fl, pair):
    """The only input to the rule is the flag belonging to that transit."""
    d = {
        k: np.array([float(r[k]) for r in rows])
        for k in rows[0]
        if k not in ("primary_id", "transit_id")
    }
    np.testing.assert_array_equal([r["transit_id"] for r in rows], [f["transit_id"] for f in fl])
    g = d["group"]
    m = np.array([int(f["multipeak"]) for f in fl], dtype=bool)
    blend = np.array([int(f["blended"]) for f in fl], dtype=bool)
    x = design(d)
    val = {k: float(pair[k]) for k in ("east_mas", "north_mas", "east_rate", "north_rate")}
    u = projected(val, d["t"], d["h"])[0] / 200.0
    z = np.c_[x[:, :8], u ** 3, u ** 5]
    raw = d["gaia"]
    corr = d["empirical"]
    flag = np.where(m, raw, corr)
    Y = np.column_stack([raw, corr, flag])
    e = np.empty_like(Y)
    e_sep = np.empty_like(raw)
    lev = np.empty_like(raw)
    for train, test in split(d, "group"):
        pin = np.linalg.pinv(x[train])
        hat = x[test] @ pin
        e[test] = Y[test] - hat @ Y[train]
        e_sep[test] = raw[test] - z[test] @ np.linalg.lstsq(z[train], raw[train], rcond=None)[0]
        lev[test] = np.sqrt(1 + (hat ** 2).sum(axis=1))
    r = Y - x @ np.linalg.lstsq(x, Y, rcond=None)[0]
    group_type = "multiple" if all(m) else "single" if not m.any() else "mixed"
    out = dict(
        sample=fl[0]["sample"],
        rank=fl[0]["rank"],
        primary_id=fl[0]["primary_id"],
        stratum=group_type,
        transits=len(m),
        groups=int(max(g)),
        multi=int(m.sum()),
        blended=int(sum(blend)),
        shared_single=int(sum(blend & ~m)),
        fraction_multi=np.mean(m),
        released=rms(e[:, 0]),
        images=rms(e[:, 1]),
        flag_rule=rms(e[:, 2]),
        separation=rms(e_sep),
        images_over_released=rms(e[:, 1]) / rms(e[:, 0]),
        flag_over_released=rms(e[:, 2]) / rms(e[:, 0]),
        flag_over_images=rms(e[:, 2]) / rms(e[:, 1]),
        flag_over_sep=rms(e[:, 2]) / rms(e_sep),
        fit_released=rms(r[:, 0]),
        fit_images=rms(r[:, 1]),
        fit_flag=rms(r[:, 2]),
        median_released=np.median(abs(e[:, 0])),
        median_images=np.median(abs(e[:, 1])),
        median_flag=np.median(abs(e[:, 2])),
        max_prediction_multiplier=max(lev),
        weighted_released=rms(e[:, 0] / lev),
        weighted_images=rms(e[:, 1] / lev),
        weighted_flag=rms(e[:, 2] / lev),
        won_images=sum(rms(e[g == k, 1]) < rms(e[g == k, 0]) for k in np.unique(g)),
        won_flag=sum(rms(e[g == k, 2]) < rms(e[g == k, 0]) for k in np.unique(g)),
    )
    # The two comparisons that are forced equal must be exactly equal.
    if all(m):
        np.testing.assert_allclose(e[:, 0], e[:, 2], atol=1.0e-10)
    if not np.any(m):
        np.testing.assert_allclose(e[:, 1], e[:, 2], atol=1.0e-10)
    # Verify that the large changes are not due only to one high-leverage group.
    # Each subset below omits one group from the scored residuals. The fits
    # themselves are fixed. The separate test in scan_bias.py refits after deletion.
    gains = [rms(e[g != k, 1]) / rms(e[g != k, 0]) for k in np.unique(g)]
    out.update(min_omit_ratio=min(gains), max_omit_ratio=max(gains))
    for j, item in enumerate(fl):
        item.update(
            held_raw=e[j, 0],
            held_corrected=e[j, 1],
            held_flag=e[j, 2],
            held_sep=e_sep[j],
            prediction_multiplier=lev[j],
        )
    return out


def process(prefix):
    label = "north" if prefix else "south"
    f = flags(prefix)
    base = read(prefix + "pair_selection.tsv")
    obs = read(prefix + "pair_transits.tsv")
    summary = read(prefix + "pair_transfer.tsv")
    if not prefix:
        base = read("pair_target.tsv") + base
        obs = read("pair_target_transits.tsv") + obs
        summary = read("pair_target.tsv") + summary
    visits = defaultdict(list)
    for r in obs:
        visits[r["primary_id"]].append(r)
    ref = {r["primary_id"]: r for r in summary}
    results = []
    annotations = []
    for j, item in enumerate(base, int(bool(prefix))):
        i = item["primary_id"]
        if i not in ref:
            continue
        rows = visits[i]
        fl = annotate(rows, f, label if i != TARGET else "HD41004", j)
        out = compute(rows, fl, item)
        for key in ("released", "images", "separation"):
            np.testing.assert_allclose(out[key], float(ref[i][key]), rtol=1e-7, atol=1e-9)
        results.append(out)
        annotations.extend(fl)
        print(
            out["sample"],
            j,
            out["stratum"],
            out["multi"],
            len(rows),
            np.round([out[k] for k in ("released", "images", "flag_rule", "separation")], 3),
            flush=True,
        )
    return results, annotations


def summarize(rows):
    out = []
    for label in ("south", "north"):
        for group in ("all", "single", "mixed", "multiple"):
            data = [
                x
                for x in rows
                if x["sample"] == label and (group == "all" or x["stratum"] == group)
            ]
            record = dict(sample=label, stratum=group, n=len(data))
            for name in (
                "images_over_released",
                "flag_over_released",
                "flag_over_images",
                "flag_over_sep",
            ):
                val = np.array([float(r[name]) for r in data])
                record["median_" + name] = np.median(val) if len(val) else ""
                record["wins_" + name] = int(sum(val < 1 - 1.0e-9))
                record["ties_" + name] = int(sum(abs(val - 1) < 1.0e-9))
                record["losses_" + name] = int(sum(val > 1 + 1.0e-9))
            out.append(record)
    return out


def run():
    rows = []
    scans = []
    for prefix in ("", "north_"):
        detail, visit = process(prefix)
        rows.extend(detail)
        scans.extend(visit)
    if len(set(r["primary_id"] for r in rows)) != len(rows):
        raise ValueError("overlapping pairs")
    b.write_table(OUT / "peak_flags.tsv", scans)
    b.write_table(OUT / "peak_results.tsv", rows)
    b.write_table(OUT / "peak_summary.tsv", summarize(rows))


if __name__ == "__main__":
    run()
