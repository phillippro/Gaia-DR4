"""Hold the interval in true period fixed when comparing recovery by host mass.

All statistics use the original measured schedules and trials. Trial counts are
shown alongside log-area and, for the survey, parent-population weighted rates.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import GROUPS, INPUT, P0, OUTPUT, checked, require, write
from model import PERIOD_EDGES
from native import MJ
from volume import VOLUME
from volume_power import trials


def series(case):
    if case == "survey":
        paths = [VOLUME / ("sky_" + part + "_epochs.parquet") for part in ("a", "b")]
        x = trials()
        x["cell"] = x.stratum
    else:
        paths = [INPUT / "dr4" / "target_epochs.parquet"]
        a = checked("target")
        x = a[a.injected].copy()
        x["cell"] = 0
    # Estimate a time span for each star exactly once over its input transits.
    times = pd.concat(
        [pd.read_parquet(p, columns=["t", "source_id"]) for p in paths], ignore_index=True
    )
    require(times.source_id.dtype.kind in "iu", "Integer Gaia IDs required")
    table = times.groupby("source_id").t.agg(["min", "max", "count"])
    span = 365.25 * (table["max"] - table["min"])
    x = x[x.true_mj.ge(5.0) & x.true_mj.lt(20.0)].copy()
    require(
        x.source_id.dtype.kind in "iu"
        and set(table.index) == set(x.source_id).intersection(table.index),
        "Schedule lookup failed",
    )
    x["duration"] = x.source_id.map(span).fillna(0.0)
    x["visits"] = x.source_id.map(table["count"]).fillna(0).astype(int)
    h = x.drop_duplicates("star")
    require(
        h.source_id.is_unique and h.visits.sum() == len(times) and (h.duration < 2100.0).all(),
        "Incomplete time measurements",
    )
    if case == "survey":
        require(len(h) == 1536 and h.visits.eq(0).sum() == 48, "Unexpected missing series")
    else:
        require(len(h) == 461 and h.visits.min() >= 13, "Unexpected target series")
    return x


def windows(q):
    p = q.true_days.to_numpy()
    m = q.host_msun.to_numpy()
    total = m + q.true_mj.to_numpy() / MJ
    for model, reference in [
        ("linear", P0 * np.sqrt(m ** 3 / total)),
        ("days1400", 1400.0),
        ("days1620", P0),
        ("au2p7", P0 / np.sqrt(total)),
    ]:
        u = np.log10(p / reference) / 1.5
        for name, lo, hi in [("centre", -0.075, 0.075), ("outer", 0.075, 0.225)]:
            mask = (u >= lo) & (u < hi)
            if model == "linear":
                require(
                    np.array_equal(mask, q.true_band.eq(name)), "Inconsistent Kepler transformation"
                )
            yield model, name, mask
    edges = np.r_[100.0, PERIOD_EDGES, 8000.0]
    for lo, hi in zip(edges[:-1], edges[1:]):
        yield "days", f"{lo:.0f}-{hi:.0f}", (p >= lo) & (p < hi)


def rates(q, head, rep, seed):
    z = q.drop_duplicates("star").sort_values("star")
    i = pd.Index(z.star).get_indexer(q.star)
    rng = np.random.default_rng(seed)
    weights = np.empty((rep + 1, len(z)))
    weights[0] = 1.0
    for k in z.cell.unique():
        s = z.cell.eq(k).to_numpy()
        n = s.sum()
        weights[1:, s] = rng.multinomial(n, np.full(n, 1.0 / n), size=rep)
    area = q.area.to_numpy()
    full = q.duration.ge(q.true_days).to_numpy()
    selected = q.selected.to_numpy()
    accurate = selected & q.err.le(0.05).to_numpy()
    total = np.ones(len(q))
    features = []
    records = []
    for model, band, m in windows(q):
        require(m.any(), "No simulations in time interval")
        info = dict(
            **head,
            model=model,
            band=band,
            stars=np.unique(i[m]).size,
            trials=m.sum(),
            covered=full[m].sum(),
            selected=selected[m].sum(),
            accurate=accurate[m].sum(),
            replicates=rep,
        )
        records.append(info)
        features.extend(
            np.bincount(i[m], weights=(area * metric)[m], minlength=len(z))
            for metric in (total, full, selected, accurate)
        )
    sums = (weights @ np.array(features).T).reshape(rep + 1, len(records), 4)
    require(sums[:, :, 0].min() > 0, "No supported draws for a bootstrap interval")
    values = sums[:, :, 1:] / sums[:, :, [0]]
    idx = {}
    for j, item in enumerate(records):
        idx[item["model"], item["band"]] = j
        for name, x in zip(("coverage", "selection", "accurate"), values[:, j, :].T):
            item["p_" + name] = x[0]
            item[name + "_lo"], item[name + "_hi"] = np.quantile(x[1:], [0.025, 0.975])
    comparisons = []
    for model in ("days1400", "days1620", "au2p7"):
        for band in ("centre", "outer"):
            v = values[:, idx[model, band]] - values[:, idx["linear", band]]
            row = dict(**head, alternative=model, band=band, replicates=rep)
            for name, x in zip(("coverage", "selection", "accurate"), v.T):
                row["delta_" + name] = x[0]
                row[name + "_lo"], row[name + "_hi"] = np.quantile(x[1:], [0.025, 0.975])
            comparisons.append(row)
    return records, comparisons


def run(out, rep):
    sums, windows_all, comparisons = [], [], []
    for case in ("target", "survey"):
        data = series(case)
        for g, group in enumerate(GROUPS):
            for j, name in enumerate(("all", "near", "far") if case == "survey" else ("all",)):
                q = data[data.group.eq(group)]
                if name != "all":
                    q = q[q.near.eq(name == "near")]
                h = q.drop_duplicates("star")
                span = h.duration[h.visits >= 13]
                key = dict(case=case, group=group, distance=name)
                sums.append(
                    dict(
                        **key,
                        stars=len(h),
                        sufficient=len(span),
                        median_visits=h.visits.median(),
                        days10=span.quantile(0.1),
                        days50=span.median(),
                        days90=span.quantile(0.9),
                    )
                )
                for noise in ("synthetic", "residual"):
                    h = q[q.noise.eq(noise)]
                    rows, diffs = rates(
                        h, dict(**key, noise=noise), rep, [261224019, len(data), g, j]
                    )
                    windows_all.extend(rows)
                    comparisons.extend(diffs)
                print(
                    case,
                    group,
                    name,
                    "schedules",
                    len(h.star.unique()),
                    "median days",
                    round(span.median(), 1),
                    flush=True,
                )
    write(sums, "schedule_duration", out)
    write(windows_all, "time_window", out)
    write(comparisons, "time_window_difference", out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rep", type=int, default=4096)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    args = parser.parse_args()
    run(args.out, args.rep)
