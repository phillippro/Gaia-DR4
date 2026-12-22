"""Re-fit the same 197 targets without catalogue information. No network calls."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

import astrometry as astro
import validate_astrometry as bench


def refit(table):
    sid = str(table["source_id"][0].as_py())
    row = {"source_id": sid}
    for key, opts in (("wide", {"pmax": 5000}), ("plain", {"method": "none"})):
        try:
            d = astro.run(table, **opts)
            k = d["orbit"]
            if not k:
                row[key + "_status"] = "no_fit"
                continue
            row[key + "_status"] = "ok"
            for name in (
                "period_d",
                "ecc",
                "a_mas",
                "i_deg",
                "edge",
                "wrms",
                "delta_bic",
            ):
                row[key + "_" + name] = k[name]
        except astro.FitError:
            row[key + "_status"] = "invalid"
    return row


def batch(table, workers, dest):
    ids = table["source_id"].to_numpy()
    cases = (table.take(np.flatnonzero(ids == i)) for i in np.unique(ids))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = []
        for i, row in enumerate(pool.map(refit, cases), 1):
            if i % 20 == 0:
                print(i, flush=True)
            rows.append(row)
    with dest.open("x", newline="") as stream:
        w = csv.DictWriter(
            stream, fieldnames=list(dict.fromkeys(x for r in rows for x in r))
        )
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--root", type=Path)
    g.add_argument("--epochs", type=Path)
    p.add_argument("--workers", type=int, default=2, choices=range(1, 9))
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if args.out.exists():
        p.error("Choose a new output file")
    t = (
        bench.indexed_sample(args.root.resolve())
        if args.root
        else pq.read_table(args.epochs, columns=astro.COLS)
    )
    batch(t, args.workers, args.out)
