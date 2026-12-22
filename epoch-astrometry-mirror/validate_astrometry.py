"""Repeat the DR4 801032 checks using a local indexed tile, without network access."""

import argparse
import csv
import json
import os
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

import astrometry as astro
import dr4_mirror as mirror

TILE = "801032"
HERE = Path(__file__).resolve().parent


def indexed_sample(root):
    with closing(mirror.db_read(mirror.dbpath(root, TILE))) as db:
        ids = set()
        for path, sig in db.execute(
            "SELECT path,sig FROM files WHERE rel LIKE 'GaiaSource/%'"
        ):
            assert mirror.stamp(Path(path)) == sig
            with pq.ParquetFile(path) as pf:
                table = pf.read(columns=["source_id", "astrometry_origin"])
                ids.update(
                    i
                    for i, k in zip(
                        table["source_id"].to_pylist(),
                        table["astrometry_origin"].to_pylist(),
                    )
                    if k == "nss_two_body_orbit"
                )
    if not ids:
        raise ValueError("No NSS sources")
    return mirror.lookup(root, sorted(ids), columns=astro.COLS)


def summarize(job):
    label, table = job
    sid = str(table["source_id"][0].as_py())
    item = dict(sample=label, source_id=sid, transits=len(table))
    try:
        r = astro.run(table)
    except astro.FitError as exc:
        item["status"] = str(exc)
        return item
    item.update(
        status="orbit" if r["orbit"] else "partial",
        n=r["n"],
        down=r["down"],
        wrms_5p=r["wrms"],
        parallax_5p=r["five"][2],
        pmra_5p=r["five"][3],
        pmdec_5p=r["five"][4],
        span_d=r["span_d"],
    )
    if r["orbit"]:
        orb = r["orbit"]
        item.update(
            {
                k: orb[k]
                for k in (
                    "period_d",
                    "ecc",
                    "a_mas",
                    "i_deg",
                    "cycles",
                    "delta_bic",
                    "edge",
                )
            }
        )
        item["wrms_orbit"] = orb["wrms"]
        item["projected_peak_d"] = r["projected_peaks"][0]["period_d"]
    return item


def jobs(nss):
    for label, table in [
        ("nss_two_body_orbit", nss),
        (
            "pilot",
            pq.read_table(
                HERE / "pilot_801032/sample_epoch_astrometry.parquet",
                columns=astro.COLS,
            ),
        ),
    ]:
        ids = table["source_id"].to_numpy()
        for sid in np.unique(ids):
            yield label, table.take(np.flatnonzero(ids == sid))


def validate(nss, workers, path):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = []
        for i, r in enumerate(pool.map(summarize, jobs(nss))):
            rows.append(r)
            if (i + 1) % 20 == 0:
                print(i + 1, flush=True)
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(
            out, fieldnames=list(dict.fromkeys(k for r in rows for k in r))
        )
        writer.writeheader()
        writer.writerows(rows)
    for label in ("nss_two_body_orbit", "pilot"):
        rr = [r for r in rows if r["sample"] == label]
        oo = [r for r in rr if r["status"] == "orbit"]
        print(
            json.dumps(
                dict(
                    sample=label,
                    n=len(rr),
                    orbits=len(oo),
                    delta_bic_gt10=sum(r["delta_bic"] > 10 for r in oo),
                    at_boundary=sum(r["edge"] for r in oo),
                    less_than_two_cycles=sum(r["cycles"] < 2 for r in oo),
                    median_wrms_ratio=float(
                        np.median([r["wrms_orbit"] / r["wrms_5p"] for r in oo])
                    )
                    if oo
                    else None,
                )
            )
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=os.getenv("ROOT"), type=Path)
    p.add_argument("--workers", default=2, choices=range(1, 9), type=int)
    p.add_argument("--out", default=Path("validation_local.csv"), type=Path)
    args = p.parse_args()
    if not args.root or args.out.exists():
        p.error("Specify an indexed --root and a new --out path")
    validate(indexed_sample(args.root.expanduser().resolve()), args.workers, args.out)
