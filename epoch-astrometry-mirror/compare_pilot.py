"""Compare the 19 pilot targets against GaiaSource in an indexed 801032 tile."""

import argparse
import csv
from contextlib import closing
from pathlib import Path
from statistics import median

import pyarrow.parquet as pq

import dr4_mirror as mirror
from validate_astrometry import HERE, TILE


def compare(root, results, out):
    with results.open() as fh:
        records = {
            int(r["source_id"]): r for r in csv.DictReader(fh) if r["sample"] == "pilot"
        }
    if not records:
        raise ValueError("No pilot records")
    catalogue = {}
    cols = [
        "source_id",
        "phot_g_mean_mag",
        "ref_epoch",
        "astrometric_params",
        "parallax",
        "pmra",
        "pmdec",
    ]
    with closing(mirror.db_read(mirror.dbpath(root, TILE))) as db:
        mirror.load_meta(db)
        for file, sig in db.execute(
            "SELECT path,sig FROM files WHERE rel LIKE 'GaiaSource/%'"
        ):
            if mirror.stamp(Path(file)) != sig:
                raise ValueError("Stale GaiaSource index")
            with pq.ParquetFile(file) as pf:
                for batch in pf.iter_batches(columns=cols, batch_size=32768):
                    ids = batch.column(0).to_pylist()
                    for j, sid in enumerate(ids):
                        if sid in records:
                            catalogue[sid] = batch.slice(j, 1).to_pylist()[0]
    fields = ["parallax", "pmra", "pmdec"]
    rows = []
    for sid, fit in sorted(records.items()):
        row = catalogue[sid].copy()
        row["usable_transits"] = fit["n"] or None
        for name in fields:
            val = fit[name + "_5p"]
            row[name + "_5p"] = float(val) if val else None
            row["delta_" + name] = (
                float(val) - row[name] if val and row[name] is not None else None
            )
        rows.append(row)
    with out.open("x", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for name in fields:
        diffs = [
            abs(row["delta_" + name])
            for row in rows
            if row["delta_" + name] is not None
        ]
        print(
            name,
            "n",
            len(diffs),
            "median |delta|",
            median(diffs) if diffs else None,
            "max",
            max(diffs, default=None),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--results", type=Path, default=HERE / "validation_801032.csv")
    p.add_argument("--out", type=Path, default=Path("pilot_comparison.csv"))
    args = p.parse_args()
    compare(args.root.expanduser().resolve(), args.results, args.out)
