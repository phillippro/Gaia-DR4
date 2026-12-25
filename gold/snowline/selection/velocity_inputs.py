"""Read Gaia RVS epoch parameters and verify source counts independently."""
import argparse
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import gzip

import numpy as np
import pandas as pd

from audit import OUTPUT, require, write
from orbit_integrals import stars
from velocity_native import VELOCITY

SINGLE = "source_id,transit_id,obs_time_rv,radial_velocity,radial_velocity_error,rv_validity_flag,rv_invalid_reason,rv_assumed_sb2,outlier_status,rv_outlier_probability,radial_velocity_status"
RV_OUTLIER = (
    1,
    4,
    5,
    6,
    9,
    11,
    13,
    15,
)  # ESA DR4 sect. 25.18.2 uses enumerated states, not a bit mask.
DOUBLE = "source_id,transit_id,rv_assumed_sb2,radial_velocity_primary,radial_velocity_primary_error,rv_validity_flag_primary,radial_velocity_secondary,radial_velocity_secondary_error,rv_validity_flag_secondary"


def queries(ids):
    where = " WHERE source_id IN (" + ",".join(map(str, ids)) + ")"
    one = " FROM gaiadr4.rvs_epoch_parameters_single"
    two = " FROM gaiadr4.rvs_epoch_parameters_double"
    return {
        "dr4vel": "SELECT " + SINGLE + one + where,
        "rvcount": "SELECT source_id,COUNT(*) AS n" + one + where + " GROUP BY source_id",
        "rvdouble": "SELECT " + DOUBLE + two + where,
    }


def archive(folder, base, fetch):
    from download_dr4 import AIP, completed, reply

    folder.mkdir(exist_ok=True, parents=True)
    base.mkdir(exist_ok=True, parents=True)
    rows = []
    for key, sql in queries(stars().index).items():
        path = folder / (key + ".csv")
        if fetch and not path.exists():
            job = completed(
                AIP + "tap/async",
                dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=200000, QUERY=sql),
            )
            path.write_bytes(reply(job + "/results/result"))
        data = path.read_bytes()
        require(data.startswith(b"source_id,"), "Not a Gaia source table")
        (base / (key + ".csv.gz")).write_bytes(gzip.compress(data, compresslevel=8, mtime=0))
        rows.append(
            dict(
                table=key,
                size=len(data),
                sha256=sha256(data).hexdigest(),
                adql_sha256=sha256(sql.encode()).hexdigest(),
            )
        )
    pd.DataFrame(rows).to_csv(base / "download.tsv", sep="\t", index=False)


def data(base=VELOCITY):
    d = stars()
    src = queries(d.index)
    tables = {}
    for row in pd.read_csv(base / "download.tsv", sep="\t").itertuples():
        key = row.table
        value = gzip.decompress((base / (key + ".csv.gz")).read_bytes())
        require(
            row.adql_sha256 == sha256(src[key].encode()).hexdigest()
            and row.size == len(value)
            and row.sha256 == sha256(value).hexdigest(),
            "Changed RVS file or query for " + key,
        )
        tables[key] = pd.read_csv(
            BytesIO(value),
            float_precision="round_trip",
            dtype={
                "source_id": "int64",
                "transit_id": "int64",
                "rv_invalid_reason": "string",
                "radial_velocity_status": "string",
            },
        )
    r, b, c = (tables[k] for k in ("dr4vel", "rvdouble", "rvcount"))
    for t, heading in ((r, SINGLE), (b, DOUBLE)):
        require(
            t.columns.tolist() == heading.split(",")
            and not t.duplicated(["source_id", "transit_id"]).any()
            and t.source_id.isin(d.index).all(),
            "Wrong RVS transit entries",
        )
        for name in [k for k in t if "validity_flag" in k or k == "rv_assumed_sb2"]:
            require(t[name].isin([True, False]).all(), "Unknown flag encoding")
    require(
        len(r) == 24712 and len(b) == 77 and len(c) == c.source_id.nunique() == len(d),
        "Unexpected RVS data size",
    )
    np.testing.assert_array_equal(
        c.set_index("source_id").n.loc[d.index], r.groupby("source_id").size().loc[d.index]
    )
    valid = (
        r.rv_validity_flag
        & r.radial_velocity_error.gt(0)
        & np.isfinite(r.obs_time_rv + r.radial_velocity + r.radial_velocity_error)
    )
    status = r.outlier_status.fillna(-1).astype(int)
    r["valid"] = valid
    require(status.between(-1, 15).all(), "Unrecognized RVS outlier status")
    r["outlier"] = status.isin(RV_OUTLIER)
    r["astrometric_correction"] = r.radial_velocity_status.fillna("0").map(
        lambda x: bool(int(x) & (1 << 54))
    )
    r["keep"] = r.valid & ~r.outlier
    r["days"] = r.obs_time_rv - (2457936.875 - 2455197.5)
    b["valid_both"] = (
        b.rv_validity_flag_primary
        & b.rv_validity_flag_secondary
        & np.isfinite(b.radial_velocity_primary + b.radial_velocity_secondary)
    )
    b["separation"] = abs(b.radial_velocity_primary - b.radial_velocity_secondary)
    return d, r.sort_values(["source_id", "days", "transit_id"]), b


def coverage(dest=OUTPUT, base=VELOCITY):
    d, r, b = data(base)
    a = r.groupby("source_id")
    double = b[b.valid_both].groupby("source_id")
    counts = d.join(
        a.agg(
            epochs=("transit_id", "size"),
            valid=("valid", "sum"),
            used=("keep", "sum"),
            cu4=("astrometric_correction", "sum"),
            assumed_double=("rv_assumed_sb2", "sum"),
        )
    )
    counts["both_valid"] = double.size().reindex(d.index, fill_value=0)
    counts["split_median"] = double.separation.median()
    counts["split_min"] = double.separation.min()
    counts["split_max"] = double.separation.max()
    counts["double"] = counts.both_valid.ge(2) | counts.assumed_double.gt(0)
    write(counts.reset_index(), "velocity_sources", dest)
    q = []
    for tag in ("target", "survey", "unique"):
        z = counts if tag == "unique" else counts[counts[tag].notna()]
        q.append(
            dict(
                case=tag,
                n=len(z),
                epochs=z.epochs.sum(),
                valid=z.valid.sum(),
                used=z.used.sum(),
                usable=z.used.gt(0).sum(),
                split=z.both_valid.gt(0).sum(),
                both_valid=z.both_valid.sum(),
                double=z.double.sum(),
            )
        )
    write(q, "velocity_coverage", dest)
    print(pd.DataFrame(q).to_string(index=False), flush=True)
    return counts, r


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--folder", type=Path, default=VELOCITY)
    p.add_argument("--out", type=Path, default=OUTPUT)
    args = p.parse_args()
    if args.archive:
        archive(args.archive, args.folder, args.fetch)
    coverage(args.out, args.folder)
