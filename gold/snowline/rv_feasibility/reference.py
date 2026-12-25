"""Keep the full numerical HGCA columns and available OpenOrbit periods for follow-up.
No evidence from either catalogue is used to change the RV sample.
"""
import argparse
from hashlib import sha256
from pathlib import Path

from extract import ROOT, SELECT, table, write, HGCA_SHA256


def export(hgca, out):
    import numpy as np
    import pyarrow.parquet as pq
    from astropy.io import fits

    if sha256(hgca.read_bytes()).hexdigest() != HGCA_SHA256:
        raise ValueError("Unexpected HGCA version")
    hip = {int(r["hip"]) for r in table(ROOT / "inputs/hip.csv")}
    data = fits.getdata(hgca, 1)
    keys = [k for k in data.dtype.names if k != "radial_velocity_source"]
    rows = [
        [int(r[k]) if k.endswith("id") else float(r[k]) for k in keys]
        for r in data
        if int(r["hip_id"]) in hip
    ]
    if len(rows) != 510:
        raise ValueError("Wrong HGCA list")
    write(out / "motion.tsv", keys, sorted(rows))
    ids = {
        int(r["source_id"])
        for f in ("dr4", "dr4more")
        for r in table(ROOT / ("inputs/" + f + ".csv"))
    }
    ref = SELECT / "inputs"
    manifest = {
        s.split("  ", 1)[1]: s.split("  ", 1)[0]
        for s in (ref / "SHA256SUMS").read_text().splitlines()
    }
    key = "release/openorbit.parquet"
    if sha256((ref / key).read_bytes()).hexdigest() != manifest[key]:
        raise ValueError("OpenOrbit subset changed")
    cols = ["source_id", "period_days", "sigma_period_days", "flag_bits"]
    a = pq.read_table(ref / key, columns=cols)
    if len(a) != 142279:
        raise ValueError("OpenOrbit subset length")
    idx = np.flatnonzero(
        np.isin(a["source_id"].to_numpy(), np.asarray(sorted(ids), dtype=np.int64))
    )
    match = sorted(
        (int(x["source_id"]), x["period_days"], x["sigma_period_days"], x["flag_bits"])
        for x in a.take(idx).to_pylist()
    )
    write(out / "periods.tsv", cols, match)
    print("Numerical HGCA rows", len(rows), "retrieved periods", len(match))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("hgca", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    export(args.hgca, args.out)
