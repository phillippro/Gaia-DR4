"""Optional comparison of the 22 December candidate extract with the complete v2.4 FITS file."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from catalogue import DEFAULT_ARCHIVE, raw, require, select

SIZE = 5214430080
DIGEST = "c57891ee4b803721f54d1a0fa8320c663c01aaa30d0c72f3e0c9ec40a1b8ade8"
ROWS, GOOD, ROW_BYTES = 4141690, 3670350, 1259
FIELDS = ("source_id flag_bits period_days sigma_period_days eccentricity sigma_eccentricity "
          "a0_mas sigma_a0_mas lp_P_16 lp_P_50 lp_P_84 lp_a0_over_error lp_ess "
          "n_epochs reduced_chi2_orbit").split()


def verify_release(path):
    require(path.stat().st_size == SIZE, "File length differs from OpenOrbit v2.4")
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024**2), b""):
            digest.update(chunk)
    require(digest.hexdigest() == DIGEST, "Unexpected OpenOrbit release SHA-256")


def read_targets(path, targets, block=65536):
    """Sequential FITS scan with bounded temporary arrays. Verify ordering across chunks."""
    from astropy.io import fits

    wanted = np.asarray(targets)
    require(wanted.dtype == np.dtype("int64") and len(np.unique(wanted)) == len(wanted),
            "Need unique 64-bit integer targets")
    wanted = np.sort(wanted)
    last, good, parts = -1, 0, []
    with fits.open(path, memmap=True) as f:
        hdu = f[1]
        n, width = hdu.header["NAXIS2"], hdu.header["NAXIS1"]
        require(set(FIELDS).issubset(hdu.columns.names), "Missing OpenOrbit fields")
        for i in range(0, n, block):
            rows = hdu.data[i:i+block]
            ids = np.asarray(rows["source_id"])
            require(ids.dtype.kind == "i" and ids.dtype.itemsize == 8, "Lossy ID type")
            require(ids[0] > last and (ids[1:] > ids[:-1]).all(), "Unsorted or duplicate FITS IDs")
            last = ids[-1]
            good += int(np.count_nonzero(rows["flag_bits"] == 0))
            a = np.searchsorted(wanted, ids[0])
            b = np.searchsorted(wanted, ids[-1], side="right")
            if b == a:
                continue
            j = np.searchsorted(ids, wanted[a:b])
            j = j[ids[j] == wanted[a:b]]
            if len(j):
                # Detach all retained values from the memory map, including big-endian integers.
                parts.append(pd.DataFrame({k: np.asarray(rows[k])[j].astype(
                    np.asarray(rows[k]).dtype.newbyteorder("="), copy=True) for k in FIELDS}))
    require(len(parts) > 0, "No catalogue matches")
    frame = pd.concat(parts, ignore_index=True).set_index("source_id", verify_integrity=True)
    return frame, dict(rows=n, zero_flags=good, row_bytes=width)


def compare(d, g, screened, orbits):
    """Compare invariant fields and include unselected targets, including missing matches."""
    targets = d.index.union(g.index)
    out = pd.DataFrame(index=targets)
    out["in_gold"] = targets.isin(g.index)
    out["in_union"] = targets.isin(d.index)
    out["in_extract_oo"] = targets.isin(d.index[d.o_P.notna()])
    out["in_main"] = targets.isin(screened.loc[screened.flag_bits.eq(0), "source_id"])
    out["in_release"] = targets.isin(orbits.index)
    out = out.join(orbits)
    sub = d[d.o_P.notna()]
    require(sub.index.isin(orbits.index).all(), "Missing candidate OpenOrbit rows in full release")
    check = orbits.loc[sub.index]
    np.testing.assert_array_equal(sub.o_flag_bits, check.flag_bits)
    for a, b in [("o_P", "period_days"), ("o_e", "eccentricity")]:
        np.testing.assert_allclose(sub[a], check[b], rtol=1e-7, atol=1e-10, equal_nan=False)
        out["difference_" + b] = d[a] - out[b]
    counts = dict(targets=len(out), matches=len(orbits), compared=len(sub),
                  gold_matches=int((out.in_gold & out.in_release).sum()),
                  extra_gold=int((out.in_gold & out.in_release & ~out.in_extract_oo).sum()),
                  main_matches=int((out.in_main & out.in_release).sum()))
    return out.reset_index(), counts


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fits", type=Path, help="Uncompressed official OpenOrbit_v2.4.fits")
    ap.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    ap.add_argument("--out", required=True, type=Path, help="Fresh directory for the audit")
    args = ap.parse_args()
    require(not args.out.exists(), "Choose a fresh output directory")
    verify_release(args.fits)
    d, g = raw(args.archive)
    s = select(d, g)
    orbits, info = read_targets(args.fits, d.index.union(g.index))
    require(info == dict(rows=ROWS, zero_flags=GOOD, row_bytes=ROW_BYTES),
            "Unexpected release totals")
    data, counts = compare(d, g, s, orbits)
    require(counts["main_matches"] == 638 and counts["compared"] == 89542,
            "Snapshot coverage changed")
    summary = dict(version="2.4", sha256=DIGEST, **info, **counts)
    args.out.mkdir(parents=True, exist_ok=False)
    data.to_csv(args.out / "audit.tsv", sep="\t", index=False, float_format="%.17g")
    (args.out / "release.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
