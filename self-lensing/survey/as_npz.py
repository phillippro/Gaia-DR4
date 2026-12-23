"""Normalize Flatiron CCD samples using the same masks as gaia_ccd.py."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time


def from_vot(path):
    from astropy.table import Table

    t = Table.read(path, format="votable")
    out = {k: np.asarray(t[k], dtype=np.int64) for k in ["source_id", "transit_id"]}
    for k in [
        "af_obs_time",
        "af_flux",
        "af_flux_error",
        "af_mag",
        "phot_ccd_proc_flags",
    ]:
        integer = k == "phot_ccd_proc_flags"
        size = 12 if integer else 9
        fill = -1 if integer else np.nan
        data = [
            np.ma.filled(x, fill) if len(x) == size else np.full(size, fill)
            for x in t[k]
        ]
        out[k] = np.stack(data)
    return out


def save(table, cf, out):
    mask = sum(1 << i for i in [1, 3, 5, 6, 8, 13])
    t, f, e, g = [
        np.stack(table[v]).astype(float)
        for v in ["af_obs_time", "af_flux", "af_flux_error", "af_mag"]
    ]
    flag = np.stack(table["phot_ccd_proc_flags"])[:, 1:10].astype(int)
    ok = (flag & mask == 0) & (f > 0) & (e > 0) & np.isfinite(t + f + e + g)
    t[~ok] = 2450.0
    tt = Time(2455197.5 + t, format="jd", scale="tcb").tdb.jd - 2457000
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    for sid in np.unique(table["source_id"]):
        j = np.flatnonzero(table["source_id"] == sid)
        good = ok[j]
        jj = j[good.sum(1) >= 5]
        m = np.nanmedian(np.where(ok[jj], g[jj], np.nan)) if len(jj) else np.nan
        extra = np.interp(m, cf.gccd_mag, cf.AdditionalFluxError)
        np.savez_compressed(
            out / (str(sid) + ".npz"),
            t=tt[jj],
            flux=f[jj],
            err=np.hypot(e[jj], extra),
            good=ok[jj],
            tid=np.asarray(table["transit_id"])[jj].astype("i8"),
            flags=flag[jj].astype("i2"),
            raw=np.array([len(j), np.isfinite(f[j]).sum()]),
            mag=m,
            extra=extra,
        )
        print(sid, len(j), len(jj), int(ok[jj].sum()), flush=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("files", nargs="+")
    parser.add_argument("--out", type=Path, default=Path("flat_phot"))
    parser.add_argument(
        "--correction", type=Path, default=Path("inputs/AdditionalErrorsGccd.csv")
    )
    args = parser.parse_args()
    for filename in args.files:
        save(
            pd.read_parquet(filename)
            if filename.endswith(".parquet")
            else from_vot(filename),
            pd.read_csv(args.correction),
            args.out,
        )
