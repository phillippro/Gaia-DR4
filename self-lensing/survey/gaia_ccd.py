"""Fetch Gaia AF epoch photometry in batches. Preserve grouping and integer ids."""

import concurrent.futures
import hashlib
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time

root = Path(__file__).resolve().parent
cache = root / "cache"
cache.mkdir(exist_ok=True)
gaia = root / "phot"
gaia.mkdir(exist_ok=True)
cf = pd.read_csv(root / "inputs/AdditionalErrorsGccd.csv")
# Do not select on bit 7 (outlier in mean flux), which can remove real pulses.
mask = sum(1 << i for i in [1, 3, 5, 6, 8, 13])


def extract(path):
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        len(d)
        t, f, e, g = [
            np.stack(d[v]).astype(float)
            for v in ["af_obs_time", "af_flux", "af_flux_error", "af_mag"]
        ]
        flag = np.stack(d["phot_ccd_proc_flags"])[:, 1:10].astype(int)
        ok = (flag & mask == 0) & (f > 0) & (e > 0) & np.isfinite(t + f + e + g)
        t[~ok] = 2450.0
        tt = Time(2455197.5 + t, format="jd", scale="tcb").tdb.jd - 2457000
        for sid in np.unique(d["source_id"]):
            out = gaia / (str(sid) + ".npz")
            if out.exists():
                continue
            j = np.flatnonzero(d["source_id"] == sid)
            good = ok[j]
            jj = j[good.sum(1) >= 5]
            m = np.nanmedian(np.where(ok[jj], g[jj], np.nan)) if len(jj) else np.nan
            extra = np.interp(m, cf.gccd_mag, cf.AdditionalFluxError)
            np.savez_compressed(
                out,
                t=tt[jj],
                flux=f[jj],
                err=np.hypot(e[jj], extra),
                good=ok[jj],
                tid=d["transit_id"][jj].astype("i8"),
                flags=flag[jj].astype("i2"),
                raw=np.array([len(j), np.isfinite(f[j]).sum()]),
                mag=m,
                extra=extra,
            )


def get(ids):
    key = hashlib.sha256(",".join(ids).encode()).hexdigest()[:16]
    out = cache / (key + ".fits")
    for k in range(3):
        try:
            if not out.exists():
                r = requests.get(
                    "https://gea.esac.esa.int/data-server/data",
                    params={
                        "ID": ",".join(ids),
                        "RELEASE": "Gaia DR4",
                        "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY_CCD",
                        "FORMAT": "fits",
                        "DATA_STRUCTURE": "DATAMODEL_GAIA",
                        "VALID_DATA": "false",
                    },
                    timeout=260,
                )
                r.raise_for_status()
                if not r.content.startswith(b"SIMPLE"):
                    raise ValueError(str(r.content[:55]))
                out.write_bytes(r.content)
            extract(out)
            missing = [i for i in ids if not (gaia / (i + ".npz")).exists()]
            print("batch", key, len(ids), "missing", missing, flush=True)
            return
        except (
            requests.RequestException,
            OSError,
            ValueError,
            IndexError,
            KeyError,
        ) as exc:
            print(key, k, str(exc)[:100], flush=True)
            time.sleep(k + 1)
    if len(ids) > 1:
        get(ids[: len(ids) // 2])
        get(ids[len(ids) // 2 :])


def fetch(ids):
    ids = [
        i for i in dict.fromkeys(map(str, ids)) if not (gaia / (i + ".npz")).exists()
    ]
    print("to fetch", len(ids), flush=True)
    with concurrent.futures.ThreadPoolExecutor(4) as ex:
        list(ex.map(get, [ids[i : i + 5] for i in range(0, len(ids), 5)]))


if __name__ == "__main__":
    for f in cache.glob("*.fits"):
        extract(f)
    fetch(pd.read_csv(sys.argv[1], dtype={"source_id": str}).source_id)
