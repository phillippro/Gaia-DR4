"""Verify a byte-ranged v2.4 download from the public Caltech Box release."""

import concurrent.futures as cp
import hashlib
import os
import random
import time
from pathlib import Path

import requests

url = "https://caltech.app.box.com/index.php?rm=box_download_shared_file&shared_name=m90be6hpsjypknrwswkfvw2npiqfotc3&file_id=f_2663043674393"
size = 5214430080
sha = "c57891ee4b803721f54d1a0fa8320c663c01aaa30d0c72f3e0c9ec40a1b8ade8"

import io

import numpy as np
import pandas as pd
from astropy.io import fits

block = 16 * 1024 * 1024
work = Path(os.environ.get("OO_STREAM", "cache_openorbit"))
work.mkdir(exist_ok=True, parents=True)
cols = [
    "source_id",
    "flag_bits",
    "bh_search",
    "bh_solid",
    "ra",
    "dec",
    "phot_g_mean_mag",
    "bp_rp",
    "period_days",
    "sigma_period_days",
    "eccentricity",
    "sigma_eccentricity",
    "phi_peri_rad",
    "sigma_phi_peri_rad",
    "A_mas",
    "sigma_A_mas",
    "B_mas",
    "sigma_B_mas",
    "F_mas",
    "sigma_F_mas",
    "G_mas",
    "sigma_G_mas",
    "a0_mas",
    "sigma_a0_mas",
    "inclination_deg",
    "sigma_inclination_deg",
    "arg_periastron_deg",
    "sigma_arg_periastron_deg",
    "t_periastron_days",
    "sigma_t_periastron_days",
    "parallax_corrected_mas",
    "sigma_parallax_mas",
    "mass_function_msun",
    "n_epochs",
    "reduced_chi2_orbit",
    "gap",
    "runner_up_period",
    "unreliable_astrometry",
    "unreliable_g_photometry",
    "rv_assumed_sb2",
    "phot_variable_best_class",
    "ipd_frac_multi_peak",
    "rv_nb_transits",
    "teff",
    "logg",
    "ag",
    "ebpminrp",
]


def getlink():
    with requests.get(
        url, headers={"Range": "bytes=0-63"}, timeout=80, stream=True
    ) as r:
        r.raise_for_status()
        assert r.status_code == 206
        return r.url


def fetch(i):
    target = work / f"block_{i:03}.raw"
    l = i * block
    h = min(size, l + block) - 1
    if target.exists() and target.stat().st_size == h - l + 1:
        return target
    for k in range(7):
        try:
            with requests.get(
                link[0],
                headers={"Range": f"bytes={l}-{h}", "Accept-Encoding": "identity"},
                stream=True,
                timeout=90,
            ) as r:
                if r.status_code in [401, 403, 404]:
                    link[0] = getlink()
                    raise RuntimeError("renewing link")
                if (
                    r.status_code != 206
                    or r.headers.get("Content-Range") != f"bytes {l}-{h}/{size}"
                ):
                    raise RuntimeError((r.status_code, r.headers.get("Content-Range")))
                b = r.content
                if len(b) != h - l + 1:
                    raise RuntimeError("partial")
                target.write_bytes(b)
                return target
        except (requests.RequestException, OSError, RuntimeError) as e:
            print(
                "retry",
                i,
                k,
                type(e).__name__,
                str(e)[:48].split("https")[0],
                flush=True,
            )
            time.sleep(min(20, 1.65**k) + random.random())
    raise RuntimeError(i)


def stream():
    global link
    link = [getlink()]
    nblocks = (size + block - 1) // block
    start = time.time()
    digest = hashlib.sha256()
    count = 0
    rem = b""
    prev = -1
    good = 0
    W = int(os.environ.get("OO_WORKERS", "7"))
    with cp.ThreadPoolExecutor(W) as pool:
        tasks = {j: pool.submit(fetch, j) for j in range(W + 4)}
        for i in range(nblocks):
            t = tasks.pop(i).result()
            if i + W + 4 < nblocks:
                tasks[i + W + 4] = pool.submit(fetch, i + W + 4)
            buf = t.read_bytes()
            digest.update(buf)
            if not i:
                with fits.open(io.BytesIO(buf), memmap=False) as f:
                    dt = f[1].columns.dtype.newbyteorder(">")
                    assert f[1].header["NAXIS2"] == 4141690 and dt.itemsize == 1259
                    buf = buf[f[1].fileinfo()["datLoc"] :]
            else:
                buf = rem + buf
            n = min(len(buf) // 1259, 4141690 - count)
            v = np.frombuffer(buf, dtype=dt, count=n)
            rem = buf[n * 1259 :]
            assert v["source_id"][0] > prev and np.all(np.diff(v["source_id"]) > 0)
            prev = v["source_id"][-1]
            count += len(v)
            good += (v["flag_bits"] == 0).sum()
            mg = (
                v["phot_g_mean_mag"]
                + 5 * np.log10(np.maximum(v["parallax_corrected_mas"], 1e-6))
                - 10
            )
            mass = v["mass_function_msun"]
            cut = (
                (v["bh_search"] == 84)
                | (v["bh_solid"] == 84)
                | (mass > 0.025)
                | (mg > 9.5)
            )
            v = v[cut]
            a = pd.DataFrame(
                {s: v[s].astype(v[s].dtype.newbyteorder("=")) for s in cols}
            )
            for s in (
                "unreliable_g_photometry",
                "rv_assumed_sb2",
                "unreliable_astrometry",
                "bh_search",
                "bh_solid",
            ):
                a[s] = a[s] == 84
            keep = (mass[cut] > 0.045) | (mg[cut] > 9.5) | (v["bh_search"] == 84)
            a["corr_vec"] = [
                b.tobytes() if m else b"" for b, m in zip(v["corr_vec"], keep)
            ]
            a.to_parquet(work / f"oo_{i:03}.pq", compression="zstd", index=False)
            if i < 5 or i % 10 == 0:
                print(i, count, good, len(a), round(time.time() - start, 1), flush=True)
            t.unlink()
    print(digest.hexdigest(), count, good, flush=True)
    assert digest.hexdigest() == sha and count == 4141690 and good == 3670350


if __name__ == "__main__":
    stream()
