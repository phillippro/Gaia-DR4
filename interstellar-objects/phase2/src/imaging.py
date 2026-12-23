"""Retrieve local NOIRLab calibrated cutouts if available, with conservative format checks."""

from common import *
from concurrent.futures import ThreadPoolExecutor
import requests, io, hashlib
from astropy.io import fits


def check(row):
    url = row.access_url.replace("0.8,0.8", box + "," + box)
    dst = C / "p2" / (row.obs_id + ".fits")
    dst.parent.mkdir(exist_ok=True, parents=True)
    try:
        req = requests.get(url, timeout=42)
        if req.status_code != 200:
            return [row.obs_id, url, req.status_code, "unavailable", ""]
        with fits.open(io.BytesIO(req.content)) as h:
            assert any(v.data is not None and v.data.ndim == 2 for v in h)
        dst.write_bytes(req.content)
        return [row.obs_id, url, 200, "FITS", hashlib.sha256(req.content).hexdigest()]
    except Exception as ex:
        return [row.obs_id, url, 0, str(ex)[:85], ""]


if __name__ == "__main__":
    a = pd.read_csv(O / "sia_local.csv.gz")
    z = pd.DataFrame(columns=["obs_id", "query", "http", "status", "sha256"])
    if (O / "cutouts.csv").exists():
        z = pd.read_csv(O / "cutouts.csv")
        z = z[
            (z.status != "FITS")
            | z.obs_id.map(
                lambda k: (
                    (C / "p2" / (k + ".fits")).exists() or (O / (k + ".fits")).exists()
                )
            )
        ]
    failed = set(a.obs_id) - set(z.loc[z.status == "FITS", "obs_id"])
    z = z[z.status != "pending"]
    for kind, box in [
        ("InstCal", "0.045"),
        ("SkySub", "0.045"),
        ("Resampled", "0.045"),
        ("InstCal", "0.04"),
        ("InstCal", "0.03"),
    ]:
        if not failed:
            break
        previous = set(z["query"].dropna())
        a1 = a[
            ~a.access_url.str.replace("0.8,0.8", box + "," + box, regex=False).isin(
                previous
            )
        ]
        with ThreadPoolExecutor(3) as pool:
            jobs = list(
                pool.map(
                    check,
                    a1[(a1.proctype == kind) & (a1.obs_id.isin(failed))].itertuples(),
                )
            )
        z = pd.concat([z, pd.DataFrame(jobs, columns=z.columns)], ignore_index=True)
        failed -= set(z.loc[z.status == "FITS", "obs_id"])
        z.to_csv(O / "cutouts.csv", index=False)
        print(z[["obs_id", "http", "status"]], flush=True)
