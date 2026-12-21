"""Recover original public products in the current work directory."""

import csv, hashlib, requests
from pathlib import Path
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

session = requests.Session()
session.mount(
    "https://",
    HTTPAdapter(
        max_retries=Retry(
            total=3, backoff_factor=1, status_forcelist=[429, 502, 503, 504]
        )
    ),
)


def get(url, path, sha=None, params=None):
    path = Path(path)
    if (
        sha
        and path.exists()
        and hashlib.file_digest(path.open("rb"), "sha256").hexdigest() == sha
    ):
        return
    temp = path.with_suffix(".part")
    print("Downloading", path, flush=True)
    with session.get(url, params=params, stream=True, timeout=(30, 240)) as r:
        r.raise_for_status()
        with temp.open("wb") as out:
            for chunk in r.iter_content(1024 * 1024):
                out.write(chunk)
    with temp.open("rb") as f:
        if sha:
            if hashlib.file_digest(f, "sha256").hexdigest() != sha:
                raise ValueError(f"Check archive version of {path}")
        elif b"centroid_pos_al" not in f.readline():
            raise ValueError(f"Expected epoch CSV for {path}")
    temp.replace(path)


for sid in ["5153091836072107136", "5153091836072107008", "5153091836071381248"]:
    get(
        "https://gea.esac.esa.int/data-server/data",
        sid + ".csv",
        params=dict(
            ID=sid,
            RELEASE="Gaia DR4",
            RETRIEVAL_TYPE="EPOCH_ASTROMETRY",
            FORMAT="CSV",
            DATA_STRUCTURE="DATAMODEL_STANDARD",
        ),
    )
with open("../data/manifest.csv") as f:
    for row in csv.DictReader(f):
        if Path(row["file"]).name != row["file"] or not row["url"].startswith(
            "https://mast.stsci.edu/"
        ):
            raise ValueError("Check manifest")
        get(row["url"], row["file"], row["sha256"])
