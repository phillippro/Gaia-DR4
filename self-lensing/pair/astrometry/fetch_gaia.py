"""Download DR4 astrometric and spectroscopic data for the two candidate systems."""

import concurrent.futures
import time
from pathlib import Path

import requests

root = Path(__file__).resolve().parent
IDS = {52869343: 5583084926455785728, 63082902: 668547707285277440}
KINDS = {"ast": "EPOCH_ASTROMETRY", "rv": "EPOCH_PARAMETERS_RVS_SINGLE"}


def fetch(inp):
    tic, kind = inp
    sid = IDS[tic]
    d = root / str(tic)
    d.mkdir(exist_ok=True)
    if kind in KINDS:
        url = "https://gea.esac.esa.int/data-server/data"
        pars = {
            "ID": str(sid),
            "RELEASE": "Gaia DR4",
            "RETRIEVAL_TYPE": KINDS[kind],
            "FORMAT": "fits",
            "DATA_STRUCTURE": "DATAMODEL_GAIA",
            "VALID_DATA": "false",
        }
        ext = ".fits"
    else:
        url = "https://gea.esac.esa.int/tap-server/tap/sync"
        query = "SELECT * FROM gaiadr4." + kind + " WHERE source_id=" + str(sid)
        (d / (kind + ".adql")).write_text(query)
        pars = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}
        ext = ".csv"
    out = d / (kind + ext)
    if out.exists():
        return
    for j in range(4):
        try:
            r = requests.get(url, params=pars, timeout=160)
            print(tic, kind, r.status_code, len(r.content), r.content[:50], flush=True)
            r.raise_for_status()
            if r.status_code == 204:
                return
            if ext == ".fits" and not r.content.startswith(b"SIMPLE"):
                raise ValueError(r.content[:180])
            if ext == ".csv" and r.content.startswith(b"<"):
                raise ValueError(r.content[:180])
            out.write_bytes(r.content)
            return
        except requests.RequestException as e:
            if j == 3:
                raise
            print(e, flush=True)
            time.sleep(2**j)


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        list(
            pool.map(
                fetch,
                [
                    (t, k)
                    for k in [*KINDS, "nss_two_body_orbit", "gaia_source", "nss_masses"]
                    for t in IDS
                ],
            )
        )
