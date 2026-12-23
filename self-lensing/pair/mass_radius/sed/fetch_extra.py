"""Additional passband and cool primary spectra for joint SED analysis."""

import concurrent.futures as cf
from pathlib import Path
import requests

here = Path(__file__).resolve().parent
urls = {
    "GAIA3.G.xml": "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=GAIA/GAIA3.G"
}
for met in ["ckm05", "ckp00", "ckp02"]:
    for t in [3500, 3750]:
        urls[f"{met}_{t}.fits"] = (
            f"https://ssb.stsci.edu/trds/grid/ck04models/{met}/{met}_{t}.fits"
        )


def download(name):
    path = here / "raw" / name
    if path.is_file():
        return
    r = requests.get(urls[name], timeout=45)
    r.raise_for_status()
    assert r.content.startswith((b"<?xml", b"SIMPLE"))
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(r.content)
    print(name, len(r.content), flush=True)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(5) as pool:
        list(pool.map(download, urls))
