"""Download QLP and TESSCut files for TIC 245342563."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from zipfile import ZipFile
from astropy.io import fits
import requests


def download(item):
    sector, pixel = item
    s = f"{sector:04d}"
    dest = Path(f"{sector}.zip" if pixel else f"{sector}.fits")
    if pixel:
        url = f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=199.56075&dec=-49.64590&y=9&x=9&units=px&sector={sector}"
    else:
        url = f"https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/qlp/s{s}/0000/0002/4534/2563/hlsp_qlp_tess_ffi_s{s}-0000000245342563_tess_v01_llc.fits"
    path = dest if dest.exists() else dest.with_suffix(".part" + dest.suffix)
    if path != dest:
        response = requests.get(url, timeout=180)
        response.raise_for_status()
        path.write_bytes(response.content)
    if pixel:
        with ZipFile(path) as z:
            if z.testzip() or not z.namelist()[0].endswith(".fits"):
                raise ValueError(path)
    else:
        with fits.open(path) as h:
            if (
                "SAP_FLUX" not in h[1].columns.names
                or int(h[0].header["SECTOR"]) != sector
            ):
                raise ValueError(path)
    if path != dest:
        path.replace(dest)
    print(dest, flush=True)


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as pool:
        list(
            pool.map(
                download,
                [
                    (s, p)
                    for s in (11, 37, 38, 64, 99, 100, 101, 102)
                    for p in (False, True)
                ],
            )
        )
