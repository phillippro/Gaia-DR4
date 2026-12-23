"""Fetch the two SVO bandpasses and STScI components used to extend their red wings."""

import requests
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256

here = Path(__file__).resolve().parent
d = here / "raw"
URL_SVO = "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=HST/"
URL_STSCI = "https://ssb.stsci.edu/trds/comp/"
optics = [
    "acs_sbc_mama_013",
    "acs_sbc_aper_004",
    "acs_hrc_m12_006",
    "acs_f150lp_007",
    "acs_f150lp_tds_def_010",
    "hst_ota_007",
    "wfc3_uvis_f225wf2_003",
    "wfc3_uvis_ccd2_003",
    "wfc3_uvis_f225w_004",
    "wfc3_pom_001",
    "wfc3_uvis_mir1_002",
    "wfc3_uvis_mir2_002",
    "wfc3_uvis_iwin_002",
    "wfc3_uvis_owin_002",
    "wfc3_uvis_cor_003",
    "wfc3_uvis_aper_002",
]
links = {b + ".xml": URL_SVO + b for b in ["ACS_SBC.F150LP", "WFC3_UVIS2.F225W"]}
for k in optics:
    file = k + "_syn.fits"
    links[file] = (
        URL_STSCI + ("ota" if k.startswith("hst") else k.split("_")[0]) + "/" + file
    )


def get(filename):
    p = d / filename
    if not p.exists():
        r = requests.get(links[filename], timeout=60)
        r.raise_for_status()
        assert r.content.startswith((b"SIMPLE", b"<?xml"))
        p.write_bytes(r.content)
    return sha256(p.read_bytes()).hexdigest() + "  raw/" + filename + "\n"


if __name__ == "__main__":
    d.mkdir(exist_ok=True)
    with ThreadPoolExecutor(6) as pool:
        found = "".join(pool.map(get, sorted(links)))
    if (here / "inputs.sha256").exists() and found != (
        here / "inputs.sha256"
    ).read_text():
        raise ValueError(
            "Passbands changed; inspect files and update the manifest after review."
        )
    print(found, end="")
