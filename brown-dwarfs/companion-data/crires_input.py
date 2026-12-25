"""Inventory and verify the public CRIRES+ exposures of CD-35 2722 B."""
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

from inventory import read, save
from spectra import PARANAL, C

iers.conf.auto_download = False
iers.conf.auto_max_age = None
EXTRACT = "input/crires_blocks.npz"
ASOF = "2026-12-24"


def full(path):
    with fits.open(path) as h:
        hdr = h[0].header.copy()
        assert hdr["SPECSYS"] == "TOPOCENT" and h[1].header["TUNIT1"] == "nm"
        d = h[1].data[0]
        arrays = []
        for o in range(2, 9):
            for b in range(1, 4):
                j = (d["ORDER"] == o) & (d["DETEC"] == b)
                a = np.array([d[k][j] for k in ["WAVE", "FLUX", "ERR", "QUAL", "XPOS"]], float)
                a = a[:, np.argsort(a[-1])]
                assert a.shape == (5, 2048), (path, o, b, a.shape)
                assert np.all(np.diff(a[0]) > 0)
                arrays.append(a)
        return np.array(arrays), hdr


def extract():
    pubs = np.loadtxt("input/cd_rv.dat")
    rvs = pubs[:, 0] - 2400000.5
    registry = {
        json.loads(p.read_text())["url"].split("/")[-1]: json.loads(p.read_text())["path"]
        for p in Path("queries").glob("cdspec_*.json")
    }
    out = []
    active = []
    cubes = []
    for r in sorted(read("raw/es_005_reduced.csv"), key=lambda r: float(r["t_min"])):
        if r["instrument_name"] != "CRIRES":
            continue
        date = float(r["t_min"])
        setting = r["obs_creator_did"].split("_")[-2]
        match = np.argmin(abs(rvs - date))
        pub = abs(rvs[match] - date) < 0.035
        public = r["obs_release_date"][:10] <= ASOF
        path = registry.get(r["dp_id"])
        assert bool(path) == public
        out.append(
            dict(
                dp_id=r["dp_id"],
                name=r["target_name"],
                obs_mjd=date,
                setup=setting,
                prog_id=r["proposal_id"],
                snr=float(r["snr"]),
                release=r["obs_release_date"][:10],
                public=public,
                published=bool(pub),
                published_row=match + 1 if pub else "",
                file=path or "",
            )
        )
        if not public or setting != "H1567":
            continue
        arrays, h = full(path)
        assert abs(h["MJD-OBS"] - date) < 0.0001
        pos = SkyCoord(h["RA"] * u.deg, h["DEC"] * u.deg)
        t = Time((h["MJD-OBS"] + h["MJD-END"]) / 2, format="mjd", scale="utc", location=PARANAL)
        b = pos.radial_velocity_correction(obstime=t).to_value("km/s")
        bjd = (t.tdb + t.light_travel_time(pos)).jd
        good = (arrays[:, 3] == 0) & (arrays[:, 2] > 0) & np.isfinite(arrays[:, 1] + arrays[:, 2])
        snr = np.nanmedian(np.where(good, arrays[:, 1] / arrays[:, 2], np.nan), axis=1)
        active.append(
            dict(
                **out[-1],
                date=t.isot[:10],
                bjd_tdb=bjd,
                airmass=0.5 * (h["ESO TEL AIRM START"] + h["ESO TEL AIRM END"]),
                bary_kms=b,
                tdiff_min=1440 * (bjd - pubs[match, 0]) if pub else "",
                pix_snr=np.median(snr),
                signal=float(pubs[match, 1]) if pub else "",
                error=float(pubs[match, 2]) if pub else "",
                provenance="|".join(h[k] for k in h if k.startswith("PROV"))
            )
        )
        cubes.append(arrays)
    save("results/crires_inventory.csv", out)
    save("input/crires_headers.csv", active)
    assert len(active) == 23 and len([r for r in out if r["published"]]) == 23
    a = np.array(cubes)
    np.savez_compressed(
        EXTRACT,
        wave=a[:, :, 0],
        flux=a[:, :, 1].astype(np.float32),
        err=a[:, :, 2].astype(np.float32),
        mask=a[:, :, 3].astype(np.int16),
    )
    for r in active:
        print(
            r["date"],
            *(
                round(float(r[k] or 0), 2)
                for k in ["bary_kms", "airmass", "pix_snr", "tdiff_min", "signal"]
            )
        )
    print(
        "max drift rel first exposure km/s",
        np.round(np.ptp(C * np.log(a[:, :, 0, :,] / a[0, :, 0, :]), axis=0).max(axis=1), 2),
    )


if __name__ == "__main__":
    extract()
