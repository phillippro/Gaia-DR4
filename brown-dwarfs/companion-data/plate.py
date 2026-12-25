"""Select J1316 (fiber 524) from the public 2003 SDSS spPlate."""
from pathlib import Path

import numpy as np
from astropy.io import fits

from inventory import save, sha


def extract():
    file = Path("scratch/specPlate_1319.fits")
    with fits.open(file) as a:
        h = a[0].header
        plug = a[5].data
        i = np.where(plug["FIBERID"] == 524)[0]
        assert i.tolist() == [523]
        i = int(i[0])
        ra, dec = plug[i]["RA"], plug[i]["DEC"]
        assert abs(ra - 199.14087) < 0.00001 and abs(dec - 57.596991) < 0.00001
        assert h["PLATEID"] == 1319 and h["MJD"] == 52791
        hdr = fits.Header()
        for k in ["PLATEID", "MJD", "COEFF0", "COEFF1", "HELIO_RV"]:
            hdr[k] = h[k]
        hdr["FIBERID"] = 524
        hdr["PLUG_RA"] = ra
        hdr["PLUG_DEC"] = dec
        hdr["ORIGIN"] = "Fiber subset of SDSS spPlate-1319-52791"
        hdr["SHA256"] = sha(file)
        cols = [
            fits.Column(name=name, array=a[ext].data[i], format=fmt)
            for ext, name, fmt in [
                (0, "flux", "E"),
                (1, "ivar", "E"),
                (2, "and_mask", "J"),
                (3, "or_mask", "J"),
                (4, "wdisp", "E"),
                (6, "sky", "E"),
            ]
        ]
        cols.append(
            fits.Column(
                name="loglam",
                array=h["COEFF0"] + h["COEFF1"] * np.arange(a[0].shape[1]),
                format="D",
            )
        )
        fits.HDUList([fits.PrimaryHDU(header=hdr), fits.BinTableHDU.from_columns(cols)]).writeto(
            "input/plate1319_0524.fits", overwrite=True
        )
        save(
            "input/plate1319.csv",
            [
                dict(
                    key="specPlate_1319",
                    sha256=hdr["SHA256"],
                    plate=1319,
                    mjd=52791,
                    fiber=524,
                    ra=ra,
                    dec=dec,
                )
            ],
        )


if __name__ == "__main__":
    extract()
