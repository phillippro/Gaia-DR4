"""Check two older UVES spectra using conservative diagnostics and order subsets."""
from pathlib import Path

import numpy as np
from astropy.io import fits

from inventory import read, save
from reduce_uv import SKY_GROUP, STAR_GROUP, ZERO, N, peak, single
from spectra import CLEAN, DV, LAG, SKY, TEMPLATE, bandpass, per_piece, pieces, readuv


def extract():
    controls = read("results/uves_night.csv")
    templates = {t: readuv(t, Path("raw/template_" + t + ".fits")) for t in TEMPLATE}
    meta = []
    results = []
    for name in ["eps", "gj1048"]:
        file = Path("raw/uvextra_" + name + ".fits")
        row, trio = readuv(name, file)
        h = fits.getheader(file)
        row.update(
            posang=h.get("ESO ADA POSANG"),
            drot=h.get("ESO INS DROT MODE"),
            first_frame=h.get("PROV1"),
        )
        meta.append(row)
        for sig in (2.0, 4.0, 8.0):
            w, y, mask = bandpass(trio, DV, broad=80, sharp=sig)
            for tag, (mr, templ) in templates.items():
                control = next(
                    a for a in controls if a["template"] == tag and a["variant"] == "default"
                )
                _, a, ok = bandpass(templ, DV, broad=80, sharp=sig)
                cc = per_piece(y, a, mask, ok, w, pieces(CLEAN) + pieces(SKY))
                tel = cc[N:]
                ts = [peak(LAG, tel[SKY_GROUP == j].sum(0), abs(LAG) < 12) for j in (0, 1)]
                dbc = row["bc_kms"] - mr["bc_kms"]
                for part, keep in [
                    ("all", STAR_GROUP >= 0),
                    ("red", STAR_GROUP >= 2),
                    ("reddest", STAR_GROUP == 4),
                    ("no_reddest", STAR_GROUP != 4),
                ]:
                    st = cc[:N][keep]
                    q = st.sum(0)
                    if np.max(q) <= 0.0:
                        continue
                    t = ts[1] if np.isfinite(ts[1]) else 0.0
                    vel = LAG + dbc + ZERO[tag] - t
                    f = single(vel, q)
                    shift = float(control["calib_shift"])
                    results.append(
                        dict(
                            system=name,
                            template=tag,
                            smooth_kms=sig,
                            subset=part,
                            nseg=np.count_nonzero(st.std(1)),
                            atm1=ts[0],
                            atm2=ts[1],
                            **f,
                            no_atm=f["rv"] + t,
                            transfer_kms=f["rv"] + shift
                        )
                    )
    save("results/uvextra_products.csv", meta)
    save("results/uvextra_check.csv", results)


if __name__ == "__main__":
    extract()
