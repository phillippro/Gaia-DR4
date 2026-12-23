"""Independent sensitivity to fixed local centroid flags including the S110 outliers."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import pandas as pd

from difference import DIR, OUT, prepare
from localization import Search, probability
from pixels import Stamp


def clean(a):
    # Running reference over a quarter day. No use of the event times, brightness or residuals.
    def trend(x):
        return (
            pd.Series(x, index=pd.to_timedelta(a.t, unit="d"))
            .rolling("6h", center=True, min_periods=3)
            .median()
            .to_numpy()
        )

    dx = a.cx - trend(a.cx)
    dy = a.cy - trend(a.cy)
    r = np.hypot(dx, dy)
    bad = r > 0.05
    rec = pd.DataFrame(
        {
            "target": a.key,
            "sector": a.s,
            "t": a.t[bad],
            "flux": a.flux[bad],
            "dx": dx[bad],
            "dy": dy[bad],
            "r": r[bad],
        }
    )
    for name in ("t", "cx", "cy", "sky", "flux", "f"):
        setattr(a, name, getattr(a, name)[~bad])
    return rec


def main():
    cov = pd.read_csv(DIR / "mast_coverage.csv")
    changes = []
    out = []
    for i, (key, tab) in enumerate(cov.groupby("target")):
        sectors = []
        nremoved = 0
        for sec in tab.sector:
            a = Stamp(key, int(sec))
            a.fit_prf()
            removed = clean(a)
            changes.append(removed)
            nremoved += len(removed)
            _, _, s = prepare(a)
            if s:
                sectors.append(s)
            print(a.key, a.s, len(removed), flush=True)
        m = Search(key, sectors, 112358 + i, 30000, 2048)
        j = m.iz
        rec, _, _trial = m.recovery(m.alpha, full=True)
        z = m.target_z
        r = {
            "target": key,
            "n_rejected": nremoved,
            "events": sum(len(s["centers"]) for s in sectors),
            "alpha": m.alpha,
            "emp_sigma_ppm": m.median_noise / m.sqrt[j],
            "z": m.zo,
            "east": m.pos[0],
            "north": m.pos[1],
            "radial": m.nu0,
            "injected_r95": rec["r95"],
            "recover5": rec["efficiency_z5"],
            "n_wrong": len(z),
            "ge5": sum(z >= 5),
            "max_wrong": z.max(),
            "n_fixed": sum(z >= m.zo),
            "p_fixed": probability(z, m.zo),
            "n_free": sum(m.null_max >= m.z[: m.ng].max()),
            "p_free": probability(m.null_max, m.z[: m.ng].max()),
        }
        near = m.field.iloc[1]
        amp = m.alpha / np.average(m.fractions, axis=0, weights=m.norm[:, j])[1]
        wrong, _, _ = m.inject([near.east, near.north], amp, full=True)
        k = m.ng + 1
        select = (wrong[:, j] >= 5) & (wrong[:, j] >= wrong[:, k])
        r.update(
            confused_pair=select.mean(),
            nearest_z=m.z[k],
            pair_margin=m.zo**2 - max(0, m.z[k]) ** 2,
        )
        out.append(r)
        print(r, flush=True)
    pd.concat(changes, ignore_index=True).to_csv(
        OUT / "centroid_flags.csv", index=False, float_format="%.11g"
    )
    pd.DataFrame(out).to_csv(
        OUT / "centroid_check.csv", index=False, float_format="%.11g"
    )


if __name__ == "__main__":
    main()
