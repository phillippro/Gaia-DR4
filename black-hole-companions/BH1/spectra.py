from astropy.io import fits
import numpy as np, pandas as pd, glob

out = []
for f in sorted(glob.glob("eso/*.fits")):
    with fits.open(f) as h:
        hd = h[0].header
        d = h[1].data[0]
        qc = lambda k: hd["ESO QC " + k]
        bjd = qc("BJD")
        rv = qc("CCF RV")
        vel = pd.read_csv("template.csv").set_index("adp").loc[f[4:-5], "velocity"]
        v = vel / 299792.458
        w = d["WAVE_AIR"] * np.sqrt((1 - v) / (1 + v))
        fl = d["FLUX"]
        er = d["ERR"]
        ok = np.isfinite(fl + er) & (er > 0) & (d["QUAL"] == 0)

        def band(mid, width, tri=False):
            u = abs(w - mid) / width
            mask = (u < (1 if tri else 0.5)) & ok
            weight = (1 - u[mask]) if tri else np.ones(mask.sum())
            if len(weight) < 3:
                return np.nan, np.nan
            weight /= weight.sum()
            return weight @ fl[mask], np.sum((weight * er[mask]) ** 2)

        def ratio(n, c):
            a, b = np.mean(n, axis=0)
            g, j = np.mean(c, axis=0)
            return a / g, np.sqrt(b / len(n) + j / len(c) * (a / g) ** 2) / g

        row = dict(
            adp=f[4:-5],
            bjd=bjd,
            rv=rv,
            err=qc("CCF RV ERROR"),
            berv=qc("BERV"),
            bis=qc("CCF BIS SPAN"),
            fwhm=qc("CCF FWHM"),
            contrast=qc("CCF CONTRAST"),
            mask=qc("CCF MASK"),
        )
        for key, (n, c) in {
            "Ha": ([band(6562.808, 1.6)], [band(6550.87, 10.75), band(6580.31, 8.75)]),
            "Na": (
                [band(5889.95, 0.5), band(5895.92, 0.5)],
                [band(5805, 10), band(6090, 20)],
            ),
            "HK": (
                [band(3933.664, 1.09, True), band(3968.47, 1.09, True)],
                [band(3901.07, 20), band(4001.07, 20)],
            ),
        }.items():
            row[key], row["err" + key] = ratio(n, c)
        out.append(row)
x = pd.DataFrame(out).sort_values("bjd")
print(x.groupby(["mask", x.bjd > 2460500]).size())
print(x.describe().T.round(5).to_string())
x.to_csv("activity.csv", index=False)
