import numpy as np, pandas as pd, re, glob
from pathlib import Path
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline
from astropy.time import Time

C = 299792.458
pub = pd.read_csv("published.csv")
ref = pub[pub.inst == "ESPRESSO"].reset_index(drop=True)
p = np.loadtxt("init.csv")


def predict(t):
    l, e, m, a, i, o, w, k = p
    M = m + 2 * np.pi * (t - 2457936.875) / np.exp(l)
    E = M.copy()
    for _ in range(10):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return k * (
        (np.cos(E) - e) * np.cos(w) - np.sqrt(1 - e * e) * np.sin(E) * np.sin(w)
    ) / (1 - e * np.cos(E)) + k * e * np.cos(w)


gamma = np.median(ref.rv - predict(ref.time.values))
spec = []
rows = []
# Vacuum wavelengths in the barycentric frame. High-pass filter, interpolate to 0.5 km/s.
grid = np.arange(0, np.log(5850 / 4500) * C, 0.5)
for f in sorted(glob.glob("eso/*.fits")):
    with fits.open(f) as h:
        t = h[0].header["ESO QC BJD"]
        d = h[1].data[0]
        j = np.argmin(abs(ref.time.values - t))
        rv0 = ref.rv[j] if t < 2460500 else predict(np.array([t]))[0] + gamma
        if t < 2460500:
            assert abs(ref.time[j] - t) < 0.004
        w = d["WAVE"]
        mask = (
            (w > 4490)
            & (w < 5860)
            & (d["QUAL"] == 0)
            & (d["ERR"] > 0)
            & np.isfinite(d["FLUX"])
        )
        x = C * np.log(w[mask] / 4500) - C * np.arctanh(rv0 / C)
        v = d["FLUX"][mask]
        norm = gaussian_filter1d(v, 45)
        y = np.clip(v / np.maximum(norm, np.median(norm) * 0.05) - 1, -1, 1)
        spec.append(CubicSpline(x, y)(grid))
        rows.append([Path(f).stem, t, rv0, ref.err[j] if t < 2460500 else np.nan])
s = np.array(spec)
r = pd.DataFrame(rows, columns=["adp", "bjd", "initial", "puberr"])
# Leave-one-out 2023 template. Robust 24 equal log-lambda sectors, exclude 2 percent strongest residuals.
base = s[:40].sum(0)
out = []
for j, y in enumerate(s):
    temp = (base - y) / 39 if j < 40 else base / 40
    grad = np.gradient(temp, 0.5)
    diff = y - temp
    good = (abs(diff) < np.quantile(abs(diff), 0.98)) & (abs(grad) < 0.3)
    val = []
    for idx in np.array_split(np.arange(len(y)), 24):
        k = idx[good[idx]]
        val.append(-np.sum(diff[k] * grad[k]) / np.sum(grad[k] ** 2))
    med = np.median(val)
    mad = np.median(abs(val - med)) * 1.4826
    out.append(
        [
            med,
            mad / np.sqrt(24) * 1.253,
            np.mean(np.abs(diff)),
            np.mean(val[:12]) - np.mean(val[12:]),
        ]
    )
r[["delta", "serr", "scatter", "chrom"]] = out
r["velocity"] = r.initial + r.delta
print(r.tail(6).round(5).to_string(index=False))
print(r.head(40).delta.describe())
r.to_csv("template.csv", index=False)
