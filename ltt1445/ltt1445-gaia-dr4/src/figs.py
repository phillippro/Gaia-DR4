import numpy as np, pandas as pd, matplotlib.pyplot as plt
from view import *
from summary import *

navy = "#143653"
teal = "#008682"
gold = "#da692c"
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.edgecolor": "#ccdae0",
        "text.color": navy,
        "ytick.color": navy,
        "xtick.color": navy,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def save(n):
    plt.tight_layout()
    plt.savefig(n + ".png", dpi=190, bbox_inches="tight")
    plt.close()


d = pd.read_csv("frames.csv")
fig, axs = plt.subplots(2, 2, figsize=(7.6, 4.7))
cmap = plt.colormaps["inferno"].copy()
cmap.set_bad("#68c4cd")
crops = {}
for a, pre in zip(
    axs.flat,
    [
        "n6nb24ux",
        "iej",
        "jw02512020001_02101_00001_nrcb1",
        "jw02512922001_02101_00003_nrcb1",
    ],
):
    row = d[d.file.str.startswith(pre)].iloc[0]
    h, im, w, time0, xy = load(row.file)
    x, y = int((row.xB + row.xC) / 2), int((row.yB + row.yC) / 2)
    radius = 45 if pre.startswith("jw") else (19 if pre.startswith("n") else 31)
    s = im[y - radius : y + radius, x - radius : x + radius]
    crops[row.file] = s
    a.imshow(
        np.arcsinh(s / np.nanpercentile(abs(s), 55)),
        origin="lower",
        extent=[x - radius - 0.5, x + radius - 0.5, y - radius - 0.5, y + radius - 0.5],
        cmap=cmap,
        aspect="equal",
    )
    a.set_title(str(int(row.year)) + "    " + h[0].header["FILTER"])
    a.set_xticks([])
    a.set_yticks([])
    for k in "BC":
        a.text(
            row["x" + k],
            row["y" + k] + radius * 0.33,
            k,
            color="white",
            ha="center",
            weight="bold",
        )
np.savez_compressed("crops.npz", **crops)
save("pixels")
fig, axs = plt.subplots(2, 1, figsize=(8, 3.8), sharex=True)
k = i == 0
D0 = D[k]
v = z[k]
r = np.loadtxt("residuals.txt")[k, -1]
linear = v - D0 @ np.linalg.lstsq(D0, v, rcond=None)[0]
for a, u, tag in zip(axs, [linear, r], ["5-parameter fit", "Three-body fit"]):
    a.axhline(0, color="#98aabb", lw=0.8)
    a.errorbar(
        t[k] + 2017.5,
        u,
        yerr=err[k],
        color=teal if a == axs[1] else navy,
        fmt=".",
        lw=0.8,
    )
    a.set_ylabel("AL (mas)")
    a.set_title(tag, loc="left", fontsize=10)
axs[-1].set_xlabel("Year")
save("al")
fig, axs = plt.subplots(1, 2, figsize=(8, 2.9))
for name, color, label in [
    ("blindP", gold, "Curvature withheld"),
    ("mainP", teal, "Full fit"),
]:
    g = force(draws(name))
    axs[0].hist(
        np.linalg.norm(g, axis=1),
        np.linspace(0.57, 1, 65),
        density=True,
        histtype="step",
        color=color,
        label=label,
        lw=2,
    )
axs[0].axvline(0.849525, color=navy, ls="--", label="Catalogue")
axs[0].legend(frameon=False, fontsize=8)
axs[0].set_xlabel("Acceleration (mas / yr²)")
axs[0].set_ylabel("Density")
for name, color, label in [("mainP", teal, "P"), ("mainN", gold, "N")]:
    vals = np.array([elements(e) for e in draws(name)[::8]])
    axs[1].scatter(vals[:, 2], vals[:, 1], c=color, s=3, alpha=0.4, label=label)
axs[1].set_xscale("log")
axs[1].set_xlim(230, 2e4)
axs[1].set_xlabel("Outer period (yr)")
axs[1].set_ylabel("Outer eccentricity")
axs[1].legend(frameon=False)
save("post")
fig, ax = plt.subplots(figsize=(8, 2.4))
u = np.loadtxt("period.csv", delimiter=",").reshape(130, 21, 4)
ax.plot(u[:, 0, 0], u[:, :, 3].max(1), color=navy, lw=2)
ax.axhline(16.2676, color=gold, ls="--", label="Global 5% threshold")
ax.set_xlabel("Trial period (yr)")
ax.set_ylabel("Δχ²")
ax.set_ylim(0, 20)
ax.legend(frameon=False)
save("period")
