"""Draw the two empirical figures from the summary tables."""

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import sys

out = Path(sys.argv[1] if len(sys.argv) > 1 else "results")
ink = "#142D46"
teal = "#046c68"
burnt = "#ad4b25"
plt.rcParams.update(
    {
        "font.size": 10.5,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.labelcolor": ink,
    }
)
df = pd.read_csv(out / "covariance.csv").query("field=='Both' and axis=='joint'")
fig, axs = plt.subplots(1, 2, figsize=(10, 4.42))
fig.subplots_adjust(left=0.12, right=0.99, top=0.84, bottom=0.185, wspace=0.11)
for i, (ax, ch, cap, colour, label) in enumerate(
    zip(
        axs,
        ["AL", "G"],
        [410, 1.12],
        [teal, burnt],
        ["AL covariance (μas²)", "G covariance (mmag²)"],
    )
):
    a = df.pivot(index="ac_lo", columns="dt_lo", values=ch + "_cov").to_numpy()
    cmap = LinearSegmentedColormap.from_list("field", ["#f2f5f8", colour])
    ax.imshow(a, aspect="auto", cmap=cmap, vmin=0, vmax=cap)
    ax.set_title(
        label, loc="left", color=colour, fontsize=13, pad=11, fontweight="bold"
    )
    for (y, x), val in np.ndenumerate(a):
        ax.text(
            x,
            y,
            f"{val:.0f}" if i == 0 else f"{val:.2f}",
            color="white" if val / cap > 0.64 else ink,
            ha="center",
            va="center",
            fontsize=11,
        )
    ax.set_xticks(
        np.arange(6), labels=["0–1", "1–3", "3–10", "10–20", "20–40", "40–61"]
    )
    ax.set_yticks(
        np.arange(6),
        labels=(
            ["0–.025", ".025–.075", ".075–.15", ".15–.30", ".30–.50", ".50–.82"]
            if i == 0
            else [""] * 6
        ),
    )
    ax.set_xticks(np.arange(0.5, 5.8, 1), minor=True)
    ax.set_yticks(np.arange(0.5, 5.8, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.4)
    ax.tick_params(which="both", length=0, pad=7)
    if i == 0:
        ax.set_ylabel("Across-scan separation (deg)", labelpad=6)
    ax.set_xlabel("Absolute AF4 time lag (s)", labelpad=7)
    for sp in ax.spines.values():
        sp.set_visible(False)
fig.savefig(out / "joint.png", dpi=190)
plt.close(fig)
d = pd.read_csv(out / "revisits.csv").query("field=='Both' and days_lo!=0.5")
same = pd.read_csv(out / "covariance.csv").query("field=='Both' and axis=='all'")
d = pd.concat([same, d], ignore_index=True)
fig, axs = plt.subplots(1, 2, figsize=(10, 4.03))
fig.subplots_adjust(left=0.15, right=0.974, top=0.82, bottom=0.147, wspace=0.15)
for i, (ax, ch, colour, label) in enumerate(
    zip(
        axs,
        ["AL", "G"],
        [teal, burnt],
        ["AL covariance (μas²)", "G covariance (mmag²)"],
    )
):
    y = np.arange(len(d))
    x = d[ch + "_cov"].values
    ax.axvline(0, color="#74869b", lw=1, ls="--")
    ax.errorbar(
        x,
        y,
        xerr=np.array([x - d[ch + "_lo"], d[ch + "_hi"] - x]),
        fmt="o",
        c=colour,
        markersize=5,
        capsize=3,
        lw=1.5,
    )
    ax.set_ylim(len(d) - 0.5, -0.5)
    ax.set_yticks(
        y,
        labels=(
            [
                "Same sweep",
                "About 6 h",
                "7–30 d",
                "30–90 d",
                "90–180 d",
                "180–365 d",
                "1–2 yr",
                "Over 2 yr",
            ]
            if i == 0
            else [""] * len(d)
        ),
    )
    ax.grid(axis="y", color="#e2e8ed", lw=0.7)
    ax.set_title(
        label, loc="left", color=colour, fontsize=13, pad=10, fontweight="bold"
    )
    ax.set_axisbelow(True)
    ax.tick_params(which="both", length=0, pad=6)
    for sp in ax.spines.values():
        sp.set_visible(False)
fig.savefig(out / "revisits.png", dpi=190)
plt.close(fig)
