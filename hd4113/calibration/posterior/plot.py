"""Compare the converged joint fit and the otherwise matched fit without Hipparcos."""
import json
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
import numpy as np
from scipy.ndimage import gaussian_filter1d

from model import DIR

NAVY = "#162e44"
GREY = "#516578"
PALETTE = {"shared": "#00776e", "nohip2": "#ca5a25"}
PANELS = [
    ("i_C", "Inclination of C", "degrees", [30, 50, 70, 90, 110, 130, 150], 0.46),
    ("P_C", "Period of C", "years, log scale", [80, 150, 300, 600, 1200, 2400], 0.023),
    ("m_C", "Mass of C", "Jupiter masses", [53, 55, 57, 59, 61, 63, 65], 0.13),
    ("i_b", "Inclination of b", "degrees", [0, 30, 60, 90, 120, 150, 180], 2.3),
    ("m_b", "Mass of b", "Jupiter masses", [1, 2, 3, 4, 5], 0.032),
    ("mutual", "Mutual inclination", "degrees", [0, 30, 60, 90, 120, 150, 180], 2.2),
]


def main():
    draws = {}
    stats = {}
    for case in PALETTE:
        folder = DIR / case
        with np.load(folder / "joint_draws.npz") as z:
            draws[case] = {key: z[key] for key, *_ in PANELS}
        stats[case] = json.loads((folder / "posterior.json").read_text())["stats"]
    plt.rcParams.update(
        {
            "text.color": NAVY,
            "axes.labelcolor": GREY,
            "xtick.color": GREY,
            "font.size": 11,
            "axes.titleweight": "bold",
            "axes.titlesize": 14,
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(13.6, 8.4))
    fig.subplots_adjust(left=0.048, right=0.974, bottom=0.155, top=0.785, hspace=0.67, wspace=0.22)
    fig.text(
        0.047,
        0.93,
        "HD 4113   /   How Hipparcos constrains the two orbits",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.048,
        0.882,
        "Both fits include Gaia DR4, radial velocities and two SPHERE epochs.",
        fontsize=12,
        color=GREY,
    )
    handles = [Line2D([0], [0], color=col, lw=3) for col in PALETTE.values()]
    fig.legend(
        handles,
        ["With Hipparcos", "Without Hipparcos"],
        loc="center right",
        bbox_to_anchor=(0.982, 0.89),
        ncol=2,
        frameon=False,
        handlelength=1.6,
        columnspacing=1.4,
    )
    for ax, (key, title, unit, ticks, width) in zip(axes.flat, PANELS):
        trans = np.log if key == "P_C" else np.asarray
        xx = trans(ticks)
        edges = np.linspace(xx[0], xx[-1], 421)
        centers = (edges[1:] + edges[:-1]) / 2
        curves = {}
        for case in PALETTE:
            values = trans(draws[case][key])
            counts = np.histogram(values, edges)[0]
            curves[case] = gaussian_filter1d(counts.astype(float), width / np.diff(edges)[0]) / len(
                values
            )
        peak = max(y.max() for y in curves.values())
        ax.set_title(title, loc="left", pad=12)
        ax.axhline(0, lw=0.8, color="#a8b9c5")
        if "degrees" == unit:
            ax.axvline(90, color="#8593a0", ls=(0, (3, 4)), lw=1, zorder=0)
        for j, case in enumerate(("nohip2", "shared")):
            col = PALETTE[case]
            y = curves[case] / peak
            ax.fill_between(centers, 0, y, color=col, alpha=0.12)
            ax.plot(centers, y, color=col, lw=2)
            q = trans(stats[case][key]["q"])
            level = -0.26 + j * 0.135
            ax.plot(q[::4], [level] * 2, lw=1.2, color=col)
            ax.plot(q[1::2], [level] * 2, lw=5, color=col, solid_capstyle="round")
            ax.scatter(q[2], level, color=col, edgecolor="white", s=66, zorder=5, linewidth=1.3)
        ax.set_xlim(xx[0], xx[-1])
        ax.set_ylim(-0.345, 1.04)
        ax.set_xticks(xx, labels=ticks, fontsize=10)
        ax.set_xlabel(unit, labelpad=6)
        ax.yaxis.set_major_locator(NullLocator())
        ax.tick_params(axis="x", length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.text(
        0.048,
        0.055,
        "Dots mark medians. Thick and thin bars span the central 68% and 95%. Curves show smoothed densities on a common scale within each panel.",
        color=GREY,
        fontsize=10.3,
    )
    fig.text(
        0.048,
        0.028,
        "Dashed lines mark 90°. The period density is per unit log period. Plots omit remote tails. Intervals use all retained samples.",
        color=GREY,
        fontsize=10.3,
    )
    fig.savefig(DIR / "posterior.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    main()
