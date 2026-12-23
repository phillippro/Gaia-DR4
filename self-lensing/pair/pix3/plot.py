"""Compact maps from calibrated matched-filter statistics on the published ephemerides."""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

OUT = Path(__file__).resolve().parent / "results"


def plot():
    family = next(
        (
            font
            for font in ("Noto Sans CJK SC", "Noto Sans CJK JP", "Source Han Sans CN")
            if font in font_manager.get_font_names()
        ),
        None,
    )
    lang = family is not None
    plt.rcParams.update(
        {
            "font.family": ["DejaVu Sans", family] if lang else ["DejaVu Sans"],
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "text.color": "#11374e",
            "axes.labelcolor": "#11374e",
            "axes.edgecolor": "#66818b",
            "xtick.color": "#22465a",
            "ytick.color": "#22465a",
        }
    )
    loc = pd.read_csv(OUT / "localization.csv").set_index("target")
    fig = plt.figure(figsize=(8.1, 4.5), layout=None)
    ax = fig.subplots(1, 2, sharey=True)
    fig.subplots_adjust(left=0.085, right=0.861, bottom=0.217, top=0.895, wspace=0.155)
    cmap = LinearSegmentedColormap.from_list(
        "pulse", ["#263858", "#315975", "#168580", "#71b8a2", "#e1ebbf", "#f9df90"]
    )
    for axis, key, tic in zip(ax, "AB", [63082902, 52869343]):
        r = loc.loc[key]
        im = np.load(OUT / f"difference_{key}.npz")
        x = im["sky_axis_arcsec"]
        m = axis.imshow(
            im["sky_score"],
            extent=[x[0] - 1, x[-1] + 1, x[0] - 1, x[-1] + 1],
            origin="lower",
            cmap=cmap,
            vmin=-3,
            vmax=8.5,
            interpolation="bilinear",
        )
        n = pd.read_csv(OUT / "neighbors.csv").query("target==@key")
        axis.scatter(
            n.east, n.north, s=27, edgecolor="#193143", facecolor="none", lw=1.8
        )
        axis.scatter(
            n.east, n.north, s=27, edgecolor="white", facecolor="none", lw=0.85
        )
        axis.add_patch(
            Circle((0, 0), r.rad95_as, edgecolor="#403548", ls="--", lw=1.1, fill=False)
        )
        axis.plot(0, 0, "+", ms=13, color="#193143", mew=1.7)
        axis.plot(r.east, r.north, "o", ms=5.5, color="#c23c1e", mec="white", mew=0.6)
        axis.set_xlim(32, -32)
        axis.set_ylim(-32, 32)
        axis.set_xticks([30, 15, 0, -15, -30])
        axis.set_yticks([-30, -15, 0, 15, 30])
        axis.set_title(
            f"{key}   TIC {tic}", loc="left", weight="bold", fontsize=12, pad=7
        )
        axis.set_title(
            f"{r.offset_as:.1f}″ / {r.rad95_as:.1f}″",
            loc="right",
            color="#006b65",
            fontsize=10.2,
            pad=7,
        )
        axis.tick_params(length=3, pad=3)
    ax[0].set_ylabel("北向偏移 (″)" if lang else "North offset (arcsec)")
    fig.text(
        0.472, 0.137, "东向偏移 (″)" if lang else "East offset (arcsec)", ha="center"
    )
    bar = fig.colorbar(
        m, cax=fig.add_axes([0.889, 0.242, 0.019, 0.631]), ticks=[-2, 0, 2, 4, 6, 8]
    )
    bar.outline.set_visible(False)
    bar.set_label("像素匹配分数" if lang else "Matched score", rotation=90, labelpad=6)
    proxies = [
        Line2D([], [], marker="+", mew=1.8, markersize=11, c="#193143", ls=""),
        Line2D([], [], marker="o", ms=6, c="#c23c1e", ls=""),
        Line2D([], [], ls="--", c="#403548", lw=1.3),
        Line2D([], [], marker="o", c="#22465a", mfc="none", ls=""),
    ]
    labels = (
        ["目标位置", "增亮峰", "注入偏移的 95% 分位数", "Gaia 邻星"]
        if lang
        else ["Target", "Peak", "95th percentile injected offset", "Gaia neighbor"]
    )
    fig.legend(
        proxies,
        labels,
        loc="lower center",
        ncol=4,
        frameon=False,
        bbox_to_anchor=(0.5, 0.012),
        columnspacing=1.2,
        handletextpad=0.6,
    )
    fig.savefig(
        OUT / "localization.png", dpi=245, bbox_inches="tight", pad_inches=0.045
    )
    plt.close(fig)


if __name__ == "__main__":
    plot()
