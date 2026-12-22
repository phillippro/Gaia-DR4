"""Optional figure regeneration (matplotlib). Uses signed residuals in the released CSV."""

import argparse
import csv
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter


def make(source, output):
    with source.open() as f:
        rows = list(csv.DictReader(f))
    fig, axs = plt.subplots(2, 2, figsize=(10, 5.95), sharex=True)
    fig.subplots_adjust(
        left=0.081, right=0.985, top=0.897, bottom=0.145, wspace=0.19, hspace=0.30
    )
    groups = [("nss", "NSS", "#18608a", "o"), ("oo", "OpenOrbit", "#d27824", "^")]
    for i, (ax, desc, key, limit, ticks) in enumerate(
        zip(
            axs.flat,
            [
                "Period  |ΔP/P|  (%)",
                "Eccentricity  |Δe|",
                "Photocentre  |Δa₀/a₀|  (%)",
                "Inclination  |Δi|  (deg)",
            ],
            ["dP_pct", "de", "da_pct", "di_deg"],
            [5, 0.1, 10, 5],
            [
                [0.001, 0.01, 0.1, 1, 10, 100],
                [0.0001, 0.001, 0.01, 0.1, 1],
                [0.01, 0.1, 1, 10, 100],
                [0.01, 0.1, 1, 10],
            ],
        )
    ):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(0.08, 90)
        ax.axvspan(0.08, 2, color="#f4f6f8")
        ax.axvline(2, ls="--", color="#69838b", lw=1)
        ax.axhline(limit, color="#bb464b", ls=(0, (4, 3)), lw=1.2)
        for ref, name, color, mark in groups:
            x = np.array(
                [float(r[ref + "_cycles"]) for r in rows if r[ref + "_cycles"]]
            )
            y = np.array(
                [
                    abs(float(r["base_" + ref + "_" + key]))
                    for r in rows
                    if r[ref + "_cycles"]
                ]
            )
            ax.scatter(
                x,
                y,
                marker=mark,
                s=13 if ref == "nss" else 17,
                alpha=0.69,
                facecolor=color,
                edgecolor="white",
                linewidth=0.26,
                label=f"{name}  (n={len(x)})",
            )
        ax.set_title(
            desc, loc="left", fontsize=11.5, weight="bold", color="#183b51", pad=6
        )
        ax.xaxis.set_major_locator(FixedLocator([0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50]))
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, i: f"{x:g}"))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, i: f"{y:g}"))
        ax.tick_params(axis="both", labelsize=9, colors="#43596b", length=3)
        ax.tick_params(which="minor", length=0)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dce5e7", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
        for side in ["left", "bottom"]:
            ax.spines[side].set_color("#c9d5da")
    handles, labels = axs[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        ncol=2,
        frameon=False,
        fontsize=11,
        markerscale=1.9,
    )
    fig.supxlabel(
        "Observed time span / catalogue period   (cycles)",
        y=0.042,
        fontsize=11,
        color="#163c51",
    )
    fig.savefig(output, dpi=210)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--source",
        type=Path,
        default=Path(__file__).with_name("orbit_comparison_197.csv"),
    )
    p.add_argument("--out", type=Path, required=True)
    opts = p.parse_args()
    make(opts.source, opts.out)
