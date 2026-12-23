"""Render the observed diagnostics and conditional recovery test."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd

from observations import IDS
from orbit import TARGET

INK = "#152e47"
TEAL = "#00756e"
RUST = "#b74a22"
GRAY = "#546a7c"
COLORS = {"A": TEAL, "B": RUST}


def plot(folder, target):
    summary = json.loads((folder/"summary.json").read_text())
    joint = summary["fits"]["joint"]
    visits = pd.read_csv(folder/"gaia_visits.csv")
    align = pd.read_csv(folder/"alignment.csv")
    scan = pd.read_csv(folder/"joint_periods.csv").query("blind")
    best = joint["search"]
    plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": GRAY, "ytick.color": GRAY, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.edgecolor": "#afbec7",
                         "axes.titleweight": "bold", "axes.titlecolor": INK, "axes.titlepad": 13})
    fig, axs = plt.subplots(2, 2, figsize=(13, 8.7))
    fig.subplots_adjust(top=.823, bottom=.132, left=.085, right=.963, wspace=.24, hspace=.57)
    fig.text(.042, .944, "Luhman 16 AB    /    The 214.48-day test", fontsize=20, weight="bold")
    fig.text(.043, .902, "Gaia DR4 and HST relative astrometry     •     "
             + "     /     ".join(f"{h}   {sid}" for h, sid in IDS.items()), color=GRAY, fontsize=11)
    for ax in axs.flat:
        ax.grid(axis="y", color="#e0e7eb", linewidth=.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=3)
    ax = axs[0, 0]
    ax.set_title("Gaia residuals by component", loc="left")
    ax.set_yscale("symlog", linthresh=3)
    ax.set(ylim=(-220, 32), xlabel="Julian year", ylabel="Along-scan residual (mas)")
    ax.set_yticks([-100, -10, -3, 0, 3, 10], labels=["−100", "−10", "−3", "0", "3", "10"])
    for h, color in COLORS.items():
        v = visits[visits.host == h]
        ok = v.inlier >= .5
        ax.scatter(v.year[ok], v.residual[ok], s=19, color=color, alpha=.8, label=h)
        ax.scatter(v.year[~ok], v.residual[~ok], s=42, ec=color, fc="white", lw=1.5)
    ax.legend(frameon=False, ncol=2, loc="upper right", handletextpad=.2, columnspacing=.7)
    row = visits.iloc[visits.residual.abs().argmax()]
    ax.annotate(f"{row.residual:.1f} mas", (row.year, row.residual), xytext=(24, 8),
                textcoords="offset points", color=RUST, arrowprops=dict(arrowstyle="-", color=RUST))
    ax = axs[0, 1]
    ax.set_title("Gaia-only orbit checked against HST", loc="left")
    ax.axhline(0, lw=.8, color=GRAY)
    for coord, c in [("east", INK), ("north", "#8e5999")]:
        ax.scatter(align.year, align[coord]-align["pred_"+coord], s=27, alpha=.75,
                   color=c, label=coord.capitalize())
    ax.set(xlabel="Julian year", ylabel="HST minus prediction (mas)", ylim=(-4.4, 4.4))
    ax.xaxis.set_major_locator(ticker.MultipleLocator(.5))
    ax.xaxis.set_major_formatter(ticker.FormatStrFormatter("%.1f"))
    ax.legend(frameon=False, loc="upper right", ncol=2, handletextpad=.25, columnspacing=.85)
    ax = axs[1, 0]
    ax.set_title("Joint search across both hosts", loc="left")
    for h, color in COLORS.items():
        ax.plot(scan.period_d.to_numpy(), scan["gain_"+h].to_numpy(), lw=1, color=color, alpha=.9)
    ax.set(xscale="log", xlabel="Period (days)", ylabel="Weighted fit improvement",
           xlim=(10, 400), ylim=(0, 21))
    ax.set_xticks([10, 20, 40, 80, 150, TARGET, 400], labels=["10", "20", "40", "80", "150", "214", "400"])
    ax.xaxis.set_minor_locator(ticker.NullLocator())
    ax.axhline(best["threshold_99"], color=INK, ls="--", lw=1)
    ax.text(11, best["threshold_99"]+.5, "99th percentile of visit resamples", fontsize=9)
    ax.axvline(TARGET, lw=1, color=GRAY, ls=":")
    ax.annotate(f'{best["period_d"]:.2f} d', (best["period_d"], best["gain"]),
                xytext=(16, 3), textcoords="offset points", color=TEAL, weight="bold",
                arrowprops=dict(arrowstyle="-", color=TEAL))
    ax = axs[1, 1]
    ax.set_title("Recovery at 214.48 days and 0.1793 Jupiter masses", loc="left", fontsize=11.5)
    labels = ["Gaia\nvisit", "Gaia\nGaussian", "Joint\nvisit", "Joint\nGaussian"]
    for x, name in enumerate(("gaia", "gaia_gaussian", "joint", "joint_gaussian")):
        f = pd.read_csv(folder/f"{name}_recovery.csv")
        for h, color in COLORS.items():
            row = f[(f.period_d == TARGET) & (f.mass_mj == .179275) & (f.host == h)].iloc[0]
            a = x + (-.16 if h == "A" else .16)
            ax.errorbar(a, row.fraction, yerr=[[row.fraction-row.low95], [row.high95-row.fraction]],
                        color=color, fmt="o", ms=6, capsize=3)
            ax.text(a, row.high95+.04, f"{100*row.fraction:.1f}%", color=color, ha="center", fontsize=9)
    ax.set(xlim=(-.5, 3.5), ylim=(-.03, 1), ylabel="Correct host and frequency")
    ax.set_xticks(range(4), labels=labels)
    ax.yaxis.set_major_formatter(ticker.PercentFormatter(1))
    fig.text(.042, .048, "Open circles mark visits with inlier probability below 0.5. The residual scale is linear within ±3 mas and logarithmic outside.", color=GRAY, fontsize=9.5)
    fig.text(.042, .024, f"Simulations hold the binary derivatives and weights fixed. Each point uses {summary['draws_per_cell']} trials with a 95% Wilson interval.", color=GRAY, fontsize=9.5)
    target.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(target, dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("joint_fit"))
    parser.add_argument("--out", type=Path, default=Path("joint_fit/diagnostics.png"))
    args = parser.parse_args()
    plot(args.input, args.out)
