"""Astrometric search and injection recovery summary using saved tables."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

from satellite import HOSTS

INK = "#18334b"
SLATE = "#486177"
TEAL = "#007d75"
RUST = "#ac4720"


def plot(out):
    info = json.loads((out/"search.json").read_text())
    p = pd.read_csv(out/"periodogram.csv")
    peaks = pd.read_csv(out/"peaks.csv")
    rec = pd.read_csv(out/"recovery.csv")
    limits = pd.read_csv(out/"limits.csv")
    cutoff = info["wild"]["threshold_99"]
    cmap = LinearSegmentedColormap.from_list("fractions", ["#f1f5f8", "#acdcd5", "#3aac9c", "#00535a"])
    plt.rcParams.update({"font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#c6d4db", "text.color": INK, "xtick.color": SLATE,
                         "ytick.color": SLATE, "axes.labelcolor": SLATE, "axes.titlecolor": INK})
    fig, ax = plt.subplots(2, 2, figsize=(13.1, 9.2), gridspec_kw={"height_ratios": [1, 1.25]})
    fig.subplots_adjust(left=.085, right=.963, top=.821, bottom=.20, wspace=.23, hspace=.505)
    fig.text(.083, .944, "EPSILON INDI    /    GAIA DR4 + VLT/NACO     •     1–300 DAYS",
             color=TEAL, weight="bold")
    fig.text(.083, .89, "Neither component clears the 1% global false-alarm threshold",
             weight="bold", fontsize=18.5)
    for j, h in enumerate(HOSTS):
        a = ax[0, j]
        a.set_title(f"{h}    ·    Circular orbit search", loc="left", weight="bold", pad=11)
        a.tick_params(length=0, pad=6)
        a.grid(axis="y", lw=.7, color="#e2e8ec")
        a.set_axisbelow(True)
        r = peaks[(peaks.host == h) & (peaks["rank"] == 1)].iloc[0]
        a.axvspan(info["stability"][h]["period_d"], 300, color="#f8eae1", zorder=-4)
        # Keep the highest observed statistic in each log bin for legibility.
        bins = np.floor(np.log(p.period_d)/np.log(300)*550)
        d = p.loc[p.groupby(bins)[h].idxmax()].sort_values("period_d")
        a.vlines(d.period_d.to_numpy(), 0, d[h].to_numpy(), lw=.95, color=TEAL if j == 0 else "#476f9a")
        a.axhline(cutoff, ls="--", lw=1.4, color=RUST)
        a.text(270, cutoff+.55, f"Global 1%  ·  {cutoff:.2f}", ha="right", fontsize=9.5, color=RUST)
        a.scatter(r.grid_day, r.gain, color=RUST, edgecolors="white", zorder=5, s=53)
        a.annotate(f"{r.refined_day:.3f} d   ·   FAP {r.wild_global_fap:.1%}",
                   (r.grid_day, r.gain), xytext=(2.6, 12.9 if j == 0 else 11.6), color=INK,
                   weight="bold", arrowprops=dict(arrowstyle="-", color=SLATE, lw=1))
        a.set(xlim=(1, 300), ylim=(0, 18), xscale="log", xlabel="Trial period (days)",
              ylabel="Improvement in χ²")
        a.set_xticks([1, 3, 10, 30, 100, 300], labels=["1","3","10","30","100","300"])
        a.minorticks_off()
        a = ax[1, j]
        a.set_title(f"{h}    ·    Correct host and period recovered", loc="left", weight="bold", pad=11)
        table = rec[(rec.host == h) & (rec.noise == "wild")].pivot(index="mass_mj", columns="period_d", values="recovery")
        im = a.imshow(table.to_numpy(), cmap=cmap, origin="lower", vmin=0, vmax=1, aspect="auto")
        a.set_xticks(np.arange(len(table.columns)), labels=[f"{x:g}" for x in table.columns])
        a.set_yticks(np.arange(len(table.index)), labels=[f"{x:g}" for x in table.index], fontsize=8)
        a.set_xticks(np.arange(len(table.columns)-1)+.5, minor=True)
        a.set_yticks(np.arange(len(table.index)-1)+.5, minor=True)
        a.grid(which="minor", lw=.6, color="white")
        a.tick_params(which="both", length=0)
        a.set(xlabel="Injected period (days)", ylabel="Companion mass (Jupiter masses)")
        for branch, dx, marker, col in [("wild", -.13, "o", "white"), ("gaussian", .13, "^", "#f3ad53")]:
            t = limits[(limits.host == h) & (limits.noise == branch)].dropna(subset=["m90_mj"])
            ix = table.columns.get_indexer(t.period_d)
            iy = table.index.get_indexer(t.m90_mj)
            a.scatter(ix+dx, iy, color=col, edgecolors=INK, lw=.65, marker=marker, s=41,
                      label=("Bootstrap" if branch == "wild" else "Gaussian") + " 90% mass")
    bar = fig.colorbar(im, cax=fig.add_axes([.085, .102, .32, .015]), orientation="horizontal")
    bar.ax.xaxis.set_major_formatter(PercentFormatter(1, 0))
    bar.ax.tick_params(length=0, labelsize=9)
    ax[1,1].legend(loc="upper center", bbox_to_anchor=(.5, -.21), ncol=2, frameon=False,
                   handletextpad=.3, fontsize=10)
    fig.text(.085, .03, "Shading above marks periods beyond the prograde stability estimate. "
             f"Each cell shows {int(rec.trials.iloc[0])} injections with resampled residuals. A missing marker means recovery stayed below 90%.",
             fontsize=9, color=SLATE)
    fig.savefig(out/"satellites.png", dpi=155)
    plt.close(fig)
