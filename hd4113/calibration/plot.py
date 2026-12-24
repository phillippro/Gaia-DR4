"""Rebuild the two public figures from the tabulated Gaia diagnostics and simulations."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
import numpy as np

INK, MUTED = "#153048", "#4d6170"
BLUE, TEAL, GOLD, PURPLE = "#175da2", "#008069", "#bf5d14", "#7957a5"
CASES = [("independent30", "Independent 30 μas", BLUE),
         ("shared30", "Shared 30 μas", TEAL),
         ("independent60", "Independent 60 μas", GOLD),
         ("independent100", "Independent 100 μas", PURPLE)]
plt.rcParams.update({"font.size": 10.5, "axes.titlesize": 13, "axes.titleweight": "bold",
                     "axes.titlepad": 12, "axes.labelpad": 7, "text.color": INK,
                     "axes.labelcolor": INK, "axes.edgecolor": "#b7c7cf",
                     "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "axes.axisbelow": True})


def read(folder, name):
    return np.genfromtxt(folder / (name+".tsv"), delimiter="\t", names=True, dtype=None,
                         encoding="utf-8")


def header(fig, title, subtitle):
    fig.text(.075, .948, title, weight="bold", fontsize=20)
    fig.text(.075, .905, subtitle, fontsize=11.5, color=MUTED)


def grid(ax):
    ax.grid(axis="y", color="#dbe4e9", linewidth=.7)


def summary(folder):
    profiles = read(folder, "profiles")
    recovery = read(folder, "recovery")
    edge = read(folder, "edgeon")
    obs = json.loads((folder/"summary.json").read_text())["observed"]
    fig = plt.figure(figsize=(12.4, 8.5))
    header(fig, "HD 4113 b    |    How well does Gaia constrain the inclination?",
           "Fixed radial-velocity orbit  •  77 Gaia DR4 transits  •  Node and ten linear terms refitted at each inclination")
    gs = fig.add_gridspec(2, 2, left=.075, right=.97, bottom=.105, top=.81, hspace=.58, wspace=.25)
    a, b, c = fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    for ax in [a, b, c]:
        grid(ax)
    a.set_title("Observed inclination profiles", loc="left")
    a.axhline(3.84, color=MUTED, ls="--", lw=1)
    a.axvline(6.5, color="#85959f", ls=":", lw=1.5)
    a.text(5.8, 14, "6.5°", ha="right", color=MUTED)
    a.text(42, 4.27, "3.84 reference", ha="center", va="bottom", color=MUTED, fontsize=9.5)
    for name, label, color in CASES:
        a.plot(profiles["i_deg"], profiles[name], label=label, color=color, lw=2.2)
        a.plot(obs[name]["i_deg"], 0, "o", ms=5, color=color, clip_on=False)
        r = recovery[recovery["case"] == name]
        b.plot(r["i_deg"], r["power_1pct"], "o-", color=color, lw=1.7, ms=4.8)
    a.set(xlim=(0, 180), xticks=np.arange(0, 181, 15), ylim=(-.35, 16.25),
          xlabel="Inclination (degrees)", ylabel="Profile Δχ²")
    a.legend(ncol=4, loc="lower right", bbox_to_anchor=(1.015, 1.02), fontsize=10)
    b.set_title("Detection power at a 1% false-alarm rate", loc="left")
    b.set(xlim=(0, 180), xticks=np.arange(0, 181, 30), ylim=(-.03, 1.05),
          xlabel="Injected inclination (degrees)", ylabel="Fraction above threshold")
    b.yaxis.set_major_formatter(PercentFormatter(1, 0))
    c.set_title("Could an edge-on orbit fit this poorly?", loc="left")
    for name, label, color in CASES[:2]:
        r = edge[(edge["case"] == name) & (edge["node_start_deg"] != "all")]
        c.plot(r["node_start_deg"].astype(float)+15, r["rate"], "o-", color=color, lw=1.7, ms=5)
    c.axhline(.05, color=MUTED, ls="--", lw=1)
    c.set(xlim=(0, 360), xticks=np.arange(0, 361, 60), ylim=(0, .13),
          xlabel="Injected node (degrees, 30° bins)", ylabel="Fraction with Δχ² ≥ observed")
    c.yaxis.set_major_formatter(PercentFormatter(1, 0))
    fig.text(.075, .022, "Bottom panels use synthetic orbits at the observed scan times. The 3.84 line is a reference only. Coverage depends on orientation.",
             color=MUTED, fontsize=10)
    fig.savefig(folder/"calibration.png", dpi=160)
    plt.close(fig)


def residuals(folder):
    d = read(folder, "residuals")
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.6), sharey=True)
    fig.subplots_adjust(left=.093, right=.97, bottom=.15, top=.775, hspace=.42, wspace=.12)
    header(fig, "HD 4113 b    |    Along-scan residuals",
           "Observed transits after fitting the 33.5° orbit, position, proper motion, parallax, colour, acceleration and jerk")
    selected = (d["jyear"] >= 2018) & (d["jyear"] < 2019)
    labels, categories = np.unique(d["gates"], return_inverse=True)
    jitter = np.zeros(len(d))
    for k in range(len(labels)):
        h = categories == k
        jitter[h] = np.random.default_rng(4113+k).uniform(-.12, .12, h.sum()) if h.sum() > 1 else 0
    panels = [(d["jyear"], "Julian year"), (d["angle_deg"], "Scan position angle (degrees)"),
              (categories+jitter, "CCD gates within each transit"), (d["colour"], "Weighted colour factor")]
    for j, (ax, (x, xlabel)) in enumerate(zip(axes.flat, panels)):
        grid(ax)
        ax.axhline(0, color=MUTED, lw=1)
        for h, color in [(~selected, BLUE), (selected, GOLD)]:
            ax.scatter(x[h], d["resid_uas"][h], s=31, color=color, edgecolor="white", lw=.5, alpha=.88)
        if j == 2:
            ax.set(xticks=range(len(labels)), xticklabels=[f"{g}   (n = {sum(d['gates']==g)})" for g in labels],
                   xlim=(-.42, len(labels)-.58))
        elif j == 1:
            ax.set(xlim=(-4, 364), xticks=np.arange(0, 361, 60))
        elif j == 0:
            ax.ticklabel_format(useOffset=False, style="plain", axis="x")
        ax.set(xlabel=xlabel, ylim=(-135, 135), yticks=[-100, -50, 0, 50, 100])
        if j in [0, 2]:
            ax.set_ylabel("Residual (μas)")
    fig.legend(handles=[Line2D([], [], marker="o", linestyle="", color=color, label=name)
                        for color, name in [(BLUE, "Other years"), (GOLD, "2018")]],
               loc="upper left", bbox_to_anchor=(.075,.885), ncol=2, handletextpad=.3)
    fig.text(.075, .03, "Each point represents one transit with a 30 μas independent noise floor. Horizontal offsets in the gate panel separate overlapping points.",
             fontsize=10, color=MUTED)
    fig.savefig(folder/"residuals.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=Path("work/run"))
    folder = parser.parse_args().folder
    summary(folder)
    residuals(folder)
