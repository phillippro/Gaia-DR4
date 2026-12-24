"""Private comparison figure for HD 4113 C."""
import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np
from gravity import BASE

NAVY = "#152f45"
GREY = "#506579"
TEAL = "#007569"
RED = "#af3048"
GOLD = "#ad5c1c"


def read(path):
    return json.loads((BASE / path).read_text())


def main():
    prior = read("../shared/posterior.json")
    results = [read(c + "/posterior.json") for c in ("nohip", "local", "global")]
    hold = read("nohip/checks.json")["heldout_hip"]["1.2"]
    data = [prior] + results
    labels = [
        "Earlier fit without GRAVITY",
        "GRAVITY, no Hipparcos",
        "GRAVITY + local tie",
        "GRAVITY + all-sky tie",
    ]
    colors = [GREY, GOLD, "#3b6894", TEAL]
    plt.rcParams.update(
        {
            "font.size": 11,
            "text.color": NAVY,
            "axes.labelcolor": GREY,
            "xtick.color": GREY,
            "ytick.color": GREY,
        }
    )
    fig = plt.figure(figsize=(13.3, 7.7))
    fig.text(
        0.055,
        0.925,
        "HD 4113 C    /    GRAVITY changes the orbit orientation",
        weight="bold",
        fontsize=21,
    )
    fig.text(
        0.055,
        0.872,
        "Every fit includes Gaia DR4 transits, seven radial-velocity groups and two SPHERE epochs.",
        fontsize=12,
        color=GREY,
    )
    for key, y0, lim, ticks, title in [
        ("i_C", 0.54, (79, 101), [80, 85, 90, 95, 100], "Inclination of C  (degrees)"),
        ("m_C", 0.186, (54.85, 60.25), [55, 56, 57, 58, 59, 60], "Mass of C  (Jupiter masses)"),
    ]:
        ax = fig.add_axes([0.212, y0, 0.32, 0.232])
        ax.set_title(title, loc="left", fontsize=13, weight="bold", pad=12)
        for y, (d, col) in enumerate(zip(data, colors)):
            q = d["stats"][key]["q"]
            ax.plot(q[::4], [y, y], color=col, lw=1.6)
            ax.plot(q[1::2], [y, y], color=col, lw=6, solid_capstyle="round")
            ax.scatter(q[2], y, color=col, edgecolor="white", lw=1.1, s=74, zorder=5)
        ax.set_yticks(range(4), labels=labels, fontsize=10.2)
        ax.set_xticks(ticks)
        ax.set_xlim(lim)
        ax.set_ylim(3.48, -0.46)
        ax.grid(axis="x", color="#dce5ec", lw=0.7)
        if key == "i_C":
            ax.axvline(90, color="#748799", ls="--", lw=1.2)
        ax.tick_params(length=0, pad=6)
        for s in ax.spines.values():
            s.set_visible(False)
    ax = fig.add_axes([0.626, 0.195, 0.325, 0.57])
    ax.set_aspect("equal", adjustable="box")
    ax.set_title("Hipparcos minus predicted position", loc="left", pad=17, weight="bold", fontsize=13)
    mu = np.array(hold["mean"][:2])
    cov = np.array(hold["covariance"])[:2, :2]
    eig, vec = np.linalg.eigh(cov)
    phi = np.degrees(np.arctan2(*vec[::-1, 1]))
    for p, alpha in [(0.95, 0.09), (0.68, 0.20)]:
        size = 2 * np.sqrt(-2 * np.log(1 - p) * eig[::-1])
        ax.add_patch(Ellipse(mu, *size, angle=phi, fc=RED, alpha=alpha, ec=RED))
    ax.plot([0, mu[0]], [0, mu[1]], lw=1.2, c=GREY, ls="--")
    ax.plot(*mu, "o", ms=8, c=RED)
    ax.annotate(
        f"{np.linalg.norm(mu):.1f} mas",
        mu,
        xytext=(10, -1),
        textcoords="offset points",
        c=RED,
        fontsize=13,
        weight="bold",
    )
    ax.scatter(0, 0, c=TEAL, marker="+", s=160, lw=2.4, zorder=5)
    ax.annotate("Agreement", (0, 0), xytext=(-72, -18), textcoords="offset points", c=TEAL)
    ax.set_xlim(-7.9, 2)
    ax.set_ylim(-1.7, 8.2)
    ax.set_axisbelow(True)
    ax.grid(color="#dce5ec", lw=0.7)
    ax.set_xlabel("East offset (mas)", labelpad=6)
    ax.set_ylabel("North offset (mas)", labelpad=3)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    fig.text(
        0.055,
        0.081,
        "Dots and bars show medians and central 68% and 95% intervals. The dashed vertical line marks an edge-on orbit.",
        color=GREY,
        fontsize=10.4,
    )
    fig.text(
        0.055,
        0.044,
        "The position check withholds Hipparcos. Shading shows approximate 68% and 95% error ellipses including frame uncertainty and 1.2 mas extra scan noise.",
        color=GREY,
        fontsize=10,
    )
    fig.savefig(BASE / "comparison.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    main()
