"""Observed HGCA anomaly, conditional orbital templates and image simulations."""
import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from figure import read, INK, BLUE, RUST, TEAL, LIGHT

SLATE = "#50697e"


def make(out):
    meta = json.loads((out / "hgca.json").read_text())
    obs = np.array(meta["observed_east_north_masyr"])
    C = np.array(meta["covariance"])
    rows = {r["orbit"]: r for r in read(out / "hgca_checks.tsv") if r["response"] == "A_A"}
    sims = [r for r in read(out / "hgca_blend.tsv") if r["psf"] == "matched"]
    plt.rcParams.update(
        {
            "font.size": 10.3,
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#a2b3c1",
            "xtick.color": SLATE,
            "ytick.color": SLATE,
            "axes.titlepad": 13,
            "axes.titlesize": 12.3,
            "axes.titleweight": "bold",
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.6, 6.1))
    fig.subplots_adjust(left=0.09, right=0.966, top=0.752, bottom=0.234, wspace=0.26)
    fig.text(
        0.046, 0.917, "HD 41004   /   Can blending bias the proper motion?", size=20, weight="bold"
    )
    fig.text(
        0.046,
        0.854,
        "Gaia EDR3 minus the Hipparcos–Gaia average   •   Motion in milliarcseconds per year",
        size=11.8,
        color=SLATE,
    )
    for ax in [a, b]:
        ax.tick_params(length=3)
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=0.8, color=LIGHT)
    a.set_title("Catalogue measurement and orbit predictions", loc="left")
    a.axvline(0, lw=0.8, c=LIGHT)
    angle = np.linspace(0, 2 * np.pi, 301)
    for p, c in [(0.95, "#d5f0ed"), (0.68, "#9ad9d0")]:
        border = obs[:, None] + np.sqrt(-2 * np.log(1 - p)) * np.linalg.cholesky(C) @ np.array(
            [np.cos(angle), np.sin(angle)]
        )
        a.fill(*border, color=c, zorder=2)
    a.scatter(*obs, s=58, color=TEAL, zorder=4)
    a.annotate(
        "HGCA", obs, xytext=(-10, -18), textcoords="offset points", color=TEAL, weight="bold"
    )
    for tag, offset in [
        ("fixed", (-7, -18)),
        ("moderate", (5, 6)),
        ("free", (6, 4)),
        ("long", (-7, -17)),
    ]:
        key = "scan_primary_" + tag
        r = rows[key]
        x, y = float(r["pred_east"]), float(r["pred_north"])
        sim = next(
            r
            for r in sims
            if r["orbit"] == key and r["model"] == "single" and float(r["B_over_A"]) == 0.05625
        )
        u, v = x + float(sim["delta_east_masyr"]), y + float(sim["delta_north_masyr"])
        a.annotate(
            "",
            (u, v),
            xytext=(x, y),
            arrowprops=dict(arrowstyle="-|>", lw=1.45, color=RUST, shrinkB=0, mutation_scale=13),
        )
        a.scatter(x, y, s=50, color=BLUE, edgecolor="white", lw=0.8, zorder=4)
        a.annotate(
            f'{float(r["P_d"]):,.0f} d',
            (x, y),
            xytext=offset,
            textcoords="offset points",
            color=BLUE,
            weight="bold",
            ha="right" if offset[0] < 0 else "left",
        )
    a.set(
        xlim=(-1.9, 0.47),
        ylim=(-0.56, 1.04),
        xlabel="East component (mas/yr)",
        ylabel="North component (mas/yr)",
    )
    b.set_title("Simulated shift from light of the secondary", loc="left")
    b.axhline(0, color=INK, lw=0.9, alpha=0.7)
    for name, label, color, marker, dx in [
        ("single", "One source", RUST, "o", -0.065),
        ("fixed_pair", "Two sources, fixed B/A", BLUE, "s", 0.065),
    ]:
        selection = [s for s in sims if s["orbit"] == "scan_primary_fixed" and s["model"] == name]
        z = np.arange(3) + dx
        v = np.array([float(row["delta_east_masyr"]) for row in selection])
        limits = np.array(
            [[float(row["thin_east_p" + p]) for row in selection] for p in ["10", "90"]]
        )
        b.errorbar(
            z,
            v,
            yerr=[v - limits[0], limits[1] - v],
            capsize=4,
            fmt=marker,
            ms=7,
            elinewidth=1.6,
            c=color,
            label=label,
        )
        if name == "single":
            for i in range(3):
                b.annotate(
                    f"{v[i]:+.2f}".replace("-", "−"),
                    (z[i], v[i]),
                    xytext=(9, -3),
                    textcoords="offset points",
                    color=color,
                    weight="bold",
                )
    b.set_xlim(-0.46, 2.58)
    b.set_ylim(-0.99, 0.41)
    b.set_xticks(range(3))
    b.set_xticklabels(["3.50%", "5.625%", "7.50%"])
    b.set_xlabel("True B/A light ratio in synthetic images")
    b.set_ylabel("Eastward bias (mas/yr)")
    b.legend(loc="lower left", frameon=False, fontsize=9.7)
    fig.text(
        0.046,
        0.112,
        "Green shows the 68% and 95% catalogue ellipses. Blue points assume both missions follow A. Arrows add a simulated one-source bias at B/A = 5.625%.",
        size=9.4,
        color=SLATE,
    )
    fig.text(
        0.046,
        0.068,
        "The right panel uses the 963-day orbit and matched image profiles. Whiskers span the middle 80% after varying pixel positions and omitting 8 of 40 predicted visits.",
        size=9.4,
        color=SLATE,
    )
    fig.savefig(out / "proper_motion.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--out", type=Path, default=Path("followup"))
    make(cli.parse_args().out)
