"""Show observed speckle positions, profile fits and a separate design experiment."""
import argparse
from datetime import date
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from figure import INK, BLUE, RUST, TEAL, LIGHT, read

SLATE = "#50697e"


def make(out):
    src = read(out / "speckle_sources.tsv")
    prof = read(out / "inclination.tsv")
    design = {(r["program"], r["scenario"]): r for r in read(out / "cadence.tsv")}
    four = {
        (r["program"], int(r["degree"])): float(r["balanced"])
        for r in read(out / "period_confusion.tsv")
    }
    chord = json.loads((out / "speckle.json").read_text())["chord"]
    plt.rcParams.update(
        {
            "font.size": 10,
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#a2b3c1",
            "xtick.color": SLATE,
            "ytick.color": SLATE,
            "axes.titlepad": 12,
            "axes.titlesize": 12.4,
            "axes.titleweight": "bold",
        }
    )
    fig, ((rho, inc), (vis, acc)) = plt.subplots(2, 2, figsize=(12.6, 9.2))
    fig.subplots_adjust(left=0.095, right=0.963, bottom=0.132, top=0.825, hspace=0.85, wspace=0.29)
    fig.text(
        0.046, 0.949, "HD 41004   /   What would resolve the orbit?", fontsize=20, weight="bold"
    )
    fig.text(
        0.046,
        0.896,
        "OBSERVATIONS     Two extra speckle epochs and a shared binary orbit",
        color=BLUE,
        weight="bold",
        fontsize=11.4,
    )
    fig.text(
        0.046,
        0.438,
        "SIMULATION     How often do the velocities identify the right period group across 500–1,600 days?",
        color=TEAL,
        weight="bold",
        fontsize=11.4,
    )
    for a in [rho, inc, acc]:
        a.grid(axis="y", color=LIGHT, lw=0.8)
        a.set_axisbelow(True)
    for a in (rho, inc, vis, acc):
        a.tick_params(length=3)
    t = np.array([float(r["byear"]) for r in src[1:4]])
    s = np.array([float(r["sep_mas"]) for r in src[1:4]])
    pa = np.radians([float(r["trial_PA_deg"]) for r in src[1:4]])
    z = s * np.exp(1j * pa)
    w = np.linspace(0, 1, 100)
    rho.plot(t[0] + w * (t[-1] - t[0]), abs(z[0] + w * (z[-1] - z[0])), lw=1.8, color=BLUE, ls="--")
    value = chord["interpolated_sep_mas"]
    rho.plot([t[1], t[1]], [s[1], value], lw=1.5, color=RUST)
    rho.scatter(t[1], value, facecolor="white", edgecolor=BLUE, lw=1.6, s=55, zorder=3)
    rho.scatter(t, s, color=[BLUE, RUST, BLUE], s=60, zorder=3)
    for xx, yy, cc, offset in zip(t, s, [BLUE, RUST, BLUE], [(6, 6), (-48, -3), (-6, -15)]):
        rho.annotate(
            f"{yy:.1f}",
            (xx, yy),
            xytext=offset,
            textcoords="offset points",
            color=cc,
            weight="bold",
        )
    rho.annotate(
        f"{value:.1f} interpolated",
        (t[1], value),
        xytext=(8, 4),
        textcoords="offset points",
        color=BLUE,
    )
    rho.text(
        t[1] - 0.06,
        (s[1] + value) / 2,
        f"{value-s[1]:.1f} mas",
        color=RUST,
        va="center",
        ha="right",
        weight="bold",
    )
    rho.set_ylim(286, 319)
    rho.set_xlim(2013.51, 2016.17)
    rho.set_xticks(t)
    rho.set_xticklabels(["Sep 2013", "Oct 2014", "Nov 2015"])
    rho.set_ylabel("B−A separation (mas)")
    rho.set_title("The 2014 position misses the interpolated path", loc="left")
    rho.set_xlabel(
        "Straight line in sky coordinates, with the 2013 quadrant flipped", fontsize=9.3, labelpad=9
    )
    for label, color, style, marker, legend in [
        ("student", BLUE, "-", "o", "Separate RV offsets"),
        ("student_link", RUST, "--", "D", "500 m/s offset constraint"),
    ]:
        points = [r for r in prof if r["test"] == label]
        xx = np.array([float(r["folded_deg"]) for r in points])
        yy = np.array([float(r["delta_deviance"]) for r in points])
        inc.plot(
            xx,
            yy,
            ls=style,
            marker=marker,
            markersize=5.5,
            color=color,
            lw=1.8,
            label=legend,
            markerfacecolor="white" if label == "student_link" else color,
        )
        if label == "student":
            for idx, offset in [(0, (-98, 9)), (-1, (14, -1))]:
                inc.annotate(
                    f'{float(points[idx]["A_axis_mas"]):.2f} mas reflex',
                    (xx[idx], yy[idx]),
                    xytext=offset,
                    textcoords="offset points",
                    color=BLUE,
                    weight="bold",
                    fontsize=9.5,
                )
    inc.set_xlim(5, 95)
    inc.set_xticks([10, 30, 45, 60, 75, 90])
    inc.set_ylim(-0.1, 1.24)
    inc.set_xlabel("Folded inclination (degrees) at 963 days", labelpad=8)
    inc.set_ylabel("Change in fitted deviance")
    inc.legend(loc="lower right", bbox_to_anchor=(1, 0.13), fontsize=9, frameon=False)
    inc.set_title("The orbit can tilt with little change in fit", loc="left")

    def decimal(iso):
        d = date.fromisoformat(iso)
        return (
            d.year
            + (d - date(d.year, 1, 1)).days / (date(d.year + 1, 1, 1) - date(d.year, 1, 1)).days
        )

    for name, color, level, title, marker in [
        ("compact6", RUST, 1.0, "Six visits by March 2029", "D"),
        ("extended6", TEAL, 0.0, "Six visits by March 2032", "o"),
    ]:
        times = [decimal(d) for d in design[name, "linear10"]["dates_utc"].split()]
        vis.hlines(level, times[0], times[-1], color=color, lw=1.5)
        vis.scatter(
            times,
            [level] * len(times),
            s=60,
            marker=marker,
            edgecolor="white",
            lw=1.0,
            color=color,
            zorder=3,
        )
        vis.text(2027, level + 0.19, title, color=color, weight="bold")
    vis.set_xlim(2026.83, 2032.4)
    vis.set_ylim(-0.38, 1.62)
    vis.set_yticks([])
    vis.set_xticks(list(range(2027, 2033)))
    vis.ticklabel_format(useOffset=False, axis="x")
    vis.grid(axis="x", color=LIGHT, lw=0.85)
    vis.spines["left"].set_visible(False)
    vis.set_xlabel("Illustrative observing seasons at La Silla", labelpad=8)
    vis.set_title("The same number of visits can span more years", loc="left")
    for name, color, marker in [("compact", RUST, "D"), ("extended", TEAL, "o")]:
        for scenario, style in [("linear10", "-"), ("quadratic20", "--")]:
            count = np.arange(3 if scenario == "linear10" else 4, 7)
            scores = [
                four["three" if k == 3 else name + str(k), 1 if scenario == "linear10" else 2] * 100
                for k in count
            ]
            acc.plot(
                count,
                scores,
                style,
                color=color,
                lw=2,
                marker=marker,
                ms=6,
                mfc=("white" if style == "--" else color),
            )
            acc.text(
                6.085, scores[-1], f"{scores[-1]:.0f}%", color=color, weight="bold", va="center"
            )
    acc.set(xlim=(2.85, 6.62), ylim=(22, 82), xticks=[3, 4, 5, 6], yticks=[25, 35, 45, 55, 65, 75])
    acc.axhline(25, color=SLATE, lw=0.9, ls=":")
    acc.text(2.94, 26.4, "Chance", color=SLATE, fontsize=9)
    acc.set_xlabel("Number of visits", labelpad=8)
    acc.set_ylabel("Correct period group (%)")
    acc.set_title("The longer baseline separates the groups better", loc="left")
    fig.text(
        0.046,
        0.053,
        "Solid lines assume 10 m/s precision and linear drift. Dashed lines allow 20 m/s and quadratic drift. All four groups have equal weight.",
        color=SLATE,
        fontsize=9.8,
    )
    fig.text(
        0.046,
        0.027,
        "Period boundaries are 500, 925, 1,001, 1,300 and 1,600 days. Each simulated case contains a signal. These scores describe period classification.",
        color=SLATE,
        fontsize=9.8,
    )
    fig.savefig(out / "observing_plan.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--out", type=Path, default=Path("followup"))
    make(arg.parse_args().out)
