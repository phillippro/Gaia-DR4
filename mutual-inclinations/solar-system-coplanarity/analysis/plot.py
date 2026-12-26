"""Regenerate the two-panel summary figure from released tables."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import NullLocator

HERE = Path(__file__).resolve().parent
INK, MUTED, RULE = "#142f48", "#475e71", "#dae1e6"
TEAL, COPPER = "#007871", "#af481f"
LABELS = {
    "Gaussian": "Half-normal",
    "Fisher": "Fisher",
    "Rayleigh": "Rayleigh",
    "Mixture": "Free mixture",
    "Cold": "Cold + warm",
}


def draw(directory):
    cuts = pd.read_csv(directory / "thresholds.csv")
    ref = cuts.query(
        "sample == 'KHL' and tail == 'normal' and prior == 'flat' and cut_deg == 1.25"
    )
    selected = pd.read_csv(directory / "selection.csv")
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.labelcolor": MUTED,
            "text.color": INK,
            "xtick.color": MUTED,
            "ytick.color": INK,
            "axes.edgecolor": RULE,
        }
    )
    fig = plt.figure(figsize=(12, 5.55), facecolor="white")
    fig.text(
        0.046,
        0.927,
        "Does a second population improve predictions?",
        fontsize=19,
        weight="bold",
    )
    fig.text(
        0.047,
        0.867,
        "44 giant-pair hosts   /   KHL source priority   /   Gaussian likelihood tails   /   uniform width priors",
        color=MUTED,
        fontsize=10.5,
    )
    a = fig.add_axes([0.157, 0.237, 0.269, 0.435])
    b = fig.add_axes([0.593, 0.237, 0.358, 0.435])
    for x, title, subtitle in [
        (
            0.046,
            "A    Fraction within 1.25°",
            "Uniform selection • posterior medians and 95% intervals",
        ),
        (
            0.552,
            "B    Sensitivity to detection bias",
            "Held-out log score relative to the half-normal • ±1 SE",
        ),
    ]:
        fig.text(x, 0.778, title, fontsize=13, weight="bold")
        fig.text(x, 0.725, subtitle, color=MUTED, fontsize=9.6)
    for ax in [a, b]:
        ax.spines["left"].set_visible(False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(length=0, pad=7)
        ax.set_axisbelow(True)
    a.set_xscale("log")
    a.set_xlim(0.3, 55)
    a.set_xticks([0.5, 1, 2, 5, 10, 20, 50])
    a.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "50"])
    a.xaxis.set_minor_locator(NullLocator())
    a.set_ylim(-0.5, 4.5)
    a.set_yticks(range(5))
    a.set_yticklabels(list(LABELS.values())[::-1])
    a.grid(axis="x", color=RULE, linewidth=0.7)
    a.set_xlabel("Selected pairs (%)", labelpad=9)
    for i, key in enumerate(LABELS):
        color = {"Mixture": TEAL, "Cold": COPPER}.get(key, INK)
        row = ref.set_index("model").loc[key]
        y = 4 - i
        a.plot(
            [100 * row.F025, 100 * row.F975], [y, y], lw=2.3, c=color, solid_capstyle="round"
        )
        a.scatter([100 * row.F50], [y], s=63, c=color, edgecolor="white", zorder=3)
        a.text(
            1.045,
            y,
            f"{100*row.F50:.2f}%",
            va="center",
            color=color,
            weight="bold",
            transform=a.get_yaxis_transform(),
        )
    b.axhline(0, color=INK, lw=1.1)
    b.grid(axis="y", color=RULE, linewidth=0.7)
    b.set_xlim(-0.45, 4.45)
    for name, shift, color, marker in [
        ("Mixture", -0.09, TEAL, "o"),
        ("Cold", 0.09, COPPER, "D"),
    ]:
        rows = selected[selected.model == name].sort_values("ratio")
        b.errorbar(
            np.arange(len(rows)) + shift,
            rows.dLOO_Gaussian,
            yerr=rows.se_Gaussian,
            fmt=marker,
            color=color,
            capsize=3,
            lw=1.5,
            markersize=6,
            label=LABELS[name],
        )
    b.set_xticks(range(5))
    b.set_xticklabels(["0.25×", "0.5×", "1×", "2×", "4×"])
    b.set_xlabel("Relative detection efficiency at 0° vs large angles", labelpad=9)
    b.margins(y=0.17)
    b.legend(
        loc="upper center",
        ncol=2,
        frameon=False,
        fontsize=9.8,
        bbox_to_anchor=(0.5, 1.045),
        handletextpad=0.25,
    )
    fig.text(
        0.046,
        0.042,
        "Positive scores favor the two-component model. Detection curves are hypothetical. The 1× case assumes constant efficiency.",
        color=MUTED,
        fontsize=10,
    )
    fig.savefig(directory / "comparison.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    draw(HERE / "results")
