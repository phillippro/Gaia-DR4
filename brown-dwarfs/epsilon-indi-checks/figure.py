"""Render the specific-period versus sampling check in the assessment."""
import csv
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

ROOT = Path(__file__).resolve().parent
with (ROOT / "epsilon_indi_tests.csv").open() as f:
    tests = list(csv.DictReader(f))
with (ROOT / "epsilon_indi_near_100d.csv").open() as f:
    near = list(csv.DictReader(f))

ink = "#172e49"
grey = "#475d71"
grid = "#dbe4ea"
colours = {"Ba": "#007875", "Bb": "#b64922"}
markers = {"Ba": "o", "Bb": "D"}
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "axes.labelcolor": grey,
        "axes.labelsize": 10,
        "xtick.color": grey,
        "ytick.color": grey,
        "font.size": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": grid,
    }
)
fig = plt.figure(figsize=(11.4, 5.22))
fig.text(
    0.037,
    0.915,
    "How much do the ε Indi limits depend on the data?",
    fontsize=17,
    color=ink,
    weight="bold",
)
fig.text(
    0.037,
    0.85,
    "Pointwise 99% upper bounds on the mass of one dark companion in a circular orbit, allowing all inclinations.",
    color=grey,
)
a = fig.add_axes([0.191, 0.224, 0.281, 0.484])
b = fig.add_axes([0.595, 0.224, 0.363, 0.484])
a.set_title("At 100 days", x=-0.545, ha="left", pad=14, fontsize=12, weight="bold")
b.set_title("Nearby trial periods", loc="left", pad=14, fontsize=12, weight="bold")
a.set_axisbelow(True)
a.grid(axis="x", color=grid, lw=0.8)
models = ["Gaia", "images", "joint", "omit star A", "omit NACO", "double image errors"]
labels = [
    "Gaia alone",
    "Images alone",
    "Joint fit",
    "Omit ε Indi A",
    "Omit all NACO",
    "Double image errors",
]
a.set_yticks(list(range(len(labels))), labels)
a.set(xlim=(0, 7.15), ylim=(5.48, -0.48), xlabel="Upper bound  (Jupiter masses)")
a.set_xticks([0, 1, 2, 3, 4, 5, 6, 7])
a.tick_params(axis="y", length=0, pad=9)
a.axhspan(1.56, 2.44, color="#ecf6f6", zorder=-3)
a.get_yticklabels()[2].set_weight("bold")
b.set_axisbelow(True)
b.grid(axis="y", color=grid, lw=0.8)
b.spines["left"].set_visible(True)
b.set(
    xlim=(90, 110),
    ylim=(1.1, 2.37),
    xlabel="Trial period  (days)",
    ylabel="Upper bound  (Jupiter masses)",
)
b.set_xticks([90, 95, 100, 105, 110])
b.yaxis.set_major_locator(MultipleLocator(0.2))
b.axvline(100, ls=":", color="#748597", lw=1.1)
for i, h in enumerate(["Ba", "Bb"]):
    color = colours[h]

    def value(label):
        (v,) = [
            float(t["upper_mj"])
            for t in tests
            if t["host"] == h and float(t["period_d"]) == 100 and t["model"] == label
        ]
        return v

    x = [value(c) for c in models]
    y = [j + (-0.125 if i == 0 else 0.125) for j in range(len(models))]
    a.scatter(x, y, c=color, marker=markers[h], s=29, zorder=4, edgecolors="white", lw=0.5, label=h)
    pairs = sorted(
        (float(r["period_d"]), float(r["upper_mj"]))
        for r in near
        if r["host"] == h and r["model"] == "joint"
    )
    b.plot(*zip(*pairs), color=color, lw=1.6, linestyle="-" if i == 0 else (0, (4, 2)), label=h)
    b.scatter(
        100, value("joint"), c=color, marker=markers[h], s=48, edgecolors="white", zorder=5, lw=0.9
    )
fig.legend(
    *a.get_legend_handles_labels(),
    ncol=2,
    frameon=False,
    bbox_to_anchor=(0.97, 0.973),
    loc="upper right",
    handletextpad=0.25,
    columnspacing=1.0,
    fontsize=10
)
fig.text(
    0.037,
    0.064,
    "Image positions measure Bb relative to Ba. Each image-only mass assumes the indicated host. The right panel uses the joint fit at 95 sampled",
    fontsize=8.6,
    color=grey,
)
fig.text(
    0.037,
    0.029,
    "frequencies and a separate fit at exactly 100 days. The curves give individual bounds at each period, with no simultaneous confidence claim.",
    fontsize=8.6,
    color=grey,
)
fig.savefig(ROOT / "epsilon_indi.png", dpi=170, facecolor="white")
plt.close(fig)
