import numpy as np, pandas as pd, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#90a6b0",
        "axes.labelcolor": "#203e53",
        "text.color": "#203e53",
        "xtick.color": "#203e53",
        "ytick.color": "#203e53",
    }
)
a = "#087e78"
b = "#c1502b"
d = "#234564"
fig, ax = plt.subplots(figsize=(8.1, 3.45), layout="constrained")
for k, case, y, color, lab, ls in [
    ("limitsA", "stable", "M90", b, "90% period recovery", "-"),
    ("limitsA", "stable", "M50", d, "50% period recovery", "--"),
    ("any", "stable", "M90", a, "90% detection", "-"),
    ("limitsB", "stable", "M90", "#8299ab", "90% recovery, Keplerian", "--"),
]:
    t = pd.read_csv(k + ".csv")
    t = t[t.case == case]
    ax.plot(t.P, t[y], ls + "o", ms=4, lw=1.7, c=color, label=lab)
ax.set(
    xscale="log",
    yscale="log",
    xlabel="Planet period (days)",
    ylabel="True mass (Earth masses)",
    xlim=(0.94, 12.8),
    ylim=(9, 325),
)
ax.set_xticks([1, 1.3, 1.7, 2.2, 2.8, 3.5, 4.5, 5.6, 6.8, 8.5, 10, 12])
ax.set_yticks([10, 20, 30, 50, 100, 200, 300])
for axis in [ax.xaxis, ax.yaxis]:
    axis.set_major_formatter(ScalarFormatter())
    axis.set_minor_formatter(plt.NullFormatter())
ax.grid(alpha=0.17)
ax.legend(loc="upper left", fontsize=9, frameon=False)
fig.savefig("mass.png", dpi=210)
plt.close()
fig, axes = plt.subplots(
    2, 1, figsize=(8, 3.6), layout="constrained", height_ratios=[1.35, 1]
)
x = np.load("search_full.npz")
q = x["freq"]
h = axes[0]
h.plot(q, x["power"], lw=0.68, c=d)
h.axhline(22.839, c=b, ls="--", label="1% threshold")
h.set(
    xlabel="Frequency (cycles/day)",
    ylabel="Peak power",
    xlim=(0.08, 1.053),
    ylim=(0, 26),
)
h.legend(frameon=False, loc="upper center")
for j in x["best"][:3]:
    h.scatter(q[j], x["power"][j], color=b, s=15)
g = pd.read_csv("residuals.csv")
h = axes[1]
for label, color in [("E23", a), ("E25", b)]:
    t = g[g.inst == label]
    h.errorbar(
        t.time - 2460000,
        t.resid * 1000,
        yerr=t.sigma * 1000,
        fmt="o",
        ms=3,
        c=color,
        lw=1,
        label="20" + label[1:],
    )
h.axhline(0, c=d, lw=0.6)
h.legend(frameon=False, loc="center")
h.set(xlabel="BJD (TDB) - 2460000", ylabel="RV residual (m/s)")
fig.savefig("period.png", dpi=190)
plt.close()
fig, h = plt.subplots(1, 2, figsize=(8, 2.85), layout="constrained", sharey=True)
z = pd.read_csv("dyn.csv")
z = z[z.years == 1000]
for ax, e in zip(h, [0, 0.25]):
    sub = z[z.e == e].pivot(index="I", columns="P", values="state")
    ax.imshow(
        sub.replace({"survive": 0, "contact": 1, "axis": 2}).to_numpy(float),
        cmap=matplotlib.colors.ListedColormap([a, b, d]),
        vmin=0,
        vmax=2,
        origin="lower",
        aspect="auto",
    )
    ax.set_xticks(
        np.arange(12),
        [str(k).rstrip("0").rstrip(".") for k in sub.columns],
        rotation=45,
    )
    ax.set_yticks(np.arange(7), sub.index)
    ax.set(title=f"Initial e = {e}", xlabel="Planet period (days)")
    for j in range(7):
        for k in range(12):
            ax.text(
                k,
                j,
                {"survive": "·", "contact": "×", "axis": "!"}[sub.iloc[j, k]],
                ha="center",
                va="center",
                color="white",
            )
h[0].set_ylabel("Mutual inclination (deg)")
fig.savefig("dynamics.png", dpi=190)
