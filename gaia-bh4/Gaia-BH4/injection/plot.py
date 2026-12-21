import pandas as pd, numpy as np, matplotlib.pyplot as plt, glob
from matplotlib.font_manager import FontProperties
from pathlib import Path

font = (
    FontProperties(
        fname="/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc", size=11
    )
    if Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc").exists()
    else FontProperties(size=11)
)
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#9caebb",
        "xtick.color": "#354d62",
        "ytick.color": "#354d62",
    }
)
for n in [4, 22]:
    d = pd.read_csv("year%d.csv" % n)
    fig, ax = plt.subplots(figsize=(8, 3.2))
    for val, col in zip(
        ([1, 3, 5, 10] if n == 22 else [0.03, 0.01, 0.003, 0]),
        ["#007a75", "#de842b", "#345491", "#92456b"],
    ):
        g = d[
            (d.strategy == "target")
            & (d.e_override == (0 if n == 22 else val))
            & (d.sigma_ms == (val if n == 22 else 50))
        ]
        ax.plot(
            g.seasons,
            100 * g.expected,
            marker=".",
            label=(
                f"{val} m/s" if n == 22 else (f"e = {val}" if val else "e posterior")
            ),
            ls="--" if not val else "-",
            color=col,
        )
    ax.set_xlim(2, 25)
    ax.set_ylim(-1, 103)
    ax.set_yticks([0, 25, 50, 75, 90, 100])
    ax.set_xticks([2, 5, 8, 10, 12, 15, 18, 20, 23, 25])
    ax.axhline(90, color="#768993", ls=":", zorder=0)
    ax.set_xlabel("观测季数（每季 10 次）", fontproperties=font)
    ax.set_ylabel("达到 5σ 的概率 (%)", fontproperties=font)
    ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False)
    fig.tight_layout()
    fig.savefig("p%d.png" % n, dpi=180, bbox_inches="tight")
    plt.close()
f = pd.concat([pd.read_csv(g) for g in sorted(glob.glob("nl*.csv"))])
f["passL"] = f.linear >= 5
f["passN"] = f.nonlinear >= 5
h = f.groupby(["n", "seasons", "cadence", "sigma", "e_override"])[
    ["passL", "passN", "converged"]
].mean()
h.to_csv("validation.csv")
print(h)
