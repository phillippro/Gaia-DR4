"""Rebuild diagnostic figures from the archived posterior tables."""

from common import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

navy = "#112e46"
teal = "#007e79"
rust = "#c85125"
silver = "#d9e5ec"
figs = P / "figures"


def style():
    plt.rcParams.update(
        {
            "font.family": ["DejaVu Sans", "Noto Sans CJK JP"],
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
            "axes.edgecolor": silver,
            "axes.labelcolor": navy,
            "text.color": navy,
            "ytick.color": navy,
            "xtick.color": navy,
            "xtick.major.size": 0,
            "ytick.major.size": 0,
            "axes.grid": True,
            "grid.color": "#e1ebed",
            "axes.axisbelow": True,
            "grid.linewidth": 0.7,
        }
    )


def panels():
    style()
    a = pd.read_csv(R / "points.csv")
    s = pd.read_csv(R / "slopes.csv")
    loo = pd.read_csv(R / "loo.csv")
    for sid in ids:
        frame = s[s.source_id == sid]
        n = len(frame)
        fig, axs = plt.subplots(
            2, n, figsize=(4.65 * n, 4.75), gridspec_kw={"height_ratios": [1.45, 1]}
        )
        fig.subplots_adjust(
            left=0.088, right=0.974, bottom=0.104, top=0.837, wspace=0.27, hspace=0.6
        )
        fig.legend(
            handles=[
                Line2D(
                    [0],
                    [0],
                    color=navy,
                    lw=0,
                    marker="o",
                    ms=5,
                    label="逐 CCD 位移与 1σ 误差",
                ),
                Line2D([0], [0], color=teal, lw=2.1, label="稳健拟合"),
                Line2D([0], [0], color=rust, lw=1.6, ls="--", label="原关联预测"),
            ],
            ncol=3,
            loc="upper center",
            frameon=False,
            bbox_to_anchor=(0.5, 1.01),
        )
        for j, row in enumerate(frame.itertuples()):
            x = a[a.tid == row.tid]
            lo = loo[loo.tid == row.tid]
            ax, bx = axs[:, j]
            ax.set_title(
                f"过境 {j + 1}     /     {row.utc[11:19]} UTC",
                fontweight="bold",
                size=10,
                loc="left",
            )
            if j == 0:
                ax.set_ylabel("沿扫描位移  (mas)")
                bx.set_ylabel("斜率  (mas/s)")
            if not len(x):
                ax.text(0.5, 0.5, "仅有星载粗定位", ha="center")
                ax.axis("off")
                bx.axis("off")
                continue
            t = x.t.to_numpy()
            w = 1 / x.sigma**2
            for slope, color, ls in [(row.chain, rust, "--"), (row.slope, teal, "-")]:
                line = slope * t + np.average(x.y - slope * t, weights=w)
                ax.plot(t, line, c=color, lw=1.95, ls=ls)
            ax.errorbar(t, x.y, yerr=x.sigma, fmt="o", c=navy, ms=4, capsize=2)
            ax.set_xlabel("距首个合格 CCD 的时间  (s)", labelpad=2)
            ax.yaxis.set_major_locator(MaxNLocator(5))
            if not len(lo):
                bx.text(0.5, 0.5, "两点无法再删点", ha="center")
                bx.axis("off")
                continue
            ix = np.arange(1, len(lo) + 1)
            bx.axhspan(row.lo, row.hi, fc="#e1f3ef")
            bx.axhline(row.slope, c=teal, lw=1.25)
            bx.errorbar(
                ix,
                lo.slope,
                yerr=np.array([lo.slope - lo.lo, lo.hi - lo.slope]),
                fmt="o",
                color=navy,
                ms=4,
                capsize=3,
                lw=1.1,
            )
            bx.set_xticks(ix)
            bx.set_xlim(0.55, len(lo) + 0.45)
            bx.yaxis.set_major_locator(MaxNLocator(4))
            bx.set_xlabel("剔除的 CCD 序号（按时间排列）", labelpad=2)
        fig.savefig(figs / f"ccd_{sid}.png", dpi=185)
        plt.close(fig)


def plot_prior():
    style()
    s = pd.read_csv(R / "drift.csv")
    fig, axs = plt.subplots(1, 2, figsize=(9.3, 2.34), sharey=True)
    for sid, ax in zip(ids[:2], axs):
        u = s[(s.source_id == sid) & (s.recovery == 0.7)]
        ax.axhline(0, c=navy, lw=0.9)
        for visit, c in [(1, teal), (2, rust)]:
            x = u[u.visit == visit]
            ax.plot(
                x.drift,
                x.logBF_isolated_fixed,
                "o-",
                ms=5,
                c=c,
                label="过境 " + str(visit),
                lw=2,
            )
        ax.set_title(str(sid).replace("-", "−"), loc="left", size=12, weight="bold")
        ax.set_xlabel("光心漂移先验标准差  (mas/s)")
        ax.set_yticks([-3, 0, 5, 10, 15])
    axs[0].set_ylabel("log₁₀ B  自由运动 / 固定源")
    axs[1].legend(frameon=False, ncol=2, loc="upper right")
    fig.tight_layout(pad=0.6)
    fig.savefig(figs / "prior.png", dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    panels()
    plot_prior()
