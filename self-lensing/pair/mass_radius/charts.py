"""Figures from the archived result tables."""

from pathlib import Path
import sys
import pandas as pd
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from figures import plt, teal, navy, amber, finish

out = here / "results"


def plot_pulses():
    tab = pd.read_csv(out / "folded.csv")
    a = pd.read_csv(out / "curves.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.1))
    for j, ax in enumerate(axes):
        f = tab[tab.side == j]
        ax.axhline(0, lw=1, color="#B2C8CD")
        ax.fill_between(
            a.hour, a[f"y{j}_16"], a[f"y{j}_84"], color=teal, alpha=0.23, lw=0
        )
        ax.plot(a.hour, a[f"y{j}_50"], color=teal, lw=2, label="联合拟合")
        ax.errorbar(
            f.hour,
            f["mean"],
            yerr=f["sem"],
            fmt="o",
            ms=4.0,
            lw=1,
            c=navy,
            label="TESS",
        )
        ax.set(
            title=["前合相   /   增亮", "后合相   /   白矮星被遮挡"][j],
            xlabel="距合相中心（小时）",
            ylabel="相对流量（ppm）",
            xlim=(-3.55, 3.55),
        )
        if not j:
            ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout(pad=0.6, w_pad=1.9)
    return finish(fig)


def plot_masses():
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 2.85))
    q = pd.read_csv(out / "intervals.csv")
    for ax, par, xlab, xlim in zip(
        axes,
        ["M2", "R_earth"],
        ["白矮星质量（太阳质量）", "白矮星半径（地球半径）"],
        [(0.88, 1.435), (0.3, 1.86)],
    ):
        for i, (key, label) in enumerate(
            zip(
                ["joint", "forecast", "weak", "uvfree", "geometry", "inflated"],
                [
                    "联合解",
                    "移除主脉冲",
                    "放宽主星质量",
                    "双紫外均有额外源",
                    "解除食深与半径关系",
                    "偏大半径先验",
                ],
            )
        ):
            row = q[(q.model == key) & (q.parameter == par)].iloc[0]
            c = teal if i == 0 else (amber if i == 5 else navy)
            ax.plot([row.p025, row.p975], [-i] * 2, color=c, lw=1)
            ax.plot([row.p16, row.p84], [-i] * 2, color=c, lw=3.5)
            ax.scatter(row.p50, -i, color="white", edgecolor=c, zorder=5, s=25)
        ax.set(
            xlim=xlim,
            yticks=-np.arange(6),
            yticklabels=(
                [
                    "联合解",
                    "移除前合相",
                    "放宽主星质量",
                    "两段紫外均可污染",
                    "半径只影响几何",
                    "偏大半径先验",
                ]
                if par == "M2"
                else [""] * 6
            ),
            xlabel=xlab,
            ylim=(-5.6, 0.6),
        )
        ax.grid(axis="x", color="#DFE9EF", lw=0.6)
        ax.tick_params(axis="y", length=0)
    fig.tight_layout(pad=0.5, w_pad=1)
    return finish(fig)


def plot_sed():
    d = pd.read_csv(out / "sed_fit.csv")
    x = np.r_[
        0.154,
        0.232,
        0.45,
        0.50,
        0.55,
        0.60,
        0.662,
        0.737,
        0.812,
        0.887,
        0.962,
        1.235,
        1.662,
        2.159,
        3.353,
        4.603,
    ]
    f = pd.concat([d.iloc[-2:], d.iloc[:-2]], ignore_index=True)
    fig, axes = plt.subplots(
        1, 2, figsize=(9.4, 3.10), gridspec_kw={"width_ratios": [1.6, 1]}
    )
    ax = axes[0]
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.plot(x[2:], f.K50[2:], c=teal, label="K 星", lw=1.9)
    ax.plot(x, f.DA50, c=amber, ls="--", lw=1.6, label="白矮星")
    ax.errorbar(
        x,
        f.uJy,
        yerr=f.full_sigma_uJy,
        fmt="o",
        c=navy,
        ms=4.3,
        elinewidth=1.2,
        label="观测",
    )
    ax.set(
        xlabel="波长（μm）",
        ylabel="流量密度（μJy）",
        ylim=(0.6, 2e5),
        xticks=[0.15, 0.23, 0.45, 1, 2, 4],
        xticklabels=["0.15", "0.23", "0.45", "1", "2", "4"],
    )
    ax.legend(loc="lower center", ncol=3, fontsize=8)
    ax = axes[1]
    ax.bar([0, 1], f.K50[:2] + f.DA50[:2], width=0.46, color=teal, label="双星光球")
    ax.bar(
        [0, 1],
        f.extra50[:2],
        bottom=f.K50[:2] + f.DA50[:2],
        width=0.46,
        color="#edaa72",
        label="额外辐射",
    )
    ax.errorbar(
        [0, 1],
        f.uJy[:2],
        yerr=f.full_sigma_uJy[:2],
        fmt="o",
        lw=1.4,
        c=navy,
        ms=4,
        capsize=4,
    )
    ax.set(
        xticks=[0, 1],
        xticklabels=["FUV", "NUV"],
        xlim=(-0.5, 1.56),
        ylabel="紫外流量密度（μJy）",
        ylim=(0, 240),
    )
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout(pad=0.45, w_pad=1.3)
    return finish(fig)


def plot_scan():
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 2.85))
    for ax, name, target, prior, xlab in zip(
        axes,
        ["M_lens", "R_block"],
        [1.086, 0.924],
        [(1.046, 1.124), (0.876, 0.975)],
        ["仅改变引力放大质量（太阳质量）", "仅改变遮挡半径（地球半径）"],
    ):
        d = pd.read_csv(out / (name + ".csv"))
        ax.plot(d.value, d.relative_like, lw=2, c=navy)
        ax.axvspan(*prior, color=teal, alpha=0.22, label="无脉冲预报 68%")
        ax.axvline(target, c=teal, lw=1.2)
        if name == "R_block":
            ax.axvline(1.54, c=amber, lw=1.3, ls="--", label="文献半径")
        ax.set(
            xlim=(d.value.min(), d.value.max()),
            ylim=(0, 1.07),
            xlabel=xlab,
            ylabel="相对似然",
        )
        ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout(pad=0.5, w_pad=1.4)
    return finish(fig)
