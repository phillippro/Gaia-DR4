"""Fit diagnostics rendered directly from the tabulated measurements."""

from io import BytesIO
from base64 import b64encode
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from transit import extract, out

navy = "#194c6b"
teal = "#007c70"
amber = "#bd5729"
plt.rcParams.update(
    {
        "font.family": ["DejaVu Sans", "Noto Sans CJK JP"],
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#a9bfc8",
        "text.color": navy,
        "axes.labelcolor": navy,
        "ytick.color": navy,
        "xtick.color": navy,
        "axes.unicode_minus": False,
        "legend.frameon": False,
    }
)


def finish(fig):
    stream = BytesIO()
    fig.savefig(stream, format="png", dpi=190, pad_inches=0.03)
    plt.close(fig)
    return b64encode(stream.getvalue()).decode()


def rv():
    d = pd.read_csv(out / "rv_check.csv")
    fig, aa = plt.subplots(1, 2, figsize=(9.4, 2.75))
    md = pd.read_csv(out / "posterior.csv")
    for ax, s, title in zip(aa, "AB", ["TIC 63082902", "TIC 52869343"]):
        k = md[md.model == s + "1"].set_index("parameter").p50
        a = d[d.star == s]
        x = np.linspace(-0.5, 0.5, 501)
        f = np.pi / 2 - np.arctan2(k.k, k.h)
        E = np.arctan2(np.sqrt(1 - k.e**2) * np.sin(f), k.e + np.cos(f))
        M = E - k.e * np.sin(E) + 2 * np.pi * x
        E = M.copy()
        for _ in range(5):
            E = M + k.e * np.sin(E)
        f = np.arctan2(np.sqrt(1 - k.e**2) * np.sin(E), np.cos(E) - k.e)
        ax.axhline(0, color="#cddde1", lw=0.8)
        ax.plot(x, k.K * (np.cos(f + np.arctan2(k.k, k.h)) + k.h), lw=1.6, c=teal)
        for lab, mark, color in zip(
            ["Gaia", "NEID", "APOGEE"], ["o", "s", "^"], [navy, amber, "#966e19"]
        ):
            q = a[a.instrument == lab]
            if len(q):
                ax.errorbar(
                    q.phase,
                    q.obs - q.offset,
                    q.err,
                    fmt=mark,
                    c=color,
                    ms=3.6,
                    lw=0.75,
                    label=lab,
                )
        ax.set_xlim(-0.51, 0.51)
        ax.set_ylim(-100, 100)
        ax.set_title(title, fontsize=11, color=navy, fontweight="bold")
        ax.set_xlabel("相对于前合相的轨道相位")
        ax.set_xticks([-0.5, -0.25, 0, 0.25, 0.5])
        ax.set_yticks([-80, -40, 0, 40, 80])
    aa[0].set_ylabel("去除零点后的 RV (km/s)")
    aa[0].legend(loc="lower left", fontsize=7.7, handletextpad=0.3, borderpad=0.05)
    fig.subplots_adjust(left=0.085, right=0.975, wspace=0.19, bottom=0.25, top=0.86)
    return finish(fig)


def profile():
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.15))
    md = pd.read_csv(out / "posterior.csv")
    for ax, s, col, title in zip(
        axes, "AB", [teal, navy], ["TIC 63082902", "TIC 52869343"]
    ):
        k = md[md.model == s + "1"].set_index("parameter").p50
        x = []
        f = []
        ww = []
        for q in extract(s)[0]:
            if q["side"]:
                continue
            t = (q["center"] + q["t"] - k.tc - k.P * q["cycle"]) * 24
            flank = abs(t) > max(1.4, 0.6 * k.D_h)
            y = q["y"]
            line = np.polyfit(t[flank], y[flank], 1)
            x.extend(t)
            f.extend((y - np.polyval(line, t)) / q["dil"])
            ww.extend(
                np.full(len(t), 1 / np.std(y[flank] - np.polyval(line, t[flank])) ** 2)
            )
        x = np.array(x)
        f = np.array(f)
        ww = np.array(ww)
        ax.axhline(0, color="#b0c6cf", lw=0.85)
        for c in np.arange(-4.75, 5, 0.5):
            j = abs(x - c) < 0.25
            if j.sum() > 0:
                ax.errorbar(
                    c,
                    np.average(f[j], weights=ww[j]),
                    1 / np.sqrt(ww[j].sum()),
                    fmt="o",
                    ms=3.5,
                    color=col,
                    ecolor="#7f9eab",
                    lw=1,
                )
        t = np.linspace(-5, 5, 501)
        y = np.clip(1 - (2 * t / k.D_h) ** 2, 0, 1)
        basis = (
            (y > 0)
            * (1 - k.u + k.u * np.sqrt((1 - k.b**2) * y))
            / (1 - k.u + k.u * np.sqrt(1 - k.b**2))
        )
        ax.plot(t, basis * k.peak_free, c=col, lw=1.85)
        ax.plot(t, basis * k.peak_phys, c=amber, lw=1.7, ls="--")
        ax.set_title(title, color=navy, fontweight="bold", fontsize=11)
        ax.set_xlim(-5, 5)
        ax.set_ylim(-1800, 2650)
        ax.set_xlabel("距前合相的时间 (小时)")
        ax.set_yticks([-1000, 0, 1000, 2000])
    axes[0].set_ylabel("相对增亮 (ppm)")
    fig.legend(
        handles=[
            Line2D([0], [0], c=navy, label="自由振幅脉冲"),
            Line2D([0], [0], c=amber, ls="--", label="按质量与半径预测"),
        ],
        ncol=2,
        loc="lower center",
        fontsize=9,
    )
    fig.subplots_adjust(left=0.1, right=0.985, wspace=0.24, bottom=0.32, top=0.86)
    return finish(fig)
