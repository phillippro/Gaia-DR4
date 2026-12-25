"""Draw the manuscript figures from the archived evidence. No data downloads."""
import csv
import gzip
import math
import os
from collections import defaultdict

from paired import AGE, PAPER, DATA, at, pairs, read, select

os.environ.setdefault("MPLCONFIGDIR", str(PAPER / "work" / "matplotlib"))
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter

FIG = PAPER / "figures"
INK, GRAY, SOFT = "#172c41", "#536774", "#e4e9ed"
BLUE, ORANGE, GREEN, PURPLE = "#2167a2", "#bc4c21", "#007970", "#843d86"
mpl.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.4, "pdf.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .6,
    "axes.labelcolor": INK, "text.color": INK, "axes.edgecolor": GRAY,
    "xtick.color": INK, "ytick.color": INK, "axes.axisbelow": True,
    "axes.titlesize": 9.4, "axes.titleweight": "bold", "axes.titlepad": 8,
    "axes.labelsize": 8.6, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "xtick.major.size": 3, "ytick.major.size": 3, "legend.frameon": False,
    "legend.fontsize": 8.2, "lines.solid_capstyle": "round",
})


def save(fig, name, title):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / (name + ".pdf"), bbox_inches="tight", pad_inches=.035,
                metadata={"Title": title, "Creator": "HAT-P-7 analysis",
                          "CreationDate": None, "ModDate": None})
    plt.close(fig)


def glyph(color, marker, size=5, filled=True):
    return Line2D([], [], linestyle="none", marker=marker, color=color,
                  mfc=color if filled else "white", mew=.85, ms=size)


def matrix(rows):
    """One mark per branch. Preserve phase correlation and avoid jittering data."""
    fig = plt.figure(figsize=(7.08, 4.65))
    ax = fig.add_axes([0, .07, 1, .91])
    ax.axis("off")
    ax.set_xlim(-.2, 45)
    ax.set_ylim(-1, 26.5)
    colors = {"other_active": ("#8397a6", "o", 2.7), "disrupted": (ORANGE, "X", 5.7),
              "escape": (BLUE, "^", 5.8), "hot_prograde": (GREEN, "*", 8.2)}
    def txt(x, y, s, dim=False, weight="normal", ha="center", size=7.35):
        ax.text(x, y, s, ha=ha, va="center", fontsize=size, weight=weight,
                color=GRAY if dim else INK)

    def symbol(r, b, x, y):
        kind = r["outcome_" + str(b)]
        if kind.startswith(("disruption", "impact")):
            kind = "disrupted"
        color, marker, size = colors[kind]
        ax.plot(x, y, marker=marker, ms=size, color=color, mec="none")

    txt(0, 26, "(a)  Baseline    24 × 4 phases", ha="left", size=9.3, weight="bold")
    txt(17, 26, "(b)  New sample    96 draws × 1 phase", ha="left", size=9.3, weight="bold")
    txt(.8, 24.8, "ID", True)
    txt(3.17, 24.8, r"$a_{\rm crit}$", True)
    left = defaultdict(list)
    for r in at(rows, group="main"):
        left[r["id"]].append(r)
    base = sorted(left.values(), key=lambda g: -g[0]["acrit"])
    new = sorted(at(rows, group="rep"), key=lambda r: -r["acrit"])
    assert len(base) == 24 and len(new) == 96
    for x0, label in [(5.35, "Without B"), (11.11, "With B")]:
        txt(x0+1.9, 24.8, label, True, size=7.65)
    for k in range(4):
        x0 = 17 + k*7.16
        for offset, head in [(.65, "ID"), (2.86, r"$a_{\rm crit}$"), (4.7, "−B"), (5.94, "+B")]:
            txt(x0+offset, 24.8, head, True)
        if k:
            ax.vlines(x0-.4, -.35, 25.15, color=SOFT, lw=.8)
    for r in range(0, 24, 2):
        ax.axhspan(22.50-r, 23.5-r, fc="#f4f6f8", ec="none", zorder=-1)
    for i, block in enumerate(base):
        y = 23-i
        txt(.8, y, block[0]["id"])
        txt(3.17, y, f"{block[0]['acrit']:.2f}")
        assert sorted(int(r["phase"]) for r in block) == list(range(4))
        for r in block:
            for b in (0, 1):
                symbol(r, b, 5.35+5.76*b+1.25*int(r["phase"]), y)
        if i and block[0]["passes"] != base[i-1][0]["passes"]:
            ax.hlines(y+.5, -.15, 15.55, color=INK, ls="--", lw=.9)
    ax.vlines(16.13, -.35, 25.15, color=GRAY, lw=.7)
    for i, r in enumerate(new):
        y, x = 23-i % 24, 17+7.16*(i//24)
        txt(x+.65, y, r["id"][-2:])
        txt(x+2.86, y, f"{r['acrit']:.2f}".replace("-", "−"))
        for b in (0, 1):
            symbol(r, b, x+4.7+1.24*b, y)
        if i and r["passes"] != new[i-1]["passes"]:
            ax.hlines(y+.5, x-.3, x+6.63, color=INK, ls="--", lw=.9)
    labels = ["Other active", "Disrupted", "Escaped", "Hot Jupiter"]
    handles = [glyph(*v) for v in colors.values()] + [Line2D([], [], lw=.9, ls="--", color=INK)]
    fig.legend(handles, labels+[r"$a_{\rm crit}=3$ au"], ncol=5, loc="lower center",
               columnspacing=1.55, handletextpad=.36, borderpad=0)
    save(fig, "matched", "Paired outcomes at two million years, ordered by critical radius")


def chronology():
    order = read("order")
    fig, axs = plt.subplots(1, 2, figsize=(7.08, 3.47))
    fig.subplots_adjust(left=.08, right=.985, bottom=.25, top=.90, wspace=.18)
    for k, (group, ax) in enumerate(zip(("main", "rep"), axs)):
        rows = [r for r in at(order, group=group, age=AGE, B=1)
                if r["t_c10"] and r["t_e40"] and r["t_e90"] and
                float(r["t_c10"]) < float(r["t_e40"]) <= float(r["t_e90"])]
        assert len(rows) == (24, 26)[k]
        rows.sort(key=lambda r: float(r["t_c10"]))
        for i, r in enumerate(rows, 1):
            x0, x1, x2 = [float(r[name])/1e6 for name in ("t_c10", "t_e40", "t_e90")]
            entry = bool(r["t_HJ"])
            end = float(r["t_HJ" if entry else "t_loss"])/1e6
            assert x2 <= end
            ax.plot([x0, end], [i, i], color="#8ea1ad", lw=1.05, zorder=1)
            ax.plot(x0, i, "o", ms=3.8, mew=.9, mfc="white", color=BLUE, zorder=2)
            ax.plot(x1, i, "|", ms=5.2, mew=1.2, color=INK, zorder=3)
            ax.plot(x2, i, "s", ms=2.9, mec="none", color=PURPLE, zorder=4)
            ax.plot(end, i, marker="*" if entry else "x", ms=6.5 if entry else 4.3,
                    mew=.75 if entry else 1.1, color=GREEN if entry else ORANGE, zorder=5)
        ax.set_title(("(a)  Baseline     24 of 52", "(b)  New draws     26 of 52")[k], loc="left")
        ax.set_xlim(-.025, 2.025)
        ax.set_ylim(.35, 26.8)
        ax.set_xticks([0, .5, 1, 1.5, 2], ["0", "0.5", "1", "1.5", "2"])
        ax.set_yticks([1,5,10,15,20,25])
        ax.set_xlabel("Time since initialization (Myr)")
        ax.grid(axis="x", lw=.7, color=SOFT)
    axs[0].set_ylabel("Rank by first inward crossing")
    fig.legend([glyph(BLUE,"o",4,False),glyph(INK,"|",6),glyph(PURPLE,"s",3.3),
                glyph(ORANGE,"x",5),glyph(GREEN,"*",7)],
               [r"$q_c<10$ au", r"$e_b>0.4$", r"$e_b>0.9$", "Loss before entry", "First entry"],
               loc="lower center", ncol=5, handletextpad=.4, columnspacing=1.4)
    save(fig, "chronology", "Ordered paths to extreme eccentricity for companions initially outside 10 au")


def matches():
    entries = at(read("survivors"), age=AGE)
    target, = {float(r["observed_period_d"]) for r in entries}
    keep = at(entries, outcome="hot")
    fig, axs = plt.subplots(1, 2, figsize=(7.08, 3.17))
    fig.subplots_adjust(left=.09, right=.99, bottom=.258, top=.884, wspace=.155)
    for k, ax in enumerate(axs):
        rows = (entries, keep)[k]
        ax.set_title(("(a)  First entry     18 branches", "(b)  At 2 Myr     12 branches")[k], loc="left")
        ax.axhspan(83, 111, color="#e3eaef", zorder=-2, ec="none")
        ax.axvline(target, color=INK, ls=(0, (4, 3)), lw=.85)
        ax.text(2.33, 96.8, "83°–111°", ha="left", va="center", color=INK, fontsize=8.1)
        ax.text(2.33, 76, "2.205 d", ha="left", va="center", color=GRAY, fontsize=7.8)
        for r in rows:
            x = float(r[("period_first_d", "period_d_32")[k]])
            y = float(r[("psi_first", "psi_deg_32")[k]])
            b, lost = int(r["B"]), r["outcome"] == "loss"
            c = (BLUE, ORANGE)[b]
            ax.plot(x, y, ls="none", marker=("o","^")[b], color=c, mec=c,
                    ms=5.7, mew=1, mfc="white" if lost else c)
        ax.set_xscale("log")
        ax.set_xticks([.6, 1, 1.5, 2, 3, 5], ["0.6","1","1.5","2","3","5"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_xlim(.52, 5.96)
        ax.set_ylim(-2,119)
        ax.set_yticks([0,20,40,60,80,100])
        ax.grid(axis="y", color=SOFT, lw=.65)
        ax.set_xlabel("Orbital period (days)")
    axs[0].set_ylabel("True obliquity (deg)")
    fig.legend([glyph(BLUE,"o",5.4), glyph(ORANGE,"^",5.4), glyph(ORANGE,"^",5.4,False)],
               ["Without B, retained", "With B, retained", "With B, lost by 2 Myr"],
               ncol=3, loc="lower center", handletextpad=.45, columnspacing=1.7)
    save(fig, "period-tilt", "Orbital period and true obliquity at entry and two million years")


def zipped(name):
    with gzip.open(DATA / (name + ".tsv.gz"), "rt", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def restart():
    anchor = list(map(float, (DATA / "anchors/full_125_check.txt").read_text().split()))
    def days(a):
        return math.tau*365.25/anchor[4] * (float(a)/3.)**1.5
    orig = at(zipped("continuations"), group="full", j=125, resolution=32)
    reduced = zipped("host32")
    last = select(read("continuation_history"), group="full", j=125, resolution=32)
    assert last["last_state"] == "disruption_A" and last["last_method"] == "IAS15"
    assert float(orig[0]["yr"]) == float(reduced[0]["yr"]) == anchor[2]
    fig, ax = plt.subplots(figsize=(3.47, 2.36))
    ax.set_xlim(.64,2.03)
    ax.set_ylim(.38,1.53)
    ax.set_yticks([.5,.75,1,1.25,1.5])
    ax.set_xticks([.75,1,1.25,1.5,1.75,2], ["0.75","1","1.25","1.5","1.75","2"])
    ax.grid(axis="y", lw=.6, color=SOFT)
    for items, color, style in ((reduced, GREEN, "--"), (orig, ORANGE, "-")):
        xs = [float(r["yr"])/1e6 for r in items]
        ys = [days(r["a"]) for r in items]
        if items is orig:
            xs.append(float(last["last_yr"])/1e6)
            ys.append(days(last["last_a"]))
        assert all(a <= b for a, b in zip(xs[:-1], xs[1:]))
        ax.plot(xs, ys, color=color, lw=1.45, ls=style)
        ax.plot(xs[-1], ys[-1], "x" if items is orig else "o", color=color, ms=4.7, mew=1.2)
    ax.plot(xs[0], ys[0], "o", color=INK, ms=4.3)
    ax.text(1.35, 1.41, "One tenth of the lag", color=GREEN, fontsize=7.7)
    ax.text(.69,.97, "Original lag", color=ORANGE, fontsize=7.7)
    ax.text(1.42,.55, "Disruption\nat 1.364 Myr", color=ORANGE, fontsize=7.7)
    ax.set_ylabel("Orbital period (days)")
    ax.set_xlabel("Time since initialization (Myr)")
    save(fig, "restart", "Response to the stellar lag from one saved retrograde state")


if __name__ == "__main__":
    matrix(pairs())
    chronology()
    matches()
    restart()
    print("Regenerated the four vector figures.")
