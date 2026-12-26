"""Render directly from the replayed visit and injection tables."""
from collections import defaultdict
from math import log10

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

from visits import BRIGHTENINGS, ZP

INK, MUTED, LINE = "#142e43", "#506678", "#dae3ea"
BLUE, TEAL, RED = "#315eab", "#007c75", "#bc4e26"


def panel(ax, title):
    ax.set_title(title, loc="left", pad=15, fontsize=13, weight="bold")
    ax.grid(axis="y", color=LINE, linewidth=.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6)
    for side, spine in ax.spines.items():
        spine.set_visible(side == "bottom")
        spine.set_color(LINE)


def recovery(rows, shift, count):
    rates = []
    for amp in BRIGHTENINGS:
        selected = [r for r in rows if r["grid_shift_d"] == shift and r["brightening_mag"] == amp]
        n = sum(r["n_windows"] for r in selected)
        rates.append(sum(r[count] for r in selected) / n if n else float("nan"))
    return rates


def plot(tables, path):
    plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans",
                         "axes.labelcolor": MUTED, "text.color": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.titlecolor": INK, "legend.frameon": False})
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(13, 9.4))
    fig.subplots_adjust(left=.085, right=.96, top=.83, bottom=.106, wspace=.265, hspace=.50)
    fig.text(.085, .948, "Gaia DR4  /  Transient photometry", fontsize=22, weight="bold")
    fig.text(.085, .91, f'{len(tables["targets"])} targets     •     '
             f'{sum(v["n_transits"] for v in tables["visits"]):,} transits     •     '
             f'{len(tables["visits"])} visits grouped within 24 h of the first transit',
             color=MUTED, fontsize=11)
    by_target = defaultdict(list)
    for v in tables["visits"]:
        by_target[v["target_id"]].append(v)
    agn = sorted((r for r in tables["targets"] if r["category"] == "GW_AGN_FLARE"),
                 key=lambda r: -(r["max_score"] if r["max_score"] is not None else -1e4))

    panel(a, "A    AGN visits within 45 days of the reported peak")
    a.set_yscale("symlog", linthresh=3, linscale=.77)
    a.set_ylim(-1.2, 190)
    a.set_yticks([0, 2, 5, 10, 25, 60], labels=["0", "2", "5", "10", "25", "60"])
    a.minorticks_off()
    a.axhline(5, color=RED, ls="--", lw=1, zorder=1)
    a.set_xlim(-.55, len(agn)-.45)
    a.set_xticks(range(len(agn)), labels=[r["target_id"][:5] for r in agn], rotation=44, ha="right")
    for i, r in enumerate(agn):
        pts = [v["score"] for v in by_target[r["target_id"]] if v["in_window"] and v["score"] is not None]
        if pts:
            x = [i + .17 * (j - (len(pts)-1)/2) for j in range(len(pts))]
            a.scatter(x, pts, color=TEAL, s=43, zorder=3, edgecolors="white", linewidth=.7)
        else:
            a.text(i, .2, "–", ha="center", va="center", color=MUTED, fontsize=15)
        if r["control_max"] is not None:
            a.scatter(i, r["control_max"], marker="D", facecolors="none", s=36,
                      linewidth=1.15, edgecolors=INK, zorder=4)
    a.scatter([], [], color=TEAL, label="Visit")
    a.scatter([], [], marker="D", edgecolors=INK, facecolors="none", label="Largest control")
    a.plot([], [], ls="--", color=RED, label="Score 5")
    a.legend(loc="upper right", ncol=3, fontsize=9, columnspacing=1.2, handletextpad=.3)
    a.set_ylabel("Flux excess / robust scale")
    panel(b, "B    Optical light at the GRB-SN positions")
    b.set(xlabel="Rest-frame days since burst", ylabel="Total G magnitude", xlim=(0, 54), ylim=(21.1, 18.25))
    for r, color, marker in zip((t for t in tables["targets"] if t["category"].startswith("GRB")
                                 and t["n_visits"]), [BLUE, TEAL, RED], ["s", "o", "D"]):
        pts = [v for v in by_target[r["target_id"]] if v["in_window"] and v["g_mag"] is not None]
        if not pts:
            continue
        b.errorbar([v["dt_rest_d"] for v in pts], [v["g_mag"] for v in pts],
                   yerr=[v["g_mag_err"] for v in pts], color=color, marker=marker,
                   ms=6, capsize=3, ls="--" if len(pts) > 1 else "none", lw=1.2)
        label = r["target_id"].split("_")[-1].replace("SN", "SN ")
        b.annotate(label, (pts[0]["dt_rest_d"], pts[0]["g_mag"]), xytext=(8, 7),
                   textcoords="offset points", color=color, weight="bold")
    for change in tables["grb_changes"]:
        if not change["target_id"].startswith("GRB171205A"):
            continue
        b.text(.055, .75, f'ΔG = {change["delta_g"]:+.3f} ± {change["delta_g_err"]:.3f} mag\n'
               f'in {change["dt_rest_d"]:.2f} rest-frame days', transform=b.transAxes, color=TEAL)
    panel(c, "C    Brightness relative to the pre-event median")
    c.set(xlabel="Days from the reported optical peak", ylabel="Brightening in G (mag)",
          xlim=(-100, 216), ylim=(-.45, 3.24))
    c.axvspan(-45, 45, color="#eaf3f6", zorder=-2)
    c.axvline(0, color=MUTED, ls=":", lw=1)
    for prefix, color, marker in [("J1409", RED, "o"), ("J1636", BLUE, "s"), ("J1249", TEAL, "D")]:
        r = next(row for row in agn if row["target_id"].startswith(prefix))
        if not r["ref_flux"] or r["ref_flux"] <= 0:
            continue
        g0 = ZP["g"] - 2.5 * log10(r["ref_flux"])
        pts = [v for v in by_target[r["target_id"]] if -100 <= v["dt_peak_d"] <= 216 and v["g_mag"] is not None]
        c.errorbar([v["dt_peak_d"] for v in pts], [g0-v["g_mag"] for v in pts],
                   yerr=[v["g_mag_err"] for v in pts], fmt=marker, color=color, label=prefix, ms=5, lw=1)
    c.legend(loc="upper right", fontsize=9)
    panel(d, "D    Simulated flares at the observed cadence")
    d.set(xlabel="Injected peak brightening (mag)", ylabel="Fraction of windows recovered",
          xlim=(-.055, 2.08), ylim=(-.035, .81))
    d.set_xticks([0, .25, .5, 1, 1.5, 2], labels=["0", "0.25", "0.5", "1", "1.5", "2"])
    d.yaxis.set_major_formatter(PercentFormatter(1, 0))
    for field, color, marker, label in [("n_one", TEAL, "o", "≥1 visit"), ("n_two", BLUE, "s", "≥2 visits")]:
        d.plot(BRIGHTENINGS, recovery(tables["injections"], 0, field), marker=marker, color=color, label=label)
        d.plot(BRIGHTENINGS, recovery(tables["injections"], 45, field), color=color, linewidth=1.1, ls="--")
    d.plot([], [], ls="--", lw=1.1, color=MUTED, label="Grid shifted 45 d")
    d.legend(loc="upper left", fontsize=9)
    fig.text(.085, .026, "A dash marks missing peak coverage. Scores measure optical variability. "
             "Simulations include empty windows.", color=MUTED, fontsize=10)
    fig.savefig(path, dpi=180, facecolor="white")
    plt.close(fig)
