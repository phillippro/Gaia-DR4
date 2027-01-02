"""Draw the vector figure for the Letter from the bundled local tables."""
import argparse
from pathlib import Path
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Patch, Polygon
from matplotlib.lines import Line2D
import numpy as np

from select_stars import HOME, OUT, LABELS, read
from summarize import col, matching

ROOT = HOME.parent
FIGS = ROOT / "source/figures"
INK = "#000000"
GREY = "#000000"
LIGHT = "#A0B3C0"
GRID = "#DDE6EC"
BLUE = "#205E9C"
RUST = "#AF421C"
TEAL = "#006F6A"
STEEL = "#BCCFD8"
PALE = "#E9F4F3"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "text.color": INK,
        "font.size": 8.6,
        "axes.labelsize": 8.8,
        "axes.labelcolor": INK,
        "axes.linewidth": 0.7,
        "axes.edgecolor": "#90A4B2",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.axisbelow": True,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "xtick.major.size": 2.7,
        "ytick.major.size": 2.7,
        "xtick.major.pad": 3,
        "ytick.major.pad": 3,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "grid.color": GRID,
        "grid.linewidth": 0.55,
        "legend.frameon": False,
        "legend.fontsize": 8.1,
        "legend.handletextpad": 0.5,
        "legend.handlelength": 1.6,
        "legend.columnspacing": 0.9,
        "savefig.facecolor": "white",
        "axes.unicode_minus": True,
    }
)


def arrow(ax, a, b, color, width=1.3, size=8.4, z=5):
    ax.add_patch(
        FancyArrowPatch(
            a,
            b,
            arrowstyle="-|>",
            linewidth=width,
            mutation_scale=size,
            color=color,
            shrinkA=0.0,
            shrinkB=0.0,
            zorder=z,
            clip_on=False,
            joinstyle="miter",
        )
    )


def label(ax, x, y, s, col=INK, sz=8, ha="center", va="center", **kwargs):
    ax.text(x, y, s, ha=ha, va=va, fontsize=sz, color=col, zorder=10, **kwargs)


def diagram(fig):
    """Orthographic view of the 3-D field-center construction in the geometry guide."""
    ax = fig.add_axes([0.004, 0.512, 0.464, 0.477])
    gold, slate = "#946200", "#445F75"
    phi = np.pi / 4
    ax.axis("off")
    ax.set_xlim(-1.13, 1.48)
    ax.set_ylim(-0.73, 1.22)
    ax.set_aspect("equal")
    al, h, n = np.eye(3)
    spin = h.copy()
    sun = np.array([0.5, np.cos(phi), 0.5])
    p = sun - n * (sun @ n)
    q = np.cross(n, p)
    np.testing.assert_allclose(
        [sun @ sun, spin @ sun, p @ q, q @ al], [1, np.cos(phi), 0, -np.cos(phi)], atol=1e-14
    )
    np.testing.assert_allclose(np.cross(spin, n), al, atol=1e-14)
    np.testing.assert_allclose([n @ p, n @ q, q @ al], [0, 0, -(p @ h)], atol=1e-14)
    # Rotate an orthonormal camera basis so the AL vector slopes 12 deg down.
    a, b = np.deg2rad([49, 246])
    camera = np.array(
        [[np.cos(b), np.sin(b), 0], [-np.sin(b) * np.cos(a), np.cos(b) * np.cos(a), np.sin(a)]]
    )
    roll = np.deg2rad(-12) - np.arctan2(*((camera @ al)[::-1]))
    c, s = np.cos(roll), np.sin(roll)
    camera = np.array([[c, -s], [s, c]]) @ camera
    np.testing.assert_allclose(camera @ camera.T, np.eye(2), atol=1e-14)

    def project(w):
        return np.asarray(w) @ camera.T

    def seg(x, y, colour, width=0.85, style="-", z=2):
        ax.plot(*project([x, y]).T, lw=width, ls=style, color=colour, zorder=z)

    def vec(w, colour, width=1.55):
        arrow(ax, (0, 0), project(w), colour, width, 9.4, 6)

    box = [-1.16 * al - 0.34 * h, 1.13 * al - 0.34 * h, 1.13 * al + 0.98 * h, -1.16 * al + 0.98 * h]
    ax.add_patch(Polygon(project(box), facecolor="#F0F6FA", lw=0.8, ec="#B9CEDC", zorder=0))
    for x in [-0.76, -0.38, 0.38, 0.76]:
        seg(x * al - 0.34 * h, x * al + 0.98 * h, GRID, 0.5)
    for y in [0.33, 0.66]:
        seg(-1.16 * al + y * h, 1.13 * al + y * h, GRID, 0.5)
    # The Sun sits away from the plane. Its perpendicular foot gives p.
    seg(-1.16 * al, 0 * al, slate, 0.85)
    seg(-0.34 * h, 0 * h, LIGHT, 0.8)
    seg(p, sun, gold, 1, (0, (2, 1.6)), 5)
    # Project the rotated vector back onto the negative scan axis.
    foot = (q @ al) * al
    seg(q, foot, RUST, 0.95, (0, (2.2, 1.7)), 5)
    seg(0 * al, foot, RUST, 2.3, z=5)
    ax.plot(*project(foot), "s", ms=4.0, mfc=RUST, mec="white", mew=0.5, zorder=7)
    # The right-angle mark lies in the sky plane, like the two vectors.
    corner = 0.19 * np.array([p, p + q, q])
    ax.plot(*project(corner).T, lw=0.8, color=slate, zorder=4)
    vec(1.21 * al, slate, 1.0)
    vec(1.12 * spin, TEAL, 1.28)
    vec(n, INK, 1.25)
    vec(sun, gold)
    vec(p, BLUE)
    vec(q, RUST)
    # Exact 3D arc of the solar aspect angle.
    t = np.linspace(0, phi, 50)[:, None]
    perp = (sun - spin * (sun @ spin)) / np.sin(phi)
    curved = 0.45 * (np.cos(t) * spin + np.sin(t) * perp)
    # The projected parallax arrow is drawn in front of this curve.
    ax.plot(*project(curved).T, color=gold, lw=0.85, zorder=4)
    ax.plot(0, 0, "o", ms=5.6, mec="white", mew=0.6, mfc=INK, zorder=8)
    label(ax, -0.150, -0.152, "Gaia", INK, 8.25, "right", weight="bold")
    label(ax, 0.575, 1.052, r"Spin axis $\mathbf{z}$ (AC)", TEAL, 8.25, weight="bold")
    label(ax, 0.91, -0.205, r"AL $\mathbf{l}$", slate, 8.2, "left", weight="bold")
    label(ax, 0.592, -0.586, r"To star $\mathbf{n}$", INK, 8.5, "left", weight="bold")
    label(ax, 1.01, 0.228, r"Sun $\mathbf{s}$", gold, 8.2, "left", weight="bold")
    label(ax, 0.785, 0.58, r"$\mathbf{p}$", BLUE, 10.0, weight="bold")
    label(ax, -0.322, 0.616, r"$\mathbf{q}$", RUST, 10.0, weight="bold")
    label(ax, -0.607, -0.034, r"$q_{\rm AL}\simeq-0.71$", RUST, 7.8)
    label(ax, 0.65, 0.292, r"$\xi$", gold, 9.6)
    label(
        ax,
        -0.770,
        0.391,
        "Sky plane",
        slate,
        7.6,
        rotation=np.rad2deg(np.arctan2(*project(h)[::-1])),
    )
    return ax


def time_plot(fig, t, x, q, examples):
    ax = fig.add_axes([0.545, 0.613, 0.433, 0.331])
    ax.grid(axis="y")
    ax.axhline(0, color=LIGHT, lw=0.67)
    ax.axhline(-1 / np.sqrt(2), ls=(0, (3, 2)), color=RUST, lw=0.88, alpha=0.8)
    ax.scatter(t, x, s=16.5, c=BLUE, marker="o", lw=0.3, ec="white", zorder=3)
    ax.scatter(t, q, s=13.0, c=RUST, marker="s", lw=0.34, ec="white", zorder=4)
    ax.scatter(
        np.tile(t[examples], 2),
        np.r_[x[examples], q[examples]],
        s=62,
        marker="o",
        facecolors="none",
        edgecolors=GREY,
        lw=0.82,
        zorder=8,
    )
    ax.set_xlim(2014.87, 2020.13)
    ax.set_ylim(-1.01, 0.98)
    ax.set_yticks([-0.7, 0, 0.7])
    ax.set_yticklabels(["−0.7", "0", "+0.7"])
    ax.set_xticks(np.arange(2015, 2021))
    ax.ticklabel_format(axis="x", useOffset=False, style="plain")
    ax.set_xlabel("Observation year", labelpad=3)
    ax.set_ylabel("Along-scan factor", labelpad=3)
    ax.text(
        0.98,
        0.6,
        r"Parallax $p_{\rm AL}$",
        color=INK,
        fontsize=8.2,
        ha="right",
        va="center",
        transform=ax.transAxes,
        bbox=dict(fc="white", ec="none", pad=0.32),
    )
    ax.text(
        0.98,
        0.057,
        r"Rotated $q_{\rm AL}$",
        color=INK,
        fontsize=8.2,
        ha="right",
        va="center",
        transform=ax.transAxes,
    )
    return ax


def response_plot(fig, path):
    sample = list(read(path / "circular.tsv"))
    star = list(read(OUT / "tau_power.tsv"))
    periods, lo, median, hi = [col(sample, k) for k in ("period", "low", "median", "high")]
    assert np.allclose(periods, col(star, "period"))
    tau = col(star, "power")
    a = fig.add_axes([0.09, 0.104, 0.37, 0.352])
    a.axvspan(310, 410, color=PALE, lw=0, zorder=-4)
    a.axvline(365.25, color=GREY, ls=(0, (1.5, 2.1)), lw=0.9, zorder=1)
    a.fill_between(periods, lo, hi, color=STEEL, lw=0, alpha=0.88, zorder=1)
    a.plot(periods, median, color=INK, lw=1.5, zorder=3)
    a.plot(periods, tau, color=RUST, lw=1.43, zorder=4, ls=(0, (4, 1.6)))
    case = json.loads((OUT / "cases.json").read_text())["tau"]
    assert case["period"] == 385.2
    (value,) = tau[periods == case["period"]]
    fixed = case["precision"]["power"]
    assert np.isclose(value, case["power385"]) and 0 <= fixed <= value <= 1
    assert np.isclose(fixed, case["precision"]["C"] ** 2)
    a.scatter([385.2], [value], s=21, c=RUST, ec="white", lw=0.66, zorder=5)
    a.annotate(
        r"$f_W(P)$" + "\n" + f"{value:.1%}",
        xy=(385.2, value),
        xytext=(442, 0.883),
        arrowprops=dict(arrowstyle="-", shrinkA=4, shrinkB=3, color=RUST, lw=0.8),
        fontsize=7.95,
        color=INK,
        ha="left",
        va="center",
    )
    a.scatter([385.2], [fixed], marker="D", s=26, c=TEAL, ec="white", lw=0.65, zorder=6)
    a.annotate(
        r"K26 $C_W^2$" + "\n" + f"{fixed:.1%}",
        xy=(385.2, fixed),
        xytext=(442, 0.55),
        arrowprops=dict(arrowstyle="-", shrinkA=4, shrinkB=3, color=TEAL, lw=0.8),
        fontsize=7.95,
        color=INK,
        ha="left",
        va="center",
    )
    a.set_xlim(210, 510)
    a.set_ylim(0, 1.076)
    a.set_xticks([210, 310, 365.25, 410, 510])
    a.set_xticklabels(["210", "310", "365", "410", "510"])
    a.set_xlabel("Trial circular period (days)", labelpad=3.2)
    a.set_ylabel(r"Squared overlap")
    a.set_yticks([0, 0.25, 0.5, 0.75, 1])
    a.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
    a.grid(axis="y")
    a.legend(
        handles=[
            Line2D([], [], color=INK, lw=1.55, label="Median"),
            Patch(facecolor=STEEL, label="10–90%"),
            Line2D([], [], color=RUST, lw=1.4, ls=(0, (4, 1.6)), label="τ Ceti"),
        ],
        loc="upper left",
        borderaxespad=0.28,
        fontsize=7.7,
        labelspacing=0.3,
    )


def tag(fig, x, y, letter):
    fig.text(
        x, y, "(" + letter + ")", weight="bold", color="black", fontsize=10, ha="left", va="top"
    )


def inclination(fig):
    values = [
        r for r in read(ROOT / "extension/results/geometry_stars.tsv") if float(r["G"]) < 4
    ]
    assert len(values) == 39
    a = fig.add_axes([0.595, 0.104, 0.356, 0.352])
    a.plot([-1.0, 1.0], [-1.0, 1.0], lw=1.0, ls=(0, (4, 2)), color=INK, zorder=0)
    a.axhline(0.0, color=LIGHT, lw=0.7, zorder=0)
    a.axvline(0.0, color=LIGHT, lw=0.7, zorder=0)
    for yes, marker, c, title in [
        (True, "o", BLUE, "310–410 d"),
        (False, "s", RUST, "Adjacent intervals"),
    ]:
        points = [r for r in values if (r["interval"] == "year") == yes]
        assert len(points) == (31 if yes else 8)
        a.scatter(
            col(points, "predicted_ci"),
            col(points, "ci"),
            s=22,
            facecolors=c if yes else "white",
            edgecolors="white" if yes else c,
            lw=0.55 if yes else 1.2,
            marker=marker,
            zorder=3 if yes else 4,
        )
    ticks = [-1.0, -0.5, 0, 0.5, 1.0]
    a.set(xlim=(-1.09, 1.09), ylim=(-1.09, 1.09), xticks=ticks, yticks=ticks)
    a.set_xticklabels(["−1", "−0.5", "0", "0.5", "1"])
    a.set_yticklabels(["−1", "−0.5", "0", "0.5", "1"])
    a.set_xlabel(r"Annual prediction  $-\sin\beta$", labelpad=2.5)
    a.set_ylabel(r"Published  $\cos i$", labelpad=2.8)
    # Leave the small plotting area clear of a legend. The symbols are in the caption.
    return a


def geometry(path):
    visits = list(read(OUT / "tau_visits.tsv"))
    t = 2017.5 + col(visits, "t_day") / 365.25
    x, y = col(visits, "p_al"), col(visits, "p_ac")
    examples = [1, 32]
    assert len(t) == 59
    assert [visits[i]["transit_id"] for i in examples] == ["25874272532844968", "62681185688110902"]
    np.testing.assert_allclose(x[examples], [0.517, -0.487], atol=5e-4)
    np.testing.assert_allclose(y[examples], [0.7065, 0.7065], atol=5e-5)
    fig = plt.figure(figsize=(7.14, 4.96))
    diagram(fig)
    time_plot(fig, t, x, -y, examples)
    response_plot(fig, path)
    inclination(fig)
    for x, y, letter in [
        (0.015, 0.99, "a"),
        (0.482, 0.99, "b"),
        (0.015, 0.510, "c"),
        (0.497, 0.510, "d"),
    ]:
        tag(fig, x, y, letter)
    return fig


def bin_label(k):
    if k == "<3":
        return "<3"
    if k == "18+":
        return "≥18"
    return k.replace("-", "–")


def outcome(path):
    fields = list(read(path / "fields_by_G.tsv"))
    sample = [r for r in read(path / "orbits_by_G.tsv") if r["interval"] == "year"]
    shifts = [r for r in read(path / "changes.tsv") if r["interval"] == "year"]
    assert [r["band"] for r in fields] == LABELS
    bands = np.arange(len(LABELS))
    fig = plt.figure(figsize=(7.14, 6.38))
    axes = [
        fig.add_axes((0.139, y, 0.84, h))
        for y, h in [(0.754, 0.187), (0.545, 0.178), (0.333, 0.177)]
    ]
    a, b, c = axes
    for ax in axes:
        ax.set_xlim(-0.48, 8.48)
        ax.set_xticks(bands)
        ax.set_xticklabels([bin_label(q) for q in LABELS], fontsize=8.1)
        ax.grid(axis="y", zorder=0)
        ax.axvspan(-0.5, 1.5, facecolor="#EDF5F9", lw=0, zorder=-2)
        ax.axvline(3.5, ls=(0, (2, 3)), color=LIGHT, lw=0.8)
    for ax in (a, b):
        ax.tick_params(axis="x", length=0, labelbottom=False)

    def transform(z):
        return np.arcsinh(np.array(z) / 8.0)

    rawticks = np.array([-500, -100, -20, 0, 20, 100])
    a.axhline(0, color="#70777B", lw=0.86, ls=(0, (3, 2)))
    a.set_yticks(transform(rawticks))
    a.set_yticklabels([str(k).replace("-", "−") for k in rawticks])
    a.set_ylim(transform([-840, 170]))
    a.set_ylabel("AL offset (μas)", labelpad=3)
    x = transform(col(fields, "median"))
    a.errorbar(
        bands,
        x,
        yerr=np.array([x - transform(col(fields, "low")), transform(col(fields, "high")) - x]),
        ls="none",
        fmt="D",
        color=TEAL,
        lw=1.55,
        capsize=3.1,
        ms=5.5,
        markeredgecolor=TEAL,
        markeredgewidth=1.05,
        zorder=3,
    )
    b.axhline(0.5, ls=(0, (3, 2)), color="#646A6F", lw=0.86)
    b.set_ylim(-0.055, 1.08)
    b.set_yticks([0, 0.25, 0.5, 0.75, 1])
    b.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
    b.set_ylabel("Fraction with " + r"$C_W>0$", labelpad=3)
    c.set_yscale("log")
    c.set_yticks([0.01, 0.1, 1, 10, 100])
    c.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
    c.minorticks_off()
    c.set_ylabel("Absolute change (%)", labelpad=3)
    c.set_xlabel(r"Apparent magnitude $G$ (mag)", labelpad=2.0)
    symbols = {
        "main": ("o", BLUE, BLUE, 0.115, "Main run"),
        "supp": ("s", RUST, "white", -0.115, "Supplementary run"),
    }
    handles = [
        Line2D(
            [], [], ls="none", marker="D", ms=5.2, mfc=TEAL, mec=TEAL, label="Comparison stars"
        )
    ]
    for name, (marker, color, face, dx, title) in symbols.items():
        handles.append(
            Line2D(
                [],
                [],
                ls="none",
                marker=marker,
                ms=5.5,
                mew=1.28,
                mfc=face,
                mec=color,
                label=title,
            )
        )
    cmin, cmax = 0.01, 100.0
    for r in sample:
        name = r["run"]
        k = r["band"]
        marker, color, face, dx, title = symbols[name]
        if sum(1 for t in sample if t["band"] == k) == 1:
            dx = 0
        z = LABELS.index(k) + dx

        def point(ax, l, m, h):
            ax.vlines(z, l, h, color=color, lw=1.1, zorder=2)
            ax.hlines([l, h], z - 0.063, z + 0.063, lw=1.05, color=color, zorder=2)
            ax.plot(z, m, marker, mec=color, mfc=face, mew=1.25, ms=5.8, zorder=3)

        point(b, *[float(r[t]) for t in ("low", "p", "high")])
        u = 100 * abs(
            col([t for t in shifts if t["run"] == name and t["band"] == k], "delta_s")
        )
        assert len(u) == int(r["n"]) and np.isclose(np.median(u), float(r["percent"]))
        q = np.percentile(u, [25, 50, 75])
        assert q[0] > 0
        cmin = min(cmin, q[0])
        cmax = max(cmax, q[2])
        point(c, *q)
    c.set_ylim(cmin * 0.58, cmax * 1.8)
    fig.legend(
        handles=handles,
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.55, 1.006),
        fontsize=8.6,
        handletextpad=0.15,
        columnspacing=2.2,
        frameon=False,
    )
    # Separate horizontal scale for precision. The entire fourth panel
    # comes from the supplementary run, irrespective of period.
    d = fig.add_axes((0.139, 0.071, 0.84, 0.170))
    rows = [r for r in read(path / "orbits.tsv") if float(r["G"]) < 4]
    assert len(rows) == 39 and all(r["run"] == "supp" for r in rows)
    d.set_xscale("log")
    d.set_xlim(.48, 128)
    d.set_xticks([.5, 1, 2, 5, 10, 20, 50, 100])
    d.set_xticklabels(["0.5", "1", "2", "5", "10", "20", "50", "100"])
    d.minorticks_off()
    d.set_ylim(-1.16, 1.16)
    d.set_yticks([-1, -.5, 0, .5, 1])
    d.set_yticklabels(["−1", "−0.5", "0", "0.5", "1"])
    d.set_xlabel(r"$Q =$ semimajor axis / formal uncertainty", labelpad=2.2)
    d.set_ylabel(r"Signed cosine $C_W$", labelpad=3)
    d.grid(axis="y")
    d.axhline(0, color="#646A6F", lw=0.85, ls=(0, (3, 2)))
    d.axvline(5, ls=(0, (2, 3)), lw=1.1, color="#687C8C")
    for central, marker, edge, face, label in [
        (True, "o", "#923511", RUST, "310–410 days"),
        (False, "^", "#354656", "white", "Adjacent intervals"),
    ]:
        subset = [r for r in rows if (r["interval"] == "year") == central]
        assert len(subset) == (31 if central else 8)
        d.scatter(col(subset, "q"), col(subset, "C"), marker=marker,
                  edgecolor=edge, facecolor=face, s=19 if central else 24,
                  lw=.54 if central else 1.05, zorder=3, label=label)
    d.legend(loc="lower left", frameon=False, fontsize=7.7,
             handlelength=1.0, handletextpad=0.3, labelspacing=0.20, borderaxespad=.16)
    d.text(.992, .962, r"$G<4$", fontsize=8.5, color=INK, va="top", ha="right",
           transform=d.transAxes)
    for letter, y in zip("abcd", [0.954, 0.733, 0.52, .250]):
        tag(fig, 0.009, y, letter)
    return fig


def joint():
    fig = plt.figure(figsize=(7.14, 6.62))
    handles = [
        Line2D([], [], ls="none", marker="o", ms=4, color=BLUE, label="Data"),
        Line2D([], [], ls=(0, (4, 2)), lw=1.23, color=RUST, label="Published orbit"),
        Line2D([], [], lw=1.38, color=TEAL, label="Joint RV fit"),
        Line2D(
            [],
            [],
            ls="none",
            marker="D",
            ms=3.8,
            mfc=TEAL,
            mec=TEAL,
            label="Joint fit at each scan",
        ),
    ]
    fig.legend(
        handles=handles,
        ncol=4,
        loc="upper center",
        bbox_to_anchor=(0.51, 1.006),
        fontsize=8.25,
        handletextpad=0.46,
        columnspacing=1.36,
    )
    for j, prefix in enumerate(["tau", "hd"]):
        origin = [0.108, 0.606][j]
        star = ["τ Ceti", "HD 33564"][j]
        rvname = ["ESPRESSO", "ELODIE"][j]
        period = [385.2, 399.8][j]
        data = list(read(OUT / (prefix + "_intercept_data.tsv")))
        curve = list(read(OUT / (prefix + "_intercept_curve.tsv")))
        for i, (name, y) in enumerate([("V", 0.731), ("G", 0.403), ("H", 0.075)]):
            z = matching(data, "block", name)
            a = fig.add_axes([origin, y, 0.377, 0.199])
            tag(fig, origin - 0.101, y + 0.223, "abcdef"[2 * i + j])
            a.grid(axis="y")
            a.axhline(0, lw=0.6, color=LIGHT, zorder=1)
            isvel = name == "V"
            obs = col(z, "observed")
            sigma = col(z, "sigma")
            if isvel:
                xx = col(z, "phase")
                a.set_xlim(-0.018, 1.018)
                a.set_xticks([0, 0.25, 0.5, 0.75, 1])
                a.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
                a.set_xlabel(f"{star} phase ({period:.1f} d)")
                a.set_ylabel(rvname + r" (m s$^{-1}$)")
                a.set_ylim([(-79, 34), (-360, 370)][j])
                a.set_yticks([[-75, -50, -25, 0, 25], [-300, -150, 0, 150, 300]][j])
                for key, color, style in [("nominal", RUST, (0, (4, 2))), ("joint", TEAL, "-")]:
                    a.plot(
                        col(curve, "phase"),
                        col(curve, key),
                        ls=style,
                        color=color,
                        lw=1.35,
                        zorder=4,
                    )
                a.errorbar(
                    xx,
                    obs,
                    yerr=sigma,
                    fmt="o",
                    ms=[2.7, 4.1][j],
                    color=BLUE,
                    ecolor=BLUE,
                    mew=0,
                    elinewidth=0.72,
                    alpha=[0.82, 0.93][j],
                    zorder=3,
                )
            else:
                xx = col(z, "nominal") / 1000
                obs = obs / 1000
                sigma = sigma / 1000
                pred = col(z, "joint") / 1000
                a.set_xlabel("Published displacement (mas)")
                a.set_ylabel(["", "Gaia AL (mas)", "Hipparcos AL (mas)"][i])
                low, high = np.min(xx), np.max(xx)
                l = low - 0.08 * (high - low)
                h = high + 0.08 * (high - low)
                a.set_xlim(l, h)
                if i == 1:
                    a.set_xticks([-0.3, -0.15, 0, 0.15, 0.3])
                    a.set_yticks([-1, -0.5, 0, 0.5, 1])
                    a.set_ylim(-1.25, 1.25)
                else:
                    a.set_xticks(
                        [np.array([0.0, 0.2, 0.4, 0.6]), np.array([-0.3, -0.2, -0.1, 0, 0.1])][
                            j
                        ]
                    )
                    a.set_yticks([[-3, -1.5, 0, 1.5, 3], [-6, -3, 0, 3, 6]][j])
                    a.set_ylim([(-3.4, 3.4), (-6.5, 6.5)][j])
                a.errorbar(
                    xx,
                    obs,
                    yerr=sigma,
                    fmt="o",
                    ms=3.0,
                    color=BLUE,
                    ecolor="#9CB5D2",
                    mew=0,
                    alpha=0.77,
                    elinewidth=0.56,
                    zorder=2,
                )
                a.plot([l, h], [l, h], lw=1.25, ls=(0, (4, 2)), color=RUST, zorder=4)
                a.scatter(
                    xx,
                    pred,
                    s=10,
                    marker="D",
                    color=TEAL,
                    edgecolors="white",
                    lw=0.14,
                    zorder=3,
                )
                assert min(obs) >= a.get_ylim()[0] and max(obs) <= a.get_ylim()[1]
    return fig


def recovery():
    """Central injections on unchanged field visits. The horizontal offsets separate the symbols."""
    rows = {(r["group"], r["method"]): r for r in read(ROOT / "extension/results/search.tsv")}
    fig = plt.figure(figsize=(7.14, 2.66))
    left = fig.add_axes((0.085, 0.198, 0.564, 0.598))
    right = fig.add_axes((0.74, 0.198, 0.235, 0.598))
    styles = [
        ("sky", "o", "#353941", "#353941", "No offset"),
        ("free", "s", RUST, "white", "Free offset"),
        ("calibrated", "D", TEAL, TEAL, "Bin median prior"),
        ("zero", "^", BLUE, "white", "Zero mean prior"),
    ]
    handles = []
    for ax in (left, right):
        ax.grid(axis="y", zorder=-1)
        ax.set_axisbelow(True)
    left.axvspan(-0.5, 1.5, facecolor="#EDF5F9", lw=0, zorder=-3)
    left.axvline(3.5, ls=(0, (2, 3)), color=LIGHT, lw=0.8)
    for j, (name, m, c, fc, title) in enumerate(styles):
        dx = (j - 1.5) * 0.185
        props = dict(
            marker=m, mec=c, mfc=fc, mew=1.0 if fc == "white" else 0.7, ms=4.6, ls="none"
        )
        handles.append(Line2D([], [], label=title, **props))
        vals = np.array([float(rows[l, name]["year"]) for l in LABELS])
        left.plot(np.arange(len(vals)) + dx, vals, **props)
        high = rows["<4", name]
        right.plot(
            np.arange(3) + dx, [float(high[k]) for k in ("year01", "year", "year10")], **props
        )
    left.set(xticks=np.arange(9), xlim=(-0.52, 8.52), ylim=(0, 50), yticks=np.arange(0, 51, 10))
    left.set_xticklabels([bin_label(k) for k in LABELS], fontsize=7.7)
    left.set_xlabel(r"Apparent magnitude $G$ (mag)", labelpad=3.4)
    left.set_ylabel("Orbits recovered (%)", labelpad=3.1)
    right.set(
        xticks=np.arange(3), xlim=(-0.49, 2.49), ylim=(-1, 26), yticks=np.arange(0, 26, 5)
    )
    right.set_xticklabels(["1%", "5%", "10%"])
    right.set_xlabel("Upper tail of scores", labelpad=3.4)
    right.text(
        0.04, 0.94, r"$G<4$", ha="left", va="top", transform=right.transAxes, fontsize=8.5
    )
    fig.legend(
        handles=handles,
        ncol=4,
        loc="upper center",
        bbox_to_anchor=(0.528, 1.002),
        fontsize=8.35,
        handletextpad=0.25,
        columnspacing=1.4,
    )
    tag(fig, 0.012, 0.90, "a")
    tag(fig, 0.682, 0.90, "b")
    return fig


def savefig(fig, name, out=FIGS):
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        out / (name + ".pdf"),
        metadata=dict(Creator="Matplotlib", Author="", CreationDate=None, ModDate=None),
    )
    plt.close(fig)
    print("Wrote", name)


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("--preview", type=Path, help="Internal rendering check from interim data")
    opt.add_argument("--out", type=Path)
    opt.add_argument("--only", choices=["joint", "geometry", "sample", "recovery"])
    arg = opt.parse_args()
    if arg.preview:
        assert arg.out and arg.out.resolve() != FIGS.resolve()
    root = arg.preview or OUT
    dest = arg.out or FIGS
    for name, func in [
        ("joint", joint),
        ("recovery", recovery),
        ("sample", lambda: outcome(root)),
        ("geometry", lambda: geometry(root)),
    ]:
        if arg.only in (None, name):
            savefig(func(), name, dest)
