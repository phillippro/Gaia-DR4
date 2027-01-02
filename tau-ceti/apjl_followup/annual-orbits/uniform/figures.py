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

from case_inputs import TAU
from select_stars import DATA, HOME, OUT, LABELS, read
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
    """Orthographic drawing of the off-center construction in Gaia_AL, p. 1."""
    ax = fig.add_axes([0.004, 0.518, 0.465, 0.47])
    ax.axis("off")
    ax.set_aspect("equal")
    ax.set_xlim(-1.27, 1.32)
    ax.set_ylim(-0.665, 1.17)
    navy, purple, gold = "#18344D", "#8543A0", "#AB6800"
    blue, red, green = "#0077B8", "#CC4224", "#007C6B"

    # Coordinates are along scan, across scan, and toward the star.
    # The 12 degree field angle is exaggerated. Fix the solar aspect
    # angle in three dimensions before projecting into the drawing.
    al, h, n = np.eye(3)
    zeta, xi, phase = np.deg2rad([12, 45, 43])
    spin = np.cos(zeta) * h + np.sin(zeta) * n
    radial = np.cos(phase) * al + np.sin(phase) * np.cross(al, spin)
    sun = np.cos(xi) * spin + np.sin(xi) * radial
    p = sun - (sun @ n) * n
    q = np.cross(n, p)
    pac = (p @ h) * h
    qal = (q @ al) * al
    np.testing.assert_allclose(np.cross(spin, n) / np.cos(zeta), al, atol=1e-14)
    np.testing.assert_allclose(
        [sun @ sun, spin @ sun, spin @ h, p @ n, q @ n, p @ q, q @ al],
        [1, np.cos(xi), np.cos(zeta), 0, 0, 0, -(p @ h)], atol=1e-14,
    )
    np.testing.assert_allclose(q @ al, (np.sin(zeta) * (n @ sun) - np.cos(xi)) / np.cos(zeta))

    # The sightline projects vertically, so the dashed segment from s
    # to p visibly follows the normal to the tangent plane.
    a, b = np.deg2rad([17, 37])
    right = np.cos(a) * al + np.sin(a) * h
    up = np.sin(b) * np.cross(n, right) + np.cos(b) * n
    camera = np.stack((right, up))
    np.testing.assert_allclose(camera @ camera.T, np.eye(2), atol=1e-14)

    def view(v):
        return np.asarray(v) @ camera.T

    def line(points, color, lw=0.8, z=2, style="-"):
        ax.plot(*view(points).T, color=color, lw=lw, ls=style, zorder=z, solid_capstyle="round")

    def vec(v, color, lw=1.3, z=5):
        arrow(ax, (0, 0), view(v), color, lw, 8.2, z)

    base = np.zeros(3)
    left, right_edge, front, back = -1.02, 1.02, -0.65, 1.07
    corners = [(left, front), (right_edge, front), (right_edge, back), (left, back)]
    box = [x * al + y * h for x, y in corners]
    ax.add_patch(Polygon(view(box), facecolor="#EEF6FB", lw=0.65, ec="#B5CDDD", zorder=0))
    for x in np.arange(-4, 5) * 0.204:
        if x:
            line([x * al + y * h for y in (front, back)], "#D6E6F0", 0.4, 1)
    for y in [-0.43, -0.215, 0.215, 0.43, 0.645, 0.86]:
        line([x * al + y * h for x in (left, right_edge)], "#D6E6F0", 0.4, 1)
    line([left * al, base], navy, 0.65)
    line([front * h, base], navy, 0.65)
    vec(1.15 * al, navy, 1.05)
    vec(1.10 * n, navy, 1.25)
    vec(1.48 * h, green, 1.05)
    vec(1.24 * spin, purple, 1.45)
    vec(sun, gold, 1.5)
    dash = (0, (2.8, 1.65))
    for u, v, color in [(sun, p, gold), (p, pac, blue), (q, qal, red)]:
        line([u, v], color, 0.98, 4, dash)
    vec(p, blue, 1.5, 7)
    vec(q, red, 1.5, 7)
    for component, color in [(pac, blue), (qal, red)]:
        line([base, component], color, 2.6, 6)
        ax.plot(*view(component), "o", ms=4.2, mec="none", mfc=color, zorder=8)

    # Draw both arcs in their physical planes, then project them.
    t = np.linspace(0, xi, 50)[:, None]
    line(0.78 * (np.cos(t) * spin + np.sin(t) * radial), gold, 1.0, 4)
    t = np.linspace(0, np.pi / 2, 50)[:, None]
    line(0.44 * (np.cos(t) * p + np.sin(t) * q), navy, 0.9, 4)
    ax.plot(0, 0, "o", ms=5.6, mec="white", mew=0.65, mfc=navy, zorder=9)

    label(ax, -0.115, -0.140, "Gaia", navy, 7.5, "right", weight="bold")
    label(ax, -0.043, 0.955, r"$\mathbf{n}$  Star", navy, 8.1, weight="bold")
    label(ax, 0.363, 1.044, r"$\mathbf{z}$  Spin axis", purple, 8.1, weight="bold")
    label(ax, 0.493, 0.912, r"+AC  $\mathbf{h}$", green, 7.9, "left", weight="bold")
    label(ax, 0.775, 0.762, r"$\mathbf{s}$  Sun", gold, 8.1, "left", weight="bold")
    label(ax, 1.090, -0.343, r"+AL  $\mathbf{l}$", navy, 8, weight="bold")
    label(ax, *(view(p) + [0.085, 0.012]), r"$\mathbf{p}$", blue, 9.6)
    label(ax, *(view(q) + [-0.075, 0.045]), r"$\mathbf{q}$", red, 9.6)
    label(ax, 0.110, 0.509, r"$p_{\rm AC}$", blue, 8.0)
    label(ax, -0.62, -0.025, r"$q_{\rm AL}$", red, 8.0)
    label(ax, -0.120, 0.299, r"$90^\circ$", navy, 7.9)
    label(ax, 0.505, 0.731, r"$45^\circ$", gold, 7.8)
    label(ax, -1.20, -0.445, "Tangent plane", navy, 7.7, "left", weight="bold")
    return ax


def time_plot(fig, t, x, q):
    ax = fig.add_axes([0.545, 0.613, 0.433, 0.331])
    ax.grid(axis="y")
    ax.axhline(0, color=LIGHT, lw=0.67)
    ax.axhline(-1 / np.sqrt(2), ls=(0, (3, 2)), color=RUST, lw=0.88, alpha=0.8)
    ax.scatter(t, x, s=16.5, c=BLUE, marker="o", lw=0.3, ec="white", zorder=3)
    ax.scatter(t, q, s=13.0, c=RUST, marker="s", lw=0.34, ec="white", zorder=4)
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
        color=BLUE,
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
        color=RUST,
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
        f"Maximum\n{value:.1%}",
        xy=(385.2, value),
        xytext=(436, 0.883),
        arrowprops=dict(arrowstyle="-", shrinkA=4, shrinkB=3, color=RUST, lw=0.8),
        fontsize=7.95,
        color=INK,
        ha="left",
        va="center",
    )
    a.scatter([385.2], [fixed], marker="D", s=26, c=TEAL, ec="white", lw=0.65, zorder=6)
    a.annotate(
        f"K26 orbit\n{fixed:.1%}",
        xy=(385.2, fixed),
        xytext=(436, 0.58),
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
    a.set_xlabel("Orbital period (days)", labelpad=3.2)
    a.set_ylabel("Orbital power absorbed (%)")
    a.set_yticks([0, 0.25, 0.5, 0.75, 1])
    a.set_yticklabels(["0", "25", "50", "75", "100"])
    a.grid(axis="y")
    a.legend(
        handles=[
            Line2D([], [], color=INK, lw=1.55, label="Sample median"),
            Patch(facecolor=STEEL, label="10th–90th pct."),
            Line2D([], [], color=RUST, lw=1.4, ls=(0, (4, 1.6)), label="τ Ceti"),
        ],
        loc="upper left",
        borderaxespad=0.28,
        bbox_to_anchor=(0, 0.952),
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
    # The K26 case is separate from the Gaia orbital sample. Use the
    # catalog latitude and the same inclination as the 385.2-day RV test.
    assert all(r["source_id"] != TAU for r in values)
    (case,) = (r for r in read(DATA / "case_elements.tsv") if r["source_id"] == TAU)
    (star,) = (r for r in read(DATA / "field_parent.tsv.gz") if r["source_id"] == TAU)
    assert float(case["P"]) == 385.2 and float(star["G"]) < 4
    x = -np.sin(np.deg2rad(float(star["ecl_lat"])))
    y = np.cos(np.deg2rad(float(case["inc"])))
    a.scatter([x], [y], marker="D", s=32, c=TEAL, ec="white", lw=0.65, zorder=5)
    a.annotate(
        "τ Ceti",
        xy=(x, y),
        xytext=(0.21, 0.94),
        arrowprops=dict(arrowstyle="-", shrinkA=2, shrinkB=4, color=TEAL, lw=0.8),
        fontsize=8.2,
        color=TEAL,
        ha="center",
        va="center",
        zorder=6,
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
    p_al, q_al = col(visits, "p_al"), -col(visits, "p_ac")
    assert len(t) == 59
    np.testing.assert_allclose([p_al.min(), p_al.max()], [-0.721, 0.720], atol=5e-4)
    np.testing.assert_allclose([q_al.min(), q_al.max()], [-0.729, -0.701], atol=5e-4)
    fig = plt.figure(figsize=(7.14, 4.96))
    diagram(fig)
    time_plot(fig, t, p_al, q_al)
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
