"""Private figures. Only posterior summaries and selected trajectories are plotted."""
import json
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
from scipy.stats import chi2
from secular import OUT
from variants import draws
from imaging import sky, pa, CASES, IMAGE_JD, DATES, XY, PA, SIG_T, RHO

INK = "#132f48"
GREY = "#50687a"
LIGHT = "#dce5e8"
BLUE = "#126999"
OCHRE = "#b85a18"
TEAL = "#047b70"
COLORS = dict(global_fit=BLUE, nohip=TEAL, nosp=OCHRE)
COLORS["global"] = COLORS.pop("global_fit")
LABELS = {"global": "All data", "nohip": "Without Hipparcos", "nosp": "Without SPHERE"}
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "axes.titlesize": 14,
        "axes.titleweight": "bold",
        "font.size": 11,
        "axes.labelcolor": INK,
        "text.color": INK,
        "axes.edgecolor": LIGHT,
        "axes.labelsize": 11,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "axes.titlelocation": "left",
        "axes.titlepad": 12,
    }
)


def setup(title, sub):
    f = plt.figure(figsize=(13.2, 8.7), facecolor="white")
    f.text(
        0.066,
        0.952,
        "HD 4113     /     TEAM ANALYSIS                                      24 DEC 2026",
        size=9.5,
        color=TEAL,
        weight="bold",
    )
    f.text(0.066, 0.899, title, size=21, weight="bold")
    f.text(0.066, 0.857, sub, size=11.5, color=GREY)
    return f


def style(a, axis="y"):
    a.grid(axis=axis, color=LIGHT, lw=0.8, zorder=-1)
    a.set_axisbelow(True)
    a.tick_params(length=0, pad=6)
    a.spines["left"].set_visible(False)


def save(f, name, book=None):
    f.savefig(OUT / (name + ".png"), dpi=165)
    f.savefig(OUT / (name + ".pdf"))
    if book is not None:
        book.savefig(f)
    plt.close(f)


def labels(cases=CASES):
    return [Line2D([], [], color=COLORS[k], lw=3, label=LABELS[k]) for k in cases]


def orbit_bands():
    t = np.linspace(2015.3, 2030.5, 121)
    data = {}
    for case in CASES:
        d = draws(case)
        # Chunk observations to keep peak memory independent of the timeline length.
        angles = np.column_stack(
            [pa(sky(d, 2451545 + (v - 2000) * 365.25)) for v in np.array_split(t, 12)]
        )
        data[case] = np.quantile(angles, [0.16, 0.5, 0.84], axis=0)
    np.savez_compressed(OUT / "pa.npz", t=t, **data)
    return t, data


def astrometry(book=None):
    data = json.loads((OUT / "imaging.json").read_text())
    t, curves = orbit_bands()
    f = setup(
        "One more image can distinguish the orbital directions",
        "All three fits pass through the 2024 position. The two fits that omit early observations predict opposite directions of motion.",
    )
    left = f.add_axes([0.073, 0.438, 0.484, 0.33])
    right = f.add_axes([0.641, 0.438, 0.318, 0.33])
    for case in CASES:
        a, b, c = curves[case]
        left.fill_between(t, a, c, color=COLORS[case], alpha=0.15, linewidth=0)
        left.plot(t, b, color=COLORS[case], lw=2)
    time = 2000 + (IMAGE_JD - 2451545) / 365.25
    left.errorbar(time, np.rad2deg(PA), np.rad2deg(SIG_T / RHO), c=INK, fmt="o", capsize=3, ms=5)
    left.text(2017.0, 41.35, "SPHERE", weight="bold", size=9)
    left.plot(2000 + (DATES - 2451545) / 365.25, pa(XY), "o", color=INK, ms=5)
    left.text(2023.82, 38.12, "GRAVITY", ha="center", size=9, weight="bold")
    left.axvline(2027.704, color=GREY, ls=":", lw=1)
    left.set(
        xlim=(2015, 2030.5),
        ylim=(35.6, 42.5),
        xticks=np.arange(2016, 2031, 2),
        xlabel="Year",
        ylabel="Position angle (degrees)",
    )
    left.set_title("Relative position of C around A")
    style(left)
    day = "2027-09-15"
    # Offsets relative to the forecast centres in mas.
    offsets = {"nohip": (-1.0, 3.9), "global": (1.5, 3.4), "nosp": (-0.5, -6.4)}
    centres = []
    for k in CASES:
        a = data["forecasts"][k][day]
        x, y = a["east_mas"][2], a["north_mas"][2]
        val, vec = np.linalg.eigh(np.array(a["cov"]))
        ang = np.rad2deg(np.arctan2(vec[1, 1], vec[0, 1]))
        for p, alpha in [(0.95, 0.09), (0.68, 0.24)]:
            u, v = 2 * np.sqrt(chi2.ppf(p, 2) * val[::-1])
            right.add_patch(Ellipse((x, y), u, v, angle=ang, color=COLORS[k], alpha=alpha, lw=0.8))
        centres.append([x, y])
        right.scatter(x, y, color=COLORS[k], s=22)
        right.text(
            x + offsets[k][0],
            y + offsets[k][1],
            LABELS[k],
            color=COLORS[k],
            weight="bold",
            fontsize=8.8,
            ha="center",
        )
    style(right, "both")
    right.set_title("15 September 2027")
    centres = np.asarray(centres)
    xmid, ymid = np.floor((centres.min(axis=0) + centres.max(axis=0)) / 2)
    hx, hy = np.maximum([12, 11], np.ceil(np.ptp(centres, axis=0) / 2) + [6, 6])
    right.set(
        xlim=(xmid - hx, xmid + hx),
        ylim=(ymid - hy, ymid + hy),
        xlabel="East of A (mas)",
        ylabel="North of A (mas)",
        xticks=np.arange(5 * np.ceil((xmid - hx) / 5), xmid + hx, 5),
    )
    right.set_aspect("equal", adjustable="box")
    f.legend(
        handles=labels(), ncol=3, bbox_to_anchor=(0.063, 0.343), loc="upper left", fontsize=10.5
    )
    f.text(0.066, 0.264, "Predictions for 15 September 2027", fontsize=13, weight="bold")
    x = [0.066, 0.298, 0.477, 0.665, 0.83]
    for p, title in zip(
        x, ["Input data", "East (mas)", "North (mas)", "Separation (mas)", "Angle (°)"]
    ):
        f.text(p, 0.225, title, fontsize=10, color=GREY, weight="bold")
    for j, k in enumerate(CASES):
        r = data["forecasts"][k][day]
        vals = [r[v] for v in ["east_mas", "north_mas", "rho_mas", "pa_deg"]]
        y = 0.187 - j * 0.038
        f.text(x[0], y, LABELS[k], color=COLORS[k], weight="bold", fontsize=10.5)
        for i, (p, v) in enumerate(zip(x[1:], vals)):
            fmt = ".2f" if i == 3 else ".1f"
            f.text(p, y, f"{v[2]:{fmt}}  ({v[1]:{fmt}}–{v[3]:{fmt}})", fontsize=10)
    f.text(
        0.066,
        0.049,
        "Bands and table show central 68% intervals. Ellipses approximate 68% and 95% regions from each covariance. Future measurement errors are excluded.",
        size=9.2,
        color=GREY,
    )
    save(f, "astrometry", book)


def dynamics(book=None):
    f = setup(
        "C can excite b to its present eccentricity",
        "A low-eccentricity phase occurs in a minority of the fitted histories. Reaching high eccentricity from a trial orbit asks a different question.",
    )
    a = f.add_axes([0.075, 0.53, 0.402, 0.245])
    b = f.add_axes([0.075, 0.186, 0.402, 0.227])
    c = f.add_axes([0.575, 0.53, 0.38, 0.245])
    e = f.add_axes([0.575, 0.186, 0.38, 0.227])
    z = np.load(OUT / "ias15_global_cold.npz")
    w = np.load(OUT / "ias15_global_cold_fourth.npz")
    time = z["direct"][:, 0] / 1000.0
    for ax, col, key in ((a, 1, "e"), (b, 2, "i")):
        ax.plot(time, z["secular_" + key], c=GREY, ls="--", lw=1.5)
        ax.plot(w["years"] / 1000, w[key], c=TEAL, lw=3)
        ax.scatter(
            time[::25],
            z["direct"][::25, col],
            s=16,
            color=INK,
            edgecolors="white",
            lw=0.4,
            zorder=4,
        )
        ax.set(xlim=(200, 0), xticks=np.arange(0, 201, 40))
        style(ax)
    a.set_title("One selected joint-fit trajectory")
    a.set(ylabel="Eccentricity of b", ylim=(0, 1), yticks=[0, 0.2, 0.4, 0.6, 0.8, 1])
    a.text(94, 0.77, "Direct minimum", ha="center", size=10, color=GREY)
    a.text(94, 0.65, f"{z['direct'][:,1].min():.3f}", ha="center", weight="bold", size=14)
    b.set(
        ylabel="Mutual inclination (°)", xlabel="Thousands of years before 2024", ylim=(100, 145)
    )
    b.set_title("The orbital planes evolve with eccentricity", size=12)
    a.legend(
        handles=[
            Line2D([], [], color=INK, marker="o", ls="none", label="Direct"),
            Line2D([], [], color=TEAL, lw=3, label="Fourth order"),
            Line2D([], [], color=GREY, ls="--", label="Third order"),
        ],
        ncol=3,
        loc="lower center",
        bbox_to_anchor=(0.49, -0.34),
        fontsize=9,
        columnspacing=1.45,
    )
    c.set_title("Minimum eccentricity reached in 10 Myr")
    rows = []
    for k in CASES:
        with np.load(OUT / f"{k}_fourth.npz") as z:
            u = np.sort(z["emin"])
        with np.load(OUT / f"{k}_cold4.npz") as z:
            forward = np.mean(z["emax"] >= 0.9)
        c.plot(u, np.arange(1, len(u) + 1) / len(u), lw=2.1, color=COLORS[k])
        rows.append([np.mean(u < 0.10), forward])
    c.set(
        xlim=(0, 1),
        ylim=(0, 1.02),
        xlabel="Threshold in eccentricity",
        ylabel="Fraction below threshold",
    )
    c.axvline(0.1, color=GREY, ls=":", lw=1)
    c.axvline(0.5, color=GREY, ls=":", lw=1)
    c.yaxis.set_major_formatter(PercentFormatter(1))
    style(c)
    e.set_title("Backward and forward experiments", size=12)
    for j, k in enumerate(CASES):
        for i, v in enumerate(rows[j]):
            x = i + (j - 1) * 0.25
            e.bar(x, v, width=0.212, color=COLORS[k])
            e.text(
                x,
                v + 0.014,
                f"{v:.1%}",
                ha="center",
                va="bottom",
                color=COLORS[k],
                weight="bold",
                fontsize=9.3,
            )
    e.set(
        xticks=[0, 1],
        xticklabels=[
            "Past from fitted state\nreached e < 0.10",
            "Forward from e = 0.01\nreached e ≥ 0.90",
        ],
        ylim=(0, 0.65),
        ylabel="Fraction of draws",
    )
    e.yaxis.set_major_formatter(PercentFormatter(1))
    style(e)
    f.legend(
        handles=labels(), bbox_to_anchor=(0.51, 0.108), loc="upper center", ncol=3, fontsize=10
    )
    f.text(
        0.074,
        0.03,
        "Each experiment uses 16,800 correlated parameter sets per fit. Stop at 10 Myr or a pericentre of 0.03 au. These fractions do not measure the probability of a formation pathway.",
        fontsize=9,
        color=GREY,
    )
    save(f, "dynamics", book)


def resonance(book=None):
    from fourth import fourth_parameters, integrate4
    from apsides import angle, STEP, WINDOW
    from secular import take

    f = setup(
        "The periapse of b can oscillate around 90°",
        "The angle is measured from the ascending node in C’s orbital plane. Libration means repeated oscillation around a preferred angle.",
    )
    with np.load(OUT / "ias15_global_cold.npz") as z:
        index = int(z["idx"])
    with np.load(OUT / "global_angles.npz") as z:
        assert int(z["code"][z["idx"] == index][0]) == 2
    n = 1 + round(WINDOW / STEP)
    x = integrate4(fourth_parameters(take(draws("global"), index)), years=-WINDOW, samples=n)
    omega, e, _ = angle(x["track"][0])
    years = np.linspace(1000, 0, n)
    u = f.add_axes([0.078, 0.535, 0.414, 0.24])
    v = f.add_axes([0.078, 0.19, 0.414, 0.232])
    for ax, data in ((u, np.rad2deg(omega)), (v, e)):
        ax.plot(years, data[::-1], color=BLUE, lw=1.9)
        ax.set(xlim=(1000, 0))
        style(ax)
    u.set(ylim=(0, 180), yticks=np.arange(0, 181, 45), ylabel="Argument of periapse (°)")
    u.axhline(90.0, color=GREY, linestyle=":", lw=1)
    u.set_title("A joint-fit example over one million years", size=12.5)
    v.set_title("Eccentricity of b on the same trajectory", size=12.5)
    v.axhline(0.1, color=GREY, linestyle=":", lw=1)
    v.set(ylim=(0, 1), ylabel="Eccentricity", xlabel="Thousands of years before 2024")
    f.text(0.552, 0.794, "How often does the angle librate?", size=14, weight="bold")
    stats = json.loads((OUT / "apsides.json").read_text())
    colors = [TEAL, BLUE, OCHRE, "#82929f"]
    cats = ["Libration", "Circulation", "Stopped", "Unclassified"]
    ax = f.add_axes([0.552, 0.43, 0.39, 0.34])
    ax.set(xlim=(0, 1), ylim=(0, 3.15))
    ax.axis("off")
    for i, k in enumerate(CASES):
        d = stats[k]["groups"]
        frac = [d[key]["fraction"] for key in ("libration", "circulation", "stopped")]
        frac.append(1 - sum(frac))
        y = 2.4 - i
        ax.text(0, y + 0.32, LABELS[k], fontsize=10.5, weight="bold")
        start = 0.0
        for val, clr in zip(frac, colors):
            ax.barh(y, val, left=start, color=clr, height=0.43, edgecolor="white")
            ax.text(
                start + val / 2,
                y,
                f"{val:.0%}",
                weight="bold",
                fontsize=8.4,
                color="white",
                ha="center",
                va="center",
            )
            start += val
    f.legend(
        handles=[Line2D([], [], color=c, lw=6, label=l) for c, l in zip(colors, cats)],
        columnspacing=1.1,
        handlelength=1.1,
        ncol=4,
        bbox_to_anchor=(0.545, 0.445),
        loc="upper left",
        fontsize=9,
    )
    a = stats["global"]["groups"]
    f.text(
        0.552,
        0.343,
        "Libration and low eccentricity can occur separately",
        fontsize=11.4,
        weight="bold",
    )
    f.text(
        0.552,
        0.297,
        f"Of {a['low']['n']:,} joint-fit histories that reached e < 0.10 within",
        fontsize=10.6,
    )
    f.text(
        0.552,
        0.264,
        f"one million years, {a['low_and_libration']['n']:,} also showed sustained libration.",
        fontsize=10.6,
    )
    f.text(0.552, 0.208, "A circulating angle can accompany large eccentricity", fontsize=10.6)
    f.text(
        0.552,
        0.175,
        "changes. A finite interval cannot establish permanent capture.",
        fontsize=10.6,
    )
    f.text(
        0.075,
        0.063,
        "Each bar includes all 16,800 draws. Stopped trajectories reached 0.03 au. Unclassified cases include poorly defined or unresolved angles.",
        size=9.2,
        color=GREY,
    )
    f.text(
        0.075,
        0.038,
        "The time series extends the example on the previous page with the fourth-order secular model. Direct integration covers its most recent 200,000 years.",
        size=9.2,
        color=GREY,
    )
    save(f, "resonance", book)


def tension(book=None):
    f = setup(
        "The early positions pull the orbit in different directions",
        "The left panel withholds both Hipparcos and SPHERE. The right panel adds the imaging back and tests the Hipparcos prediction.",
    )
    a = f.add_axes([0.092, 0.304, 0.384, 0.461])
    b = f.add_axes([0.671, 0.304, 0.275, 0.461])
    with np.load(OUT / "prediction_residuals.npz") as z:
        x = z["delta_pa"][:, 1]
        y = z["hip"]
    pred = json.loads((OUT / "joint_prediction.json").read_text())
    v = pred["checks"]["scan_1.2_orbit_0.0"]["2016"]
    a.axvline(0, color=GREY, ls=":", lw=1)
    a.axhline(0, color=GREY, ls=":", lw=1)
    a.scatter(x, y, linewidths=0, alpha=0.13, s=4, c=BLUE, rasterized=True)
    # The point at the origin means exact agreement of both held-out observations.
    a.errorbar(
        0,
        0,
        xerr=v["angle_sd_deg"],
        yerr=v["hip_sd_mas"],
        fmt="o",
        color=OCHRE,
        capthick=1.8,
        elinewidth=1.8,
        capsize=4,
        ms=6,
        zorder=6,
    )
    a.annotate(
        "Agreement",
        xy=(0, 0),
        xytext=(-11, 16),
        textcoords="offset points",
        color=OCHRE,
        weight="bold",
        ha="right",
        fontsize=10,
        arrowprops=dict(arrowstyle="-", color=OCHRE, shrinkB=6),
    )
    a.set_title("Joint predictions for the two withheld positions", size=12)
    a.set(
        xlabel="2016 SPHERE angle residual (°)", ylabel="1991 Hipparcos transverse residual (mas)"
    )
    a.set_xlim(
        min(-7.0, np.floor(np.percentile(x, 0.05)) - 1),
        max(7.0, np.ceil(np.percentile(x, 99.95)) + 1),
    )
    a.set_ylim(
        min(-10.0, np.floor(np.percentile(y, 0.05)) - 1),
        max(7.0, np.ceil(np.percentile(y, 99.95)) + 1),
    )
    style(a)
    obs = json.loads((OUT / "astrometry.json").read_text())["scan_tests"]
    other = json.loads((OUT / "holdouts.json").read_text())
    rows = [
        ("Both SPHERE dates", obs["all"]),
        ("2015 only", other["sp15"]["hip"]),
        ("2016 only", other["sp16"]["hip"]),
        ("Early scans", obs["early"]),
        ("Late scans", obs["late"]),
        ("Shared noise, 1 mas", obs["orbit1"]),
        ("Shared noise, 4 mas", obs["orbit4"]),
    ]
    b.axvline(0, color=GREY, ls=":", lw=1.5)
    for j, (label, value) in enumerate(rows):
        b.errorbar(
            value["cross"],
            j,
            xerr=value["cross_sd"],
            fmt="o",
            color=TEAL if j > 0 else BLUE,
            ms=6,
            capsize=3,
            elinewidth=1.9,
        )
    b.set(
        yticks=np.arange(len(rows)),
        yticklabels=[a[0] for a in rows],
        xticks=np.arange(-8, 1, 2),
        xlim=(-9.5, 1),
        ylim=(len(rows) - 0.5, -0.5),
        xlabel="Hipparcos transverse residual (mas)",
    )
    style(b)
    b.set_title("Fits without Hipparcos", size=12)
    f.text(0.078, 0.185, "How to read the residuals", size=12.5, weight="bold")
    f.text(
        0.078,
        0.142,
        "All residuals are observed minus predicted. Blue points at left are orbits fitted to velocities, Gaia and GRAVITY. The orange point indicates",
        size=10.3,
    )
    f.text(
        0.078,
        0.109,
        "zero residual in both measurements. The transverse direction is perpendicular to the projected separation of C from A in November 2024.",
        size=10.3,
    )
    f.text(
        0.078,
        0.062,
        "Bars show one standard deviation. The left panel separates measurement and frame errors from model spread. The right includes both.",
        size=9.4,
        color=GREY,
    )
    f.text(
        0.078,
        0.036,
        "The tests share data. Shared noise applies to each satellite orbit in addition to 1.2 mas per scan. These comparisons cannot assign the discrepancy to one instrument.",
        size=9,
        color=GREY,
    )
    save(f, "tension", book)


if __name__ == "__main__":
    import sys
    from matplotlib.backends.backend_pdf import PdfPages

    charts = (dynamics, resonance, tension, astrometry)
    if len(sys.argv) == 1:
        with PdfPages(
            OUT / "HD4113_figures.pdf",
            metadata={
                "Title": "HD 4113 | Orbital evolution and imaging tests",
                "Subject": "Private team analysis",
            },
        ) as book:
            for chart in charts:
                chart(book)
    else:
        for key in sys.argv[1:]:
            {chart.__name__: chart for chart in charts}[key]()
