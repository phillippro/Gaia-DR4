"""Data and model plots for Gaia DR4. No sky-plane measurements are inferred."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from observations import b, read
from gaia_fit import physical_rows, rms


def table(name):
    rows = read(name + ".tsv")
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k != "transit_id"}


def legend(ax, n, **kw):
    defaults = dict(
        loc="lower right",
        bbox_to_anchor=(1.01, 1.01),
        ncol=n,
        borderpad=0.2,
        columnspacing=1.15,
        handletextpad=0.35,
        handlelength=1.05,
        fontsize=8.0,
    )
    ax.legend(**{**defaults, **kw})


def gaia(plot):
    INK, SLATE, TEAL, ORANGE, LIGHT, FAINT = (
        plot.INK,
        plot.SLATE,
        plot.TEAL,
        plot.ORANGE,
        plot.LIGHT,
        plot.FAINT,
    )
    d = table("gaia_fit")
    x = d["transit"]
    g = d["group"]
    y = d["corrected"]
    t = d["year_tcb"]
    styles = ((821, -0.18, TEAL, "o"), (963, 0.18, ORANGE, "^"))
    fig, (ax, ar, az, ap) = plt.subplots(
        4, 1, figsize=(7.4, 7.15), gridspec_kw=dict(height_ratios=(1.02, 1.16, 1.00, 1.0))
    )
    fig.subplots_adjust(left=0.115, right=0.979, top=0.944, bottom=0.086, hspace=0.60)
    ax.scatter(
        t, y, s=42, facecolors="white", edgecolors=INK, lw=0.95, label="Corrected AL", zorder=4
    )
    ax.scatter(
        t, d["fitted_821"], color=TEAL, marker="+", s=21, lw=1.1, label="821 d fit", zorder=5
    )
    ax.set(xlim=(2014.7, 2020.05), ylim=(-135, 130), ylabel="AL  (mas)")
    ax.set_yticks([-100, -50, 0, 50, 100])
    ax.set_xticks(np.arange(2015, 2021))
    ax.grid(color=FAINT)
    ax.axhline(0, color=LIGHT, lw=0.8)
    plot.title(ax, "a   Gaia DR4 positions by Julian year  ·  HD 41004 A")
    legend(ax, 2)
    for a in (ar, az, ap):
        a.set_xlim(0.3, 42.7)
        a.set_xticks([1, 5, 10, 15, 20, 25, 30, 35, 40, 42])
        for j in np.unique(g)[np.unique(g) % 2 == 0]:
            xx = x[g == j]
            a.axvspan(xx.min() - 0.5, xx.max() + 0.5, color="#F2F6F7", ec="none", lw=0, zorder=0)
        a.axhline(0, color="#90AAB5", lw=0.82, zorder=1)
        a.grid(axis="y", color="#E9EFF1", ls=":", lw=0.65)
    ar.scatter(x, d["reference_oc"], color=INK, s=14, lw=0, label="Data", zorder=4)
    ar.set(ylabel="AL − ref.  (mas)", ylim=(-0.72, 0.58))
    ar.set_yticks([-0.6, -0.3, 0, 0.3])
    plot.title(ar, "b   After subtracting the reference fit")
    az.set(ylabel="O − C  (mas)", ylim=(-0.7, 0.58))
    az.set_yticks([-0.6, -0.3, 0, 0.3])
    plot.title(az, "c   Residuals of the full fit")
    ap.set(
        ylabel="O − C  (mas)",
        ylim=(-0.92, 0.94),
        xlabel="Transit in time order  ·  alternating bands mark the 27 observing groups",
    )
    ap.set_yticks([-0.8, -0.4, 0, 0.4, 0.8])
    plot.title(ap, "d   Omitted groups")
    for per, shift, color, marker in styles:
        xx = x + shift
        off = d[f"offset_{per}"]
        ar.vlines(xx, d[f"q16_{per}"], d[f"q84_{per}"], colors=color, lw=0.78, alpha=0.75, zorder=2)
        ar.scatter(xx, off, c=color, marker=marker, s=12, lw=0, label=f"{per} d", zorder=5)
        oc = d[f"oc_{per}"]
        az.scatter(
            xx,
            oc,
            c=color,
            marker=marker,
            s=14,
            lw=0,
            zorder=4,
            label=f"{per} d   {rms(oc):.3f} mas",
        )
        r = d[f"held_oc_{per}"]
        sd = d[f"pred_sd_{per}"]
        ap.vlines(xx, -sd, sd, colors=color, lw=1.35, alpha=0.30, zorder=2)
        ap.scatter(
            xx, r, c=color, marker=marker, s=15, lw=0, zorder=4, label=f"{per} d   {rms(r):.3f} mas"
        )
    legend(ar, 3)
    legend(az, 2)
    ap.plot([], [], color=SLATE, alpha=0.5, lw=1.6, label="±1 predictive SD")
    legend(ap, 3)
    for a in (ar, az):
        a.tick_params(axis="x", labelbottom=False)
    plot.export(fig, "gaia_fit")


def physical(plot):
    """On the sky, a short AC line represents the allowed AL locus at one transit."""
    INK, SLATE, TEAL, ORANGE, LIGHT, FAINT = (
        plot.INK,
        plot.SLATE,
        plot.TEAL,
        plot.ORANGE,
        plot.LIGHT,
        plot.FAINT,
    )
    d = table("gaia_joint")
    h = d["h"]
    along = np.array([np.sin(h), np.cos(h)])
    across = np.array([-np.cos(h), np.sin(h)])
    records = physical_rows()
    alt = {int(float(r["P_A_d"])): r for r in read("boundary.tsv") if r["case"] == "distance"}
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 6.4), gridspec_kw=dict(height_ratios=(1.13, 1)))
    fig.subplots_adjust(left=0.1, right=0.977, top=0.885, bottom=0.097, wspace=0.28, hspace=0.45)
    handles = [
        Line2D([], [], color=INK, lw=1.6, label="120 au limit"),
        Line2D([], [], color=INK, lw=1.15, ls="--", label="300 au limit"),
        Line2D([], [], marker="o", color=INK, lw=0, ms=4, label="Model at transit"),
        Line2D(
            [],
            [],
            color="#9AB0BA",
            lw=1,
            marker="|",
            ms=6,
            markevery=[1],
            label="AL residual and constraint",
        ),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        ncol=4,
        bbox_to_anchor=(0.5, 1),
        fontsize=8.2,
        handletextpad=0.55,
        columnspacing=1.4,
    )
    for j, (period, color) in enumerate(((821, TEAL), (963, ORANGE))):
        ax, az = axes[:, j]
        p = d[f"orbit_al_{period}"]
        obs = d[f"obs_al_{period}"]
        sky = np.array([d[f"east_{period}"], d[f"north_{period}"]])
        foot = sky + (obs - p) * along
        np.testing.assert_allclose(np.sum(foot * along, axis=0), obs, atol=1.0e-10)
        # The length along AC is arbitrary. The perpendicular distance from
        # the model to the locus is the O-C in mas, without any scaling.
        ax.plot(*np.stack([sky, foot], axis=1), color="#B3C4CC", lw=0.72, zorder=2)
        ax.plot(
            *np.stack([foot - 0.033 * across, foot + 0.033 * across], axis=1),
            color="#728C98",
            lw=0.95,
            zorder=3,
        )
        for r, style, lw in [(records[period], "-", 1.65), (alt[period], "--", 1.12)]:
            params = np.array([float(r[k]) for k in b.PARAMS])
            time = b.REF_A + np.linspace(0, period, 1201)
            curve = 25.17 * b.reflex(time, params[6:])
            ax.plot(*curve, color=color, ls=style, lw=lw, zorder=4)
        ax.scatter(*sky, s=12, c=color, ec="white", lw=0.32, zorder=5)
        ax.plot(0.0, 0.0, marker="+", mew=1.25, ms=7, color=INK, zorder=6)
        ax.set_aspect("equal", "box")
        ax.set(xlim=(0.55, -0.95), ylim=(-0.46, 1.04), xlabel="East offset  (mas)")
        ax.set_xticks([0.4, 0, -0.4, -0.8])
        ax.set_yticks([-0.4, 0, 0.4, 0.8])
        if not j:
            ax.set_ylabel("North offset  (mas)")
        plot.title(ax, f"{'ab'[j]}   A’s reflex orbit  ·  {period} d")
        ax.grid(color=FAINT)
        az.set_aspect("equal", "box")
        az.plot([-0.81, 1.07], [-0.81, 1.07], lw=1.1, color=SLATE, ls="--", zorder=1)
        az.vlines(p, p, obs, color=LIGHT, lw=1.15)
        az.scatter(p, obs, s=18, facecolor=color, edgecolor="white", lw=0.35, zorder=4)
        az.set(xlim=(-0.81, 1.07), ylim=(-0.81, 1.07), xlabel="Model AL  (mas)")
        if not j:
            az.set_ylabel("Measured AL  (mas)")
        az.set_xticks([-0.5, 0, 0.5, 1])
        az.set_yticks([-0.5, 0, 0.5, 1])
        az.grid(color=FAINT)
        plot.title(az, f"{'cd'[j]}   {period} d  ·  RMS {rms(obs-p):.3f} mas")
    plot.export(fig, "gaia_joint")


def scan_plot(plot):
    """Compare fitted acceleration and held-group errors, conditional on the data reduction."""
    INK, SLATE, TEAL, BLUE, ORANGE, FAINT = (
        plot.INK,
        plot.SLATE,
        plot.TEAL,
        plot.BLUE,
        plot.ORANGE,
        plot.FAINT,
    )
    f = table("gaia_fit")
    v = table("scan_residuals")
    rows = {(r["mode"], r["basis"], r["response"]): r for r in read("scan_models.tsv")}
    fig = plt.figure(figsize=(7.4, 4.6))
    grid = fig.add_gridspec(
        2,
        2,
        height_ratios=(1.15, 1),
        left=0.099,
        right=0.971,
        bottom=0.125,
        top=0.905,
        hspace=0.77,
        wspace=0.45,
        width_ratios=(1, 1.07),
    )
    ax, az, ar = (
        fig.add_subplot(grid[0, 0]),
        fig.add_subplot(grid[0, 1]),
        fig.add_subplot(grid[1, :]),
    )
    plot.title(ax, "a   Image correction")
    ax.set(
        xlabel="B − A projected along scan  (mas)",
        ylabel="Shift of A  (mas)",
        xlim=(-209, 209),
        ylim=(-3.55, 3.55),
    )
    ax.set_xticks([-180, -90, 0, 90, 180])
    ax.set_yticks([-3, -1.5, 0, 1.5, 3])
    ax.axhline(0, lw=0.8, color=plot.LIGHT)
    ax.axvline(0, lw=0.8, color=plot.LIGHT)
    ax.scatter(v["separation_al_mas"], f["correction"], s=21, c=TEAL, ec="white", lw=0.42, zorder=3)
    plot.title(az, "b   Acceleration toward B")
    az.axvline(0, color=SLATE, lw=0.95, ls=":")
    az.set(xlim=(-1.25, 0.26), ylim=(-0.54, 3.54), xlabel="Projected acceleration  (mas yr⁻²)")
    az.set_xticks([-1.2, -0.8, -0.4, 0])
    specs = [
        ("harmonic3", "gaia", "Scan only", ORANGE, "s"),
        ("separation5", "gaia", "Separation", BLUE, "D"),
        ("harmonic3", "empirical", "Images", TEAL, "o"),
        ("separation5", "empirical", "Both", INK, "^"),
    ]
    for pos, (model, k, label, c, mk) in enumerate(specs):
        z = rows["group", model, k]
        az.errorbar(
            float(z["acc_toward_masyr2"]),
            3 - pos,
            xerr=float(z["acc_cr1_se"]),
            fmt=mk,
            ms=4.9,
            color=c,
            lw=1.25,
            capsize=2.3,
        )
    az.set_yticks([3, 2, 1, 0])
    az.set_yticklabels([s[2] for s in specs], fontsize=8.0)
    az.tick_params(axis="y", length=0)
    plot.title(ar, "c   Prediction error by observing group")
    g = v["group"]
    ix = np.unique(g)
    for model, k, label, c, mk in specs[:3]:
        z = v[f"{k}_{model}_held_oc"]
        ey = np.array([rms(z[g == group]) for group in ix])
        delta = ({"s": -0.21, "D": 0, "o": 0.21})[mk]
        ar.vlines(ix + delta, 0, ey, color=c, lw=0.95, alpha=0.55)
        ar.scatter(ix + delta, ey, c=c, marker=mk, s=17, lw=0, label=label, zorder=3)
    ar.set(
        xlim=(0.3, 27.7), ylim=(0, 1.85), ylabel="RMS  (mas)", xlabel="Omitted group in time order"
    )
    ar.set_yticks([0, 0.5, 1.0, 1.5])
    ar.set_xticks([1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27])
    ar.grid(axis="y", color=FAINT)
    legend(ar, 3)
    plot.export(fig, "scan_bias")


def alias_plot(plot):
    """A direct check at a catalogue-selected frequency, separate from the RV test."""
    from matplotlib.patches import Patch

    spectra = [r for r in read("circular_scans.tsv") if r["basis"] == "five"]
    comparison = {r["response"]: r for r in read("circular_summary.tsv") if r["basis"] == "five"}
    series = table("circular_fit")
    freq = np.array([float(r["frequency"]) for r in spectra])
    period = float(comparison["released"]["catalogue_period"])
    annot = [
        ("released", plot.BLUE, "Released", "o"),
        ("analytic", plot.ORANGE, "Simulated blend", "D"),
        ("corrected", plot.TEAL, "Image-corrected", "^"),
    ]
    fig = plt.figure(figsize=(7.4, 4.84))
    gs = fig.add_gridspec(
        2,
        2,
        left=0.101,
        right=0.969,
        top=0.835,
        bottom=0.13,
        hspace=0.77,
        wspace=0.165,
        height_ratios=(1, 0.94),
    )
    a, b, c = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    plot.title(a, "a   Circular fits on 42 scans")
    plot.title(b, "b   Near the catalogue peak")
    plot.title(c, "c   Fitted component at {:.2f} days".format(period))
    a.set(xlim=(0, 0.1), xlabel="Frequency  (cycles per day)", ylabel="Fitted RMS  (mas)")
    a.set_xticks([0, 0.02, 0.04, 0.06, 0.08, 0.10])
    a.set_xticklabels(["0", ".02", ".04", ".06", ".08", ".10"])
    a.axvspan(1 / 110, 1 / 76, color="#D8E4EA", alpha=0.8, zorder=-1)
    b.set(xlim=(76, 110), xlabel="Trial period  (days)")
    b.set_xticks([76, 82, 90, 96, 102, 110])
    b.axvline(period, color=plot.SLATE, ls=":", lw=1.1)
    b.set_yticklabels([])
    for axis in (a, b):
        axis.set_ylim(-0.025, 1.17)
        axis.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        axis.grid(axis="y", color=plot.FAINT)
    x = np.arange(1, 43)
    for j, (name, col, label, mk) in enumerate(annot):
        row = comparison[name]
        v = float(row["base_rms"]) * np.sqrt([float(r[name]) for r in spectra])
        if name != "analytic":
            a.plot(freq, v, color=col, lw=0.63)
        b.plot(1 / freq, v, color=col, lw=1.24, ls="--" if name == "analytic" else "-")
        b.scatter(
            [period],
            [float(row["catalogue_fitted_rms"])],
            s=23,
            c=col,
            edgecolor="white",
            marker=mk,
            lw=0.55,
            zorder=4,
        )
        val = series[name + "_signal"]
        c.scatter(
            x + 0.16 * (j - 1),
            val,
            color=col,
            marker=mk,
            s=21 if j else 24,
            edgecolor="white",
            lw=0.5,
            zorder=4,
        )
    c.axhline(0, color=plot.SLATE, lw=0.7)
    c.vlines(x, series["released_signal"], series["analytic_signal"], color=plot.SLATE, lw=0.7)
    c.set(xlim=(0.3, 42.7), ylim=(-1.9, 1.9), xlabel="Transit in time order", ylabel="AL  (mas)")
    c.set_xticks([1, 5, 10, 15, 20, 25, 30, 35, 40, 42])
    c.set_yticks([-1.5, -0.75, 0, 0.75, 1.5])
    c.grid(axis="y", color=plot.FAINT)
    labels = [
        Line2D(
            [0],
            [0],
            color=col,
            marker=mk,
            ms=4,
            linestyle="--" if k == "analytic" else "-",
            lw=1.0,
            label=label,
        )
        for k, col, label, mk in annot
    ]
    labels.append(Patch(fc="#D8E4EA", label="Range in b"))
    fig.legend(
        handles=labels,
        ncol=4,
        loc="upper center",
        bbox_to_anchor=(0.52, 0.998),
        fontsize=8.5,
        handlelength=1.55,
        columnspacing=1.25,
        handletextpad=0.43,
    )
    plot.export(fig, "circular")


def blend_plot(plot):
    """Separate the observed data comparison from the planet-free stress test."""
    SLATE, TEAL, ORANGE, BLUE, FAINT = (plot.SLATE, plot.TEAL, plot.ORANGE, plot.BLUE, plot.FAINT)
    rows = read("blend_orbits.tsv")
    evidence = {(r["basis"], r["method"], int(r["P"])): float(r["lnR"]) for r in rows}
    mocks = [r for r in read("blend_trials.tsv") if r["noise"] == "gaussian"]
    rate = {(r["basis"], r["centroid"]): 100 * int(r["prefer963_10"]) / int(r["n"]) for r in mocks}
    order = ("base", "harmonic3", "separation5")
    fig, (ax, az) = plt.subplots(
        1, 2, figsize=(7.4, 3.25), gridspec_kw=dict(width_ratios=(1.0, 1.02))
    )
    fig.subplots_adjust(left=0.153, right=0.97, bottom=0.206, top=0.742, wspace=0.25)
    plot.title(ax, "a   Observed Gaia DR4 positions")
    plot.title(az, "b   Simulations without a planet")
    for a in (ax, az):
        a.set_ylim(-0.48, 2.55)
        a.set_yticks([2, 1, 0])
        a.grid(axis="x", color=FAINT)
        a.axhspan(0.5, 1.5, fc="#F4F7F8", zorder=-1)
        a.tick_params(axis="y", length=0)
    ax.set_yticklabels(["No blend term", "Scan angle", "Separation"], fontsize=8)
    az.set_yticklabels([])
    ax.set(xlim=(-4.1, 1.08), xlabel="ln R(821 d) − ln R(963 d)")
    ax.axvline(0.0, lw=1.0, color=SLATE, ls=":")
    ax.axvline(-np.log(10.0), lw=0.85, color="#B9C9D0", ls="--")
    ax.set_xticks([-4, -3, -2, -1, 0, 1])
    y = np.array([2.0, 1.0, 0.0])
    for name, colour, mark, off, label in [
        ("released", BLUE, "D", 0.10, "Released"),
        ("corrected", TEAL, "o", -0.10, "Image-corrected"),
    ]:
        values = np.array([evidence[k, name, 821] - evidence[k, name, 963] for k in order])
        ax.hlines(y + off, 0, values, lw=1.4, color=colour, zorder=2)
        ax.scatter(
            values,
            y + off,
            color=colour,
            marker=mark,
            s=28,
            lw=0.5,
            edgecolors="white",
            label=label,
            zorder=3,
        )
    ax.legend(
        loc="lower left",
        bbox_to_anchor=(-0.05, 1.20),
        ncol=2,
        handletextpad=0.14,
        columnspacing=0.9,
    )
    az.set(xlim=(-3.6, 104.0), xlabel="Trials favouring 963 d by >10 to 1  (%)")
    az.set_xticks([0, 25, 50, 75, 100])
    for name, colour, mark, off, label in [
        ("central_analytic", ORANGE, "s", 0.19, "Analytic"),
        ("central_empirical", BLUE, "D", 0, "Empirical"),
        ("central_corrected", TEAL, "o", -0.19, "Corrected"),
    ]:
        values = np.array([rate[k, name] for k in order])
        az.hlines(y + off, 0, values, lw=1.2, color=colour, zorder=2)
        az.scatter(
            values,
            y + off,
            color=colour,
            marker=mark,
            s=27,
            lw=0.45,
            edgecolors="white",
            label=label,
            zorder=3,
        )
    az.legend(
        loc="lower left",
        bbox_to_anchor=(-0.064, 1.20),
        ncol=3,
        fontsize=7.7,
        columnspacing=0.62,
        handletextpad=0.22,
        handlelength=1.12,
    )
    plot.export(fig, "blend_null")


def transfer_plot(plot):
    """The full external sample, ranked before fitting any target window."""
    INK, SLATE, TEAL, ORANGE, BLUE = (plot.INK, plot.SLATE, plot.TEAL, plot.ORANGE, plot.BLUE)
    chosen = read("pair_selection.tsv")
    measured = {r["primary_id"]: r for r in read("pair_transfer.tsv")}
    data = read("pair_target.tsv") + [measured.get(r["primary_id"]) for r in chosen]
    fig, (ax, az) = plt.subplots(1, 2, figsize=(7.4, 4.05), gridspec_kw=dict(width_ratios=(1.1, 1)))
    fig.subplots_adjust(left=0.115, right=0.964, bottom=0.167, top=0.798, wspace=0.26)
    keys = [j for j, v in enumerate(data) if v]
    yt = np.arange(len(data))[::-1]
    y = yt[keys]
    labels = ["HD 41004"] + [f"{j+1:02d}" for j in range(len(chosen))]

    def val(k):
        return np.array([float(data[i][k]) for i in keys])

    for a in (ax, az):
        a.set_yticks(yt)
        a.set_ylim(-0.62, len(data) - 0.4)
        a.tick_params(axis="y", length=0)
        for j in yt[::2]:
            a.axhspan(j - 0.48, j + 0.48, fc="#F1F6F7", zorder=-1)
        a.grid(axis="x", color="#E2EBED")
    ax.set_yticklabels(labels, fontsize=8)
    az.set_yticklabels([])
    plot.title(ax, "a   Prediction error")
    plot.title(az, "b   Acceleration change")
    x1, x2, x3 = val("released"), val("separation"), val("images")
    ax.hlines(
        y, np.minimum.reduce([x1, x2, x3]), np.maximum.reduce([x1, x2, x3]), color="#91A8B1", lw=0.8
    )
    ax.set_xscale("log")
    for xx, c, marker, label in [
        (x1, ORANGE, "s", "Released"),
        (x2, BLUE, "D", "Separation"),
        (x3, TEAL, "o", "Images"),
    ]:
        ax.scatter(
            xx, y, s=24, color=c, edgecolor="white", lw=0.45, marker=marker, label=label, zorder=3
        )
    from matplotlib.ticker import NullFormatter

    v = np.r_[x1, x2, x3]
    ax.set_xlim(min(v) / 1.28, max(v) * 1.28)
    ticks = [
        v
        for v in (0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100)
        if ax.get_xlim()[0] < v < ax.get_xlim()[1]
    ]
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(t) for t in ticks], fontsize=8)
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Withheld RMS  (mas)")
    a, b = val("a_change"), val("a_analytic")
    az.axvline(0, lw=0.9, ls="--", color=SLATE)
    az.hlines(y, a, b, color="#91A8B1", lw=1.0)
    az.scatter(a, y, color=INK, s=21, marker="o", label="Measured", lw=0.4, ec="white", zorder=2)
    az.scatter(b, y, s=27, marker="x", color=ORANGE, label="Synthetic blend", lw=1.2, zorder=3)
    az.set_xlabel("Released − corrected  (mas yr⁻²)")
    az.margins(x=0.10)
    for a, n in ((ax, 3), (az, 2)):
        a.legend(
            loc="lower left",
            bbox_to_anchor=(-0.043, 1.125),
            ncol=n,
            fontsize=7.9,
            columnspacing=0.84,
            handlelength=1.06,
            handletextpad=0.25,
        )
    plot.export(fig, "pair_transfer")


def moving_plot(plot):
    """Show every injected period, baseline and response in matched trials."""
    from matplotlib.patches import Patch

    obs = {(r["basis"], r["centroid"], int(r["truth"])): r for r in read("blend_signal.tsv")}
    models = [("base", "No blend term"), ("harmonic3", "Scan angle"), ("separation5", "Separation")]
    marks = [
        ("ideal", "Isolated"),
        ("analytic", "Analytic"),
        ("empirical", "Empirical"),
        ("corrected", "Corrected"),
    ]
    colors = [plot.RED, "#F3C3A2", "#A8D8CD", plot.TEAL]
    labels = ["Wrong  >10:1", "Other wrong", "Other correct", "Correct  >10:1"]
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.5))
    fig.subplots_adjust(left=0.185, right=0.965, top=0.80, bottom=0.137, wspace=0.19)
    fig.legend(
        handles=[Patch(fc=c, label=name) for c, name in zip(colors, labels)],
        ncol=4,
        loc="upper center",
        bbox_to_anchor=(0.525, 0.999),
        fontsize=8.15,
        handletextpad=0.5,
        handlelength=1.18,
        columnspacing=1.34,
    )
    for j, (axis, p) in enumerate(zip(axes, (821, 963))):
        plot.title(axis, f"{'ab'[j]}   Injected period of {p} d")
        axis.set(xlim=(0, 100), ylim=(-0.63, 16.3))
        axis.set_xlabel("Fraction of trials  (%)")
        axis.set_xticks([0, 25, 50, 75, 100])
        axis.set_yticks([])
        axis.spines["left"].set_visible(False)
        for m, (basis, label) in enumerate(models):
            top = 14.0 - 5.6 * m
            axis.text(0, top + 1.2, label, fontsize=8.6, ha="left", va="center", weight="bold")
            for i, (key, name) in enumerate(marks):
                r = obs[basis, key, p]
                n, g, w, c = [int(r[k]) for k in ("n", "correct", "wrong10", "correct10")]
                y = top - i
                x = 0
                for z, col in zip((w, n - g - w, g - c, c), colors):
                    width = 100 * z / n
                    axis.barh(y, width, left=x, height=0.75, color=col, ec="none", zorder=2)
                    if col == plot.RED and width >= 14.0:
                        axis.text(
                            x + width / 2,
                            y,
                            f"{width:.0f}%",
                            ha="center",
                            va="center",
                            color="white",
                            size=7.2,
                            fontweight="bold",
                            zorder=4,
                        )
                    x += width
                if j == 0:
                    axis.text(-3, y, name, ha="right", va="center", fontsize=8.25, color=plot.SLATE)
            axis.vlines(
                50, top - 3.45, top + 0.44, color=plot.SLATE, lw=0.65, linestyle=":", zorder=3
            )
    plot.export(fig, "blend_signal")


def peak_plot(plot):
    """Both fields, including exact ties and every included star."""
    from matplotlib.ticker import NullLocator

    data = read("peak_results.tsv")
    cohorts = [[r for r in data if r["sample"] == k] for k in ("south", "north")]
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.18))
    fig.subplots_adjust(left=0.159, right=0.968, bottom=0.16, top=0.80, wspace=0.53)
    ratios = [
        float(r[k])
        for cohort in cohorts
        for r in cohort
        for k in ("images_over_released", "flag_over_released")
    ]
    low, high = min(0.20, min(ratios) / 1.35), max(25.0, max(ratios) * 1.33)
    length = max(map(len, cohorts))
    ticks = [
        t
        for t in (0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200)
        if low < t < high
    ]
    for j, (axis, cohort) in enumerate(zip(axes, cohorts)):
        group = sorted(cohort, key=lambda r: (float(r["fraction_multi"]), int(r["rank"])))
        y = np.arange(length - 1, length - len(group) - 1, -1)
        x0 = np.array([float(r["images_over_released"]) for r in group])
        x1 = np.array([float(r["flag_over_released"]) for r in group])
        lab = [
            f"{'SN'[j]}{int(r['rank']):02d}   {int(r['multi']):2d}/{int(r['transits']):2d}"
            for r in group
        ]
        plot.title(axis, ("a   South  ·  exploratory", "b   North  ·  held out")[j])
        axis.set_xscale("log")
        axis.set_xlim(low, high)
        axis.set_ylim(-0.64, length - 0.38)
        axis.set_yticks(y)
        axis.set_yticklabels(lab, family="DejaVu Sans Mono", fontsize=8.0)
        axis.tick_params(axis="y", length=0)
        axis.set_xticks(ticks)
        axis.set_xticklabels([str(t) for t in ticks], fontsize=7.65)
        axis.xaxis.set_minor_locator(NullLocator())
        axis.set_xlabel("Withheld RMS / released RMS")
        axis.grid(axis="x", color=plot.FAINT, zorder=0)
        axis.axvline(1, lw=1.0, color=plot.SLATE, ls="--", zorder=1)
        for z in y[::2]:
            axis.axhspan(z - 0.49, z + 0.49, facecolor="#F1F6F7", zorder=-1)
        axis.hlines(y, x0, x1, color="#95AEB6", lw=1.0)
        axis.scatter(
            x0,
            y,
            marker="s",
            s=33,
            facecolors="white",
            edgecolors=plot.ORANGE,
            lw=1.35,
            zorder=2,
            label="Correct all transits",
        )
        axis.scatter(
            x1,
            y,
            marker="o",
            s=16,
            color=plot.TEAL,
            edgecolors="white",
            lw=0.34,
            zorder=3,
            label="Correct only without multiple peaks",
        )
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(
        h,
        l,
        ncol=2,
        loc="upper center",
        bbox_to_anchor=(0.54, 0.995),
        fontsize=8.65,
        handlelength=1.1,
        handletextpad=0.38,
        columnspacing=2.0,
    )
    plot.export(fig, "peak_test")


def draw(plot):
    gaia(plot)
    physical(plot)
    scan_plot(plot)
    alias_plot(plot)
    blend_plot(plot)
    moving_plot(plot)
    transfer_plot(plot)
    peak_plot(plot)


if __name__ == "__main__":
    import figures

    draw(figures)
